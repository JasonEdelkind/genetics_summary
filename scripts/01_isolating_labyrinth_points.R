#load library
library(dplyr)
library(stringr)

#read in data
removal <- read.csv("./data/removal_19AUG25.csv")
genetics.df <- read.csv("./data/genetic_samples.csv")
unextracted_df <- read.csv("./data/unextracted_genetics.csv")

colnames(removal)[1] <- "ID"
#create columns to identify all rows that contain the word 'labyrinth' (or misspellings thereof" in the comments, phenotype, and condition columns)
removal <- removal %>% mutate(contains_labyrinth1 = str_detect(Comments, regex("labyrinth", ignore_case = TRUE)))
removal <- removal %>% mutate(contains_labyrinth2 = str_detect(Comments, regex("labryinth", ignore_case = TRUE)))

removal <- removal %>% mutate(contains_labyrinth3 = str_detect(Phenotype, regex("labyrinth", ignore_case = TRUE)))
removal <- removal %>% mutate(contains_labyrinth4 = str_detect(Phenotype, regex("labryinth", ignore_case = TRUE)))

removal <- removal %>% mutate(contains_labyrinth5 = str_detect(Condition, regex("labyrinth", ignore_case = TRUE)))
removal <- removal %>% mutate(contains_labyrinth6 = str_detect(Condition, regex("labryinth", ignore_case = TRUE)))

#create a final column that identifies the occurrence of the word labyrinth (and misspellings thereof) in any of the three columns previously mentioned
removal <- removal %>% mutate(labyrinth_final = NA)
removal$labyrinth_final <- if_else(removal$contains_labyrinth1 == "TRUE" |
                                    removal$contains_labyrinth2 == "TRUE" |
                                    removal$contains_labyrinth3 == "TRUE" |
                                    removal$contains_labyrinth4 == "TRUE" |
                                    removal$contains_labyrinth5 == "TRUE" |
                                    removal$contains_labyrinth6 == "TRUE", "TRUE","FALSE")

#identify two final snakes as labyrinth that were recorded as 'labs'
removal$labyrinth_final <- dplyr::if_else(removal$ID == "BP02-15AUG18" |
                                   removal$ID == "BP01-06MAR19","TRUE" ,removal$labyrinth_final)

#filter the data to only include labyrinth snakes
removal.lab<-removal %>% dplyr::filter(labyrinth_final == "TRUE")
removal.lab<-removal.lab %>% dplyr::filter(ID != "BP01-18FEB18")
#remove labyrinth columns from master removal df
removal<-removal %>% dplyr::select(!(c(71:77)))

#record phenotype of labyrinths as labyrinth
removal$Phenotype <- if_else(removal$ID %in% removal.lab$ID, "labyrinth",removal$Phenotype)


#create a column in the genetic samples df to identify all labyrinths by cross referencing the IDs in the genetic samples df with the IDs in the labyrinth df
genetics.df$labyrinth <- NA
genetics.df$labyrinth <- if_else(genetics.df$ID %in% removal.lab$ID,"T","F")
genetics.df <- genetics.df %>% dplyr::arrange(desc(labyrinth))
write.csv(genetics.df, file = "./data/genetic_samples.csv")
write.csv(removal.lab, file = "./data/labyrinth.csv")


## regional summary stats

#read in updated geneticds data from arcgis with regional column
genetics_region.df <- read.csv("./data/genetic_samples_region.csv")

#fix incorrect sex and age
genetics_region.df$Sex <- if_else(genetics_region.df$Sex == "female ", "female",genetics_region.df$Sex)
genetics_region.df$age <- if_else(genetics_region.df$age == "hatchling ", "hatchling",genetics_region.df$age)

#replace missing designation with "unknown"
genetics_region.df$Designation <- if_else(genetics_region.df$Designation == "", "Unknown",genetics_region.df$Designation)


library(lubridate)
#format date and year columns
genetics_region.df$Date <- as.Date(genetics_region.df$Date, format = "%d-%b-%y")
genetics_region.df$Year<-year(genetics_region.df$Date)

#add a season column 
#define a function to identify the breeding season
season<-function(x){ifelse(
  x[['Date']] >= ymd(paste0(x[['Year']],"-01-01")) & 
    x[['Date']] <= ymd(paste0(x[['Year']],"-10-14")),
  paste(as.numeric(x[['Year']])-1,"-",x[['Year']],sep=""), 
  paste(x[['Year']],"-",as.numeric(x[['Year']])+1,sep=""))
}

#apply the function
genetics_region.df$season <- apply(genetics_region.df, 1, season)

#arrange df by season
genetics_region.df <- genetics_region.df %>% 
  dplyr::arrange(season)

#create summary stats by region
region_summary <- genetics_region.df %>% 
  group_by(Designation) %>% 
  dplyr::summarise(Total = n(),
                   Male = sum(Sex == "male",na.rm=T),
                   Female = sum(Sex == "female",na.rm=T),
                   Adults = sum(age == "adult",na.rm=T),
                   Juveniles = sum(age == "juvenile",na.rm=T),
                   Hatchlings = sum(age == "hatchling",na.rm=T),
                   Labyrinths = sum(labyrinth == "TRUE"))


#create a row for totals
region_summary <- region_summary %>% 
  bind_rows(summarise(., across(where(is.numeric), sum), across(where(is.character), ~'Total')))

#rearrange df 
region_summary <- region_summary %>%
  arrange(match(Designation, c("Unknown", "North", "West","Central","East")))

#create summary stats by season
season_summary <- genetics_region.df %>% 
  group_by(season) %>% 
    dplyr::summarise(East = sum(Designation == "East"),
                   West = sum(Designation == "West"),
                   North = sum(Designation == "North"),
                   Central = sum(Designation == "Central"),
                   Unknown = sum(Designation == "Unknown"),
                   Total = n(),
                   Male = sum(Sex == "male",na.rm=T),
                   Female = sum(Sex == "female",na.rm=T),
                   Adults = sum(age == "adult",na.rm=T),
                   Juveniles = sum(age == "juvenile",na.rm=T),
                   Hatchlings = sum(age == "hatchling",na.rm=T),
                   Labyrinths = sum(labyrinth == "TRUE"))


#create a row for totals
season_summary <- season_summary %>% 
  bind_rows(summarise(., across(where(is.numeric), sum), across(where(is.character), ~'Total')))


# recreating the process for unextracted DNA
#create a column in the genetic samples df to identify all labyrinths by cross referencing the IDs in the genetic samples df with the IDs in the labyrinth df
colnames(unextracted_df)[1] <- "ID"
unextracted_df$labyrinth <- NA
unextracted_df$labyrinth <- if_else(unextracted_df$ID %in% removal.lab$ID,"T","F")
unextracted_df <- unextracted_df %>% dplyr::arrange(desc(labyrinth))
write.csv(unextracted_df, file = "./data/unextracted_current.csv")






removal.lab$Extraction.ID<-as.numeric(removal.lab$Extraction.ID)
test<-removal.lab %>% dplyr::filter(is.na(Extraction.ID))

lab.instersect <- test %>% dplyr::filter(test$ID %in% unextracted_df$ID)
lab.noinstersect <- test %>% dplyr::filter(!(test$ID %in% unextracted_df$ID))

unextracted_df$Date<-as.Date(unextracted_df$Date, format = "%d-%b-%y")




