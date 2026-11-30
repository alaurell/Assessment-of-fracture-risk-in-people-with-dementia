
#R code for the statistical analysis in: Assessment of fracture risk in people with dementia
#Date: 30/11/2026
#Author: Dr Axel Anders Stefan Laurell

#Load packages
library(rio)
library(mosaic)
library(tidyverse)
library(psych)
library(mice)
library(survival)
library(survminer)
library(ggplot2)
library(cmprsk)
library(tidycmprsk)
library(ggsurvfit)

select <- dplyr::select
filter <- dplyr::filter

#Imputation of height and weight
mice1 <- import("[path_to_file].xlsx")
mice2 <- mice(mice1, method = "pmm", m=100)
mice3 <- complete(mice2, 1)
mice3 <- mice3 %>%
  mutate(BMI = (`Weight/kg`/((`Height/m`)(`Height/m`))))

justfrax <- import("[path_to_file].xlsx")
frax_imput <- merge(mice3, justfrax, by = "id", all.x = TRUE, all.y = TRUE)
write.csv(frax_imput, "[path_to_file].csv", row.names = FALSE)

#Fine-Gray competing-risks regression model
fgimp <- import("[path_to_file].xlsx")
fgimp <- fgimp %>%
  mutate(across(c(Fracture_Date_1, Fracture_Date_2, Fracture_Date_3, Fracture_Date_4,
                  Fracture_Date_5, Fracture_Date_6, Fracture_Date_7),
                ~ as.Date(.)))

fgimp <- fgimp %>% #import fracture dates and remove dates prior to dementia diagnosis
  mutate(across(c(Fracture_Date_1, Fracture_Date_2, Fracture_Date_3, Fracture_Date_4,
                  Fracture_Date_5, Fracture_Date_6, Fracture_Date_7),
                ~ if_else(. < as.Date("2013-07-01"), as.Date(NA), .)))

fgimp2 <- fgimp %>% #select the earliest fracture date during follow-up
  rowwise() %>%
  mutate(fracture_date = {x <- c_across(c(Fracture_Date_1, Fracture_Date_2, Fracture_Date_3, Fracture_Date_4,
                                      Fracture_Date_5, Fracture_Date_6, Fracture_Date_7))
  if (all(is.na(x))) NA else min(x, na.rm = TRUE)}) %>%
  ungroup() %>%
  select(id, fracture_date) %>%
  drop_na()

fgimp3 <- fgimp2 %>%
  mutate(fracyears = as.numeric(difftime(frac_date, as.Date("2013-07-01"), units = "days")) / 365.25) %>%
  select(id, fracyears, fracture_date)

fgimp4 <- import("[path_to_file].xlsx") %>% #import FRAX score 
  select(id, frax_score, Risk_group, DoD_imp, Date_Of_Death)

fgimp5 <- merge(fgimp3, fgimp4, by = "id", all.y = TRUE) %>%
  mutate(fracture = if_else(!is.na(fracyears), 1, 0)) %>%
  mutate(status = case_when(fracture == 1 ~ 1,
                            fracture == 0 & !is.na(Date_Of_Death) ~ 2,
                            TRUE ~ 0)) %>%
  mutate(Risk_group = fct_relevel(Risk_group, "Low", "Intermediate", "High", "Very High")) %>%
  mutate(censor = as.numeric(difftime(as.Date(DoD_imp), as.Date("2013-07-01"), units = "days"))/ 365.25) %>%
  mutate(survival = pmin(fracyears, censor, na.rm = TRUE))

fgimp5$Risk_group <- factor(fgimp5$Risk_group)

X <- model.matrix(~ Risk_group, data = fgimp5)[,-1]

table(fgimp5$status)

fg <- crr(ftime = fgimp5$survival,
          fstatus = fgimp5$status,
          cov1 = X)

summary(fg)


##############################################################################################