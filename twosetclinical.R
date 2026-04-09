getwd()
library(ggplot2)
library(rstatix)
library(ggpubr)
library(dplyr)
library(survival)
library(NADA)
library(NADA2)
library(EnvStats)
library(stats)
library(base)
library(janitor)
library(tidyr)
library(zoo)
library(writexl)
library(readxl)
library(tidyverse)
library(gapminder)
library(ggplot2)
library(ggbeeswarm)
library(rstatix)
library(ggpubr)
library(dplyr)
library(survival)
library(corrplot)
library(NADA)
library(NADA2)
library(EnvStats)
library(stats)
library(base)
library(ggsignif)
library(readxl)
library(readxl)
library(patchwork)
library(cowplot)
library(lattice)
library(PASWR)

#### import data ####

library(readr)
Clinical_data <- read_csv("Clinical data.csv",
                          col_types = cols(date = col_date(format = "%m/%d/%Y"),
                                           age = col_number(), treat_date = col_date(format = "%m/%d/%Y"),
                                           onset = col_date(format = "%m/%d/%Y"),
                                           diag_date = col_date(format = "%m/%d/%Y")))
head(Clinical_data)

result <- Clinical_data %>%
  filter(date >= as.Date("2024-10-01") & date <= as.Date("2024-10-31")) %>%
  filter(icd %in% c("U072", "J189", "A059")) %>%
  group_by(date, icd) %>%
  summarise(frequency = n(), .groups = "drop")
print(result)

#SAVE FILE
library(writexl)
write_xlsx(result, path = "symptom_frequency_oct_2024x.xlsx")

clinical_long <- raw_clinical_data_set_2 %>%
  pivot_longer(
    cols = starts_with("2/"),         # select all date columns
    names_to = "date",                # new column name
    values_to = "case_count"          # new column name for values
  ) %>%
  select(date, sex, icd, case_count)  # keep only the columns of interest

# Optional: convert date column to actual Date format
set2 <- clinical_long %>%
  mutate(date = as.Date(date, format = "%m/%d/%Y"))

# Preview
head(set2)
