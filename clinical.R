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

#### import and label variable####
library(readr)
Clinical_data <- read_csv("Clinical data.csv",
                          col_types = cols(date = col_date(format = "%m/%d/%Y"),
                                           age = col_number(), treat_date = col_date(format = "%m/%d/%Y"),
                                           onset = col_date(format = "%m/%d/%Y"),
                                           diag_date = col_date(format = "%m/%d/%Y")))
head(Clinical_data)

####### match data set 1 and 2 ICD10 only####

library(readr)
raw_clinical_data_set_2 <- read_csv("raw_clinical_data_set_2.csv",
                                    col_types = cols(icd = col_character()))
head(raw_clinical_data_set_2)

# Values in Clinical_data not in raw_clinical_data_set_2
setdiff(Clinical_data$icd, raw_clinical_data_set_2$icd)

# Values in raw_clinical_data_set_2 not in Clinical_data
setdiff(raw_clinical_data_set_2$icd, Clinical_data$icd)

intersect(Clinical_data$icd, raw_clinical_data_set_2$icd)
length(intersect(Clinical_data$icd, raw_clinical_data_set_2$icd)) #match 16 disease


head(Clinical_data)
head(raw_clinical_data_set_2)


# Define gut-related ICD-10 code prefixes
gut_prefixes <- c("A00", "A01", "A02", "A03", "A04", "A05", "A06", "A07", "A08", "A09",
                  "B15", "B16", "B17", "B18", "B19", "K00", "K01", "K02", "K52")

# Function to classify ICD-10 codes
classify_icd_group <- function(icd) {
  if (any(startsWith(icd, gut_prefixes))) {
    return("gut")
  } else {
    return("non-gut")
  }
}

Clinical1 <- Clinical_data %>%
  select(ID, date, gender, icd) %>%
  mutate(group = sapply(icd, classify_icd_group))
head(Clinical1)

Clinical1_summary <- Clinical1 %>%
  group_by(date, gender, icd, group) %>%
  summarise(case_count = n(), .groups = "drop")

# View result
head(Clinical1_summary)

library(dplyr)
library(tidyr)

# Define gut-related ICD-10 code prefixes
gut_prefixes <- c("A00", "A01", "A02", "A03", "A04", "A05", "A06", "A07", "A08", "A09",
                  "B15", "B16", "B17", "B18", "B19", "K00", "K01", "K02", "K52")

# Function to classify ICD codes
classify_icd_group <- function(icd) {
  if (any(startsWith(icd, gut_prefixes))) {
    return("gut")
  } else {
    return("non-gut")
  }
}

# Reshape from wide to long
clinical2 <- raw_clinical_data_set_2 %>%
  pivot_longer(
    cols = matches("^\\d{1,2}/\\d{1,2}/\\d{4}$"),  # Match date columns like "2/1/2024"
    names_to = "date",
    values_to = "case_count"
  ) %>%
  mutate(
    date = as.Date(date, format = "%m/%d/%Y"),
    group = sapply(icd, classify_icd_group)
  ) %>%
  select(date, sex, icd, group, case_count)

# View result
head(Clinical1_summary)
head(clinical2)


write_xlsx(
  list(
    Clinical1_summary = Clinical1_summary,
    Clinical2 = clinical2
  ),
  path = "clinical_summary_full2.xlsx"
)




#### set 1 dta analysis####
summary(Clinical_data)
head(Clinical_data)

tabyl(Clinical_data$icd, sort = TRUE)
tabyl(Clinical_data$pd, sort = TRUE)
tabyl(Clinical_data$age, sort = TRUE)

# AGE GROUP
age_groups <- cut(
  Clinical_data$age,
  breaks = c(-Inf, 15, 65, Inf),
  labels = c("<15", "15-64", ">=65"),
  right = FALSE
)
print(age_groups)

Clinical_data$age <- as.numeric(Clinical_data$age)
Clinical_data$age_groups <- cut(
  Clinical_data$age,
  breaks = c(-Inf, 15, 65, Inf),
  labels = c("<15", "15-64", ">=65"),
  right = FALSE
)
table(Clinical_data$age_groups, useNA = "always")
Clinical_data <- Clinical_data %>%
  mutate(age_group_label = case_when(
    age_groups == "<15" ~ "Children",
    age_groups == "15-64" ~ "Adults",
    age_groups == ">=65" ~ "Elderly",
    TRUE ~ NA_character_
  ))
head(Clinical_data[, c("age", "age_groups", "age_group_label")])


#### Frequency and percentage####
freq_table <- table(age_groups)
age_freq <- as.data.frame(freq_table)
age_freq$Percentage <- round((age_freq$Freq / sum(age_freq$Freq)) * 100, 2)

#Gender
tabyl(Clinical_data$gender, sort = TRUE)

#ONSET DATE
Clinical_data$onset_duration <- as.numeric(Clinical_data$date - Clinical_data$onset)
summary(Clinical_data$onset_duration) #mean = 38.33
tabyl(Clinical_data$onset_duration, sort = TRUE)
print(Clinical_data$onset_duration)
# Replace NA values with 38.33
Clinical_data$onset_duration[is.na(Clinical_data$onset_duration)] <- 38.33
sum(is.na(Clinical_data$onset_duration))  # Should return 0
dayonset <- cut(
  Clinical_data$onset_duration,
  breaks = c(-Inf, 7, 30, Inf),
  labels = c("<7", "7-29", ">=30"),
  right = FALSE
)
freq_table2 <- table(dayonset)
onset_freq <- as.data.frame(freq_table2)
onset_freq$Percentage <- round((onset_freq$Freq / sum(onset_freq$Freq)) * 100, 2)
print(onset_freq)


#MAPPING ICD AND FREQ only "U072", "J189", "A059"
# dataset 1
result <- Clinical_data %>%
  filter(date >= as.Date("2024-10-01") & date <= as.Date("2024-10-31")) %>%
  filter(icd %in% c("U072", "J189", "A059")) %>%
  group_by(date, icd) %>%
  summarise(frequency = n(), .groups = "drop")
print(result)

#SAVE FILE
library(writexl)
write_xlsx(result, path = "symptom_frequency_oct_2024x.xlsx")

#dataset 2

clinical_long <- raw_clinical_data_set_2 %>%
  pivot_longer(
    cols = starts_with("2/"),         # select all date columns
    names_to = "date",                # new column name
    values_to = "case_count"          # new column name for values
  ) %>%
  select(date, sex, icd, case_count)  # keep only the columns of interest

# Optional: convert date column to actual Date format
clinical_long <- clinical_long %>%
  mutate(date = as.Date(date, format = "%m/%d/%Y"))

# Preview
View(clinical_long)




#####DATA CLEANING####
X <- 12747 + 3875 + 666
X #17288

Y <- 10270 + 8971
Y #19241

Z <- 19241- 17288
Z #1953 MISSING ONSET DATA

# Count and percentage of missing values
missing_summary <- data.frame(
  Variable = names(Clinical_data),
  Missing_Count = sapply(Clinical_data, function(x) sum(is.na(x))),
  Missing_Percent = sapply(Clinical_data, function(x) mean(is.na(x)) * 100)
)

print(missing_summary)

#clean onset
# Calculate mean onset_duration for each range (excluding NA)
tapply(Clinical_data$onset_duration, dayonset, mean, na.rm = TRUE)

#<7       7-29       >=30
## 2.81  11.13 876.29

# Replace NA values with 38.33
Clinical_data$onset_duration[is.na(Clinical_data$onset_duration)] <- 38.33
sum(is.na(Clinical_data$onset_duration))  # Should return 0

##### raw case count and incidence data by gender####
#Gender
tabyl(Clinical_data$gender, sort = TRUE) # M = 2508520 W = 2874718

head(Clinical1_summary)
head(clinical2)

# Values in Clinical_data not in raw_clinical_data_set_2
setdiff(Clinical1_summary$icd, clinical2$icd) #159

# Values in raw_clinical_data_set_2 not in Clinical_data
setdiff(clinical2$icd, Clinical1_summary$icd) #51
intersect(clinical2$icd, Clinical1_summary$icd)
length(intersect(clinical2$icd, Clinical1_summary$icd))
common_icds <- intersect(clinical2$icd, Clinical1_summary$icd)
Clinical1_common <- Clinical1_summary %>%
  filter(icd %in% common_icds)
clinical2_common <- clinical2 %>%
  filter(icd %in% common_icds)

write_xlsx(
  list(
    Clinical1_common = Clinical1_common,
    Clinical2_common = clinical2_common
  ),
  path = "matched_icd_clinical_data.xlsx"
)


head(Clinical1_common)
head(clinical2_common)

tabyl(Clinical1_common$gender, sort = TRUE)
tabyl(clinical2_common$sex, sort = TRUE) #bad

#ICD10
tabyl(Clinical1_common$icd, sort = TRUE)
tabyl(clinical2_common$icd, sort = TRUE)



# Step 1: Filter dates within October 2024
oct_data <- Clinical_data %>%
  filter(date >= as.Date("2024-10-01") & date <= as.Date("2024-10-31"))

# Step 2: Count frequency of each ICD per date and gender
icd_counts <- oct_data %>%
  group_by(date, gender, icd) %>%
  summarize(count = n(), .groups = "drop")

# Step 3: Reshape to wide format: each ICD as a column
daily_icd_gender_table <- icd_counts %>%
  pivot_wider(names_from = icd, values_from = count, values_fill = 0)

# Step 4: Ensure all 31 days are present for each gender
full_dates <- expand.grid(
  date = seq(as.Date("2024-10-01"), as.Date("2024-10-31"), by = "day"),
  gender = unique(Clinical_data$gender)
)

# Step 5: Left join to complete date-gender combinations
final_table_gender <- full_dates %>%
  left_join(daily_icd_gender_table, by = c("date", "gender")) %>%
  replace(is.na(.), 0)

print(final_table_gender)
summary(final_table_gender)
#SAVE FILE
library(writexl)
write_xlsx(final_table_gender, path = "final_table_gender.xlsx")
final_table_gender
ncol(final_table_gender) #177 done

male_pop <- 2508520
female_pop <- 2874718

final_incidence <- final_table_gender
final_incidence

final_incidence[ , 3:177] <- mapply(function(col, gender) {
  ifelse(gender == "M", (col / male_pop) * 100000, (col / female_pop) * 100000)
}, final_table_gender[ , 3:177], gender = final_table_gender$gender)
head(final_incidence)

#####Group ICD-10####
# Step 1: Convert wide to long format
long_icd <- final_table_gender %>%
  pivot_longer(cols = -c(date, gender), names_to = "icd_code", values_to = "count")

# Step 2: Assign ICD group category
long_icd <- long_icd %>%
  mutate(category = case_when(
    substr(icd_code, 1, 1) %in% c("A", "B") ~ "infect",
    substr(icd_code, 1, 1) == "J" ~ "respi",
    substr(icd_code, 1, 1) == "U" ~ "covid",
    substr(icd_code, 1, 1) %in% c("G", "N", "O", "P", "Z") ~ "other",
    TRUE ~ "unknown"
  ))

# Step 3: Summarize total counts per category per date and gender
summary_df <- long_icd %>%
  group_by(date, gender, category) %>%
  summarize(total = sum(count), .groups = "drop")

# Step 4: Pivot to wide format: one column per category
final_grouped_df <- summary_df %>%
  pivot_wider(names_from = category, values_from = total, values_fill = 0)

# Step 5: Save to Excel
write_xlsx(final_grouped_df, path = "new_table_case_count_by_gender_group.xlsx")
print(final_grouped_df)


# Get top 3 ICD codes with highest count for each category
top_icd_by_category <- long_icd %>%
  group_by(category, icd_code) %>%
  summarize(total_count = sum(count), .groups = "drop") %>%
  arrange(category, desc(total_count)) %>%
  group_by(category) %>%
  slice_max(order_by = total_count, n = 3, with_ties = FALSE)
print(top_icd_by_category)


#incidence
# Step 1: Convert wide to long format
long_icd2 <- final_incidence %>%
  pivot_longer(cols = -c(date, gender), names_to = "icd_code", values_to = "count")

# Step 2: Assign ICD group category
long_icd2 <- long_icd2 %>%
  mutate(category = case_when(
    substr(icd_code, 1, 1) %in% c("A", "B") ~ "infect",
    substr(icd_code, 1, 1) == "J" ~ "respi",
    substr(icd_code, 1, 1) == "U" ~ "covid",
    substr(icd_code, 1, 1) %in% c("G", "N", "O", "P", "Z") ~ "other",
    TRUE ~ "unknown"
  ))

# Step 3: Summarize total counts per category per date and gender
summary_df2 <- long_icd2 %>%
  group_by(date, gender, category) %>%
  summarize(total = sum(count), .groups = "drop")

# Step 4: Pivot to wide format: one column per category
final_grouped_df2 <- summary_df2 %>%
  pivot_wider(names_from = category, values_from = total, values_fill = 0)

# Step 5: Save to Excel
write_xlsx(final_grouped_df2, path = "new_table_case_count_by_gender_group2.xlsx")
print(final_grouped_df2)

# Get top 3 ICD codes with highest count for each category
top_icd_by_category2 <- long_icd2 %>%
  group_by(category, icd_code) %>%
  summarize(total_count = sum(count), .groups = "drop") %>%
  arrange(category, desc(total_count)) %>%
  group_by(category) %>%
  slice_max(order_by = total_count, n = 3, with_ties = FALSE)
print(top_icd_by_category2)


#####combine date W + M #group code####
#incidence
combined_df <- final_grouped_df2 %>%
  filter(date >= as.Date("2024-10-01") & date <= as.Date("2024-10-31"))
combined_df <- combined_df %>%
  group_by(date) %>%
  summarize(across(c(covid, infect, other, respi), sum), .groups = "drop")
print(combined_df)

#case count
combined_df2 <- final_grouped_df %>%
  filter(date >= as.Date("2024-10-01") & date <= as.Date("2024-10-31"))
combined_df2 <- combined_df2 %>%
  group_by(date) %>%
  summarize(across(c(covid, infect, other, respi), sum), .groups = "drop")
print(combined_df2)

#conbine date W + M #ungroup
#incidence
combined_incidence <- final_incidence %>%
  filter(date >= as.Date("2024-10-01") & date <= as.Date("2024-10-31")) %>%
  group_by(date) %>%
  summarize(across(-gender, sum), .groups = "drop")  # Drop gender column and sum other columns
print(combined_incidence)

#case count
combined_incidence2 <- final_table_gender %>%
  filter(date >= as.Date("2024-10-01") & date <= as.Date("2024-10-31")) %>%
  group_by(date) %>%
  summarize(across(-gender, sum), .groups = "drop")  # Drop gender column and sum other columns
print(combined_incidence2)

##### graph month ####
library(ggplot2)
library(tidyr)
library(dplyr)

# Label the source for each data set
combined_df2$source <- "Raw Case Count"
combined_df$source <- "Incidence Rate (per 100k)"


# Combine data set
plot_df <- bind_rows(combined_df2, combined_df)

# Set factor levels to control facet order (case count on top)
plot_df$source <- factor(plot_df$source, levels = c("Raw Case Count", "Incidence Rate (per 100k)"))

# Pivot to long format
plot_long <- plot_df %>%
  pivot_longer(cols = c(covid, infect, other, respi),
               names_to = "category",
               values_to = "value")

# Plot

p1 <- ggplot(plot_long, aes(x = date, y = value, color = category)) +
  geom_line(size = 1) +
  geom_point(size = 2) +
  facet_wrap(~source, scales = "free_y", ncol = 1) +
  scale_x_date(date_breaks = "1 day", date_labels = "%d") +
  labs(
    title = "Daily Trend by Disease Category",
    x = "Date (October 2024)",
    y = "Value",
    color = "Category"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, size = 8),
    plot.title = element_text(face = "bold", size = 14)
  )
p1

save_plot("p1.jpeg", p1)

ggsave(file="dailyplot.jpeg", p1, path = "C:/Users/Yadpiroon Siri/OneDrive - University of Yamanashi/PhD_1drive/PhD year 1/Oversea program/Clinical data/Clinic analysis",
       width= 280, height = 150, units = "mm", dpi=600)

#UNGRUP ICD can not plot due to too many column (icd10 = 176 codes)
# Get top 10 ICD codes with highest count for each category
top_icd_by_category <- long_icd %>%
  group_by(category, icd_code) %>%
  summarize(total_count = sum(count), .groups = "drop") %>%
  arrange(category, desc(total_count)) %>%
  group_by(category) %>%
  slice_max(order_by = total_count, n = 10, with_ties = FALSE)
print(top_icd_by_category)

# Get top 10 ICD codes with highest count for each category
top_icd_by_category2 <- long_icd2 %>%
  group_by(category, icd_code) %>%
  summarize(total_count = sum(count), .groups = "drop") %>%
  arrange(category, desc(total_count)) %>%
  group_by(category) %>%
  slice_max(order_by = total_count, n = 10, with_ties = FALSE)
print(top_icd_by_category2)

###### filter day 7th and 15th to ARGs data frame ####
library(lubridate)
# group
#case count
# Filter for only the 7th and 15th of the month
filtered_df <- combined_df2 %>%
  filter(lubridate::day(date) %in% c(7, 15))
print(filtered_df)
library(writexl)
write_xlsx(filtered_df, path = "filtered_count.xlsx")

#incidence
filtered_df2 <- combined_df %>%
  filter(lubridate::day(date) %in% c(7, 15))
print(filtered_df2)
library(writexl)
write_xlsx(filtered_df2, path = "filtered_inci.xlsx")

#Ungroup
#case count
# Filter for only the 7th and 15th of the month
print(combined_incidence2)
filtered_df3 <- combined_incidence2 %>%
  filter(lubridate::day(date) %in% c(7, 15))
print(filtered_df3)
library(writexl)
write_xlsx(filtered_df3, path = "filtered_countungr.xlsx")

#incidence
print(combined_incidence)
filtered_df4 <- combined_incidence %>%
  filter(lubridate::day(date) %in% c(7, 15))
print(filtered_df4)
library(writexl)
write_xlsx(filtered_df4, path = "filtered_inciungr.xlsx")


##### Calculate moving averages####
print(combined_incidence2) #ungrouping case
print(combined_incidence) #ungrouping incidence
print(combined_df2) #grouping case
print(combined_df) #grouping incidence

combined_incidence2_ma <- combined_incidence2
for (col_name in colnames(combined_incidence2)[-1]) {
  combined_incidence2_ma[[paste0(col_name, "_ma3")]] <- rollmean(combined_incidence2[[col_name]], k = 3, fill = NA, align = "right")
  combined_incidence2_ma[[paste0(col_name, "_ma5")]] <- rollmean(combined_incidence2[[col_name]], k = 5, fill = NA, align = "right")
  combined_incidence2_ma[[paste0(col_name, "_ma7")]] <- rollmean(combined_incidence2[[col_name]], k = 7, fill = NA, align = "right")
}
cat("Number of columns in the new dataset:", ncol(combined_incidence2_ma), "\n")
colnames(combined_incidence2_ma)
write_xlsx(combined_incidence2_ma, path = "combined_incidence2_ma.xlsx")

combined_incidence_ma <- combined_incidence
for (col_name in colnames(combined_incidence)[-1]) {
  combined_incidence_ma[[paste0(col_name, "_ma3")]] <- rollmean(combined_incidence[[col_name]], k = 3, fill = NA, align = "right")
  combined_incidence_ma[[paste0(col_name, "_ma5")]] <- rollmean(combined_incidence[[col_name]], k = 5, fill = NA, align = "right")
  combined_incidence_ma[[paste0(col_name, "_ma7")]] <- rollmean(combined_incidence[[col_name]], k = 7, fill = NA, align = "right")
}
cat("Number of columns in the new dataset:", ncol(combined_incidence_ma), "\n")
write_xlsx(combined_incidence_ma, path = "combined_incidence_ma.xlsx")

combined_df2_ma <- combined_df2
cols_to_ma <- c("covid", "infect", "other", "respi")
for (col in cols_to_ma) {
  combined_df2_ma[[paste0(col, "_ma3")]] <- rollmean(combined_df2[[col]], k = 3, fill = NA, align = "right")
  combined_df2_ma[[paste0(col, "_ma5")]] <- rollmean(combined_df2[[col]], k = 5, fill = NA, align = "right")
  combined_df2_ma[[paste0(col, "_ma7")]] <- rollmean(combined_df2[[col]], k = 7, fill = NA, align = "right")
}
cat("Number of columns in the new dataset:", ncol(combined_df2_ma), "\n")
write_xlsx(combined_df2_ma, path = "combined_df2_grouped_ma.xlsx")

combined_df_ma <- combined_df
cols_to_ma <- c("covid", "infect", "other", "respi")
for (col in cols_to_ma) {
  combined_df_ma[[paste0(col, "_ma3")]] <- rollmean(combined_df[[col]], k = 3, fill = NA, align = "right")
  combined_df_ma[[paste0(col, "_ma5")]] <- rollmean(combined_df[[col]], k = 5, fill = NA, align = "right")
  combined_df_ma[[paste0(col, "_ma7")]] <- rollmean(combined_df[[col]], k = 7, fill = NA, align = "right")
}
cat("Number of columns in the new dataset:", ncol(combined_df_ma), "\n")
write_xlsx(combined_df_ma, path = "combined_df_grouped_ma.xlsx")

##### Calculate lagged mean####
calculate_lagged_means <- function(df, date_col = "date") {
  df_lag <- df
  cols <- setdiff(colnames(df), date_col)

  for (col in cols) {
    df_lag[[paste0(col, "_lag3")]] <- rollapply(df[[col]], width = 3, FUN = function(x) mean(x[1:2]),
                                                fill = NA, align = "right")
    df_lag[[paste0(col, "_lag5")]] <- rollapply(df[[col]], width = 5, FUN = function(x) mean(x[1:4]),
                                                fill = NA, align = "right")
    df_lag[[paste0(col, "_lag7")]] <- rollapply(df[[col]], width = 7, FUN = function(x) mean(x[1:6]),
                                                fill = NA, align = "right")
  }

  return(df_lag)
}
combined_incidence2_lag <- calculate_lagged_means(combined_incidence2)
write_xlsx(combined_incidence2_lag, "combined_incidence2_lagged_mean.xlsx")
cat("combined_incidence2 lagged mean done —", ncol(combined_incidence2_lag), "columns\n")

combined_incidence_lag <- calculate_lagged_means(combined_incidence)
write_xlsx(combined_incidence_lag, "combined_incidence_lagged_mean.xlsx")
cat("combined_incidence lagged mean done —", ncol(combined_incidence_lag), "columns\n")

cols_to_lag <- c("covid", "infect", "other", "respi")
combined_df2_lag <- combined_df2
for (col in cols_to_lag) {
  combined_df2_lag[[paste0(col, "_lag3")]] <- rollapply(combined_df2[[col]], width = 3, FUN = function(x) mean(x[1:2]),
                                                        fill = NA, align = "right")
  combined_df2_lag[[paste0(col, "_lag5")]] <- rollapply(combined_df2[[col]], width = 5, FUN = function(x) mean(x[1:4]),
                                                        fill = NA, align = "right")
  combined_df2_lag[[paste0(col, "_lag7")]] <- rollapply(combined_df2[[col]], width = 7, FUN = function(x) mean(x[1:6]),
                                                        fill = NA, align = "right")
}
write_xlsx(combined_df2_lag, "combined_df2_grouped_lagged_mean.xlsx")

combined_df_lag <- combined_df
cols_to_lag <- c("covid", "infect", "other", "respi")

for (col in cols_to_lag) {
  combined_df_lag[[paste0(col, "_lag3")]] <- rollapply(combined_df[[col]], width = 3, FUN = function(x) mean(x[1:2]),
                                                       fill = NA, align = "right")
  combined_df_lag[[paste0(col, "_lag5")]] <- rollapply(combined_df[[col]], width = 5, FUN = function(x) mean(x[1:4]),
                                                       fill = NA, align = "right")
  combined_df_lag[[paste0(col, "_lag7")]] <- rollapply(combined_df[[col]], width = 7, FUN = function(x) mean(x[1:6]),
                                                       fill = NA, align = "right")
}
write_xlsx(combined_df_lag, "combined_df_grouped_lagged_mean.xlsx")


#### plot LM MA 357
# Load data #group only due to too many column
colnames(combined_df2_ma) #grouping case
colnames(combined_df_ma) #grouping incidence
colnames(combined_df2_lag)
colnames(combined_df_lag)
#### plot MA case count ####
plot_df_ma <- combined_df2_ma %>%
  select(date, covid, infect, other, respi,
         covid_ma3, covid_ma5, covid_ma7,
         infect_ma3, infect_ma5, infect_ma7,
         other_ma3, other_ma5, other_ma7,
         respi_ma3, respi_ma5, respi_ma7) %>%
  pivot_longer(-date, names_to = "type", values_to = "value") %>%
  mutate(
    category = case_when(
      grepl("^covid", type) ~ "COVID",
      grepl("^infect", type) ~ "Infection",
      grepl("^other", type) ~ "Other",
      grepl("^respi", type) ~ "Respiratory"
    ),
    window = case_when(
      grepl("_ma3$", type) ~ "MA 3",
      grepl("_ma5$", type) ~ "MA 5",
      grepl("_ma7$", type) ~ "MA 7",
      !grepl("_ma", type) ~ "Daily"
    ),
    shape = case_when(
      window == "Daily" ~ 16,  # circle
      window == "MA 3" ~ 15,   # square
      window == "MA 5" ~ 17,   # triangle
      window == "MA 7" ~ 18    # diamond
    )
  )

p2 <- ggplot(plot_df_ma, aes(x = date, y = value, color = window, group = interaction(category, window))) +
  geom_line(alpha = 0.6) +
  geom_point(aes(shape = factor(shape)), size = 1.8, alpha = 0.8) +
  facet_wrap(~category, scales = "free_y") +
  scale_shape_manual(values = c("16" = 16, "15" = 15, "17" = 17, "18" = 18),
                     labels = c("Daily", "MA 3", "MA 5", "MA 7")) +
  labs(title = "Daily and Moving Average (MA) Trends by Category: Raw case count",
       x = "Date", y = "Cases",
       color = "Type", shape = "Type") +
  theme_minimal()
p2

save_plot("p2.jpeg", p2)

ggsave(file="MAcasecount.jpeg", p2, path = "C:/Users/Yadpiroon Siri/OneDrive - University of Yamanashi/PhD_1drive/PhD year 1/Oversea program/Clinical data/Clinic analysis",
       width= 280, height = 150, units = "mm", dpi=600)

#### plot MA incidence ####
plot_df_ma2 <- combined_df_ma %>%
  select(date, covid, infect, other, respi,
         covid_ma3, covid_ma5, covid_ma7,
         infect_ma3, infect_ma5, infect_ma7,
         other_ma3, other_ma5, other_ma7,
         respi_ma3, respi_ma5, respi_ma7) %>%
  pivot_longer(-date, names_to = "type", values_to = "value") %>%
  mutate(
    category = case_when(
      grepl("^covid", type) ~ "COVID",
      grepl("^infect", type) ~ "Infection",
      grepl("^other", type) ~ "Other",
      grepl("^respi", type) ~ "Respiratory"
    ),
    window = case_when(
      grepl("_ma3$", type) ~ "MA 3",
      grepl("_ma5$", type) ~ "MA 5",
      grepl("_ma7$", type) ~ "MA 7",
      !grepl("_ma", type) ~ "Daily"
    ),
    shape = case_when(
      window == "Daily" ~ 16,  # circle
      window == "MA 3" ~ 15,   # square
      window == "MA 5" ~ 17,   # triangle
      window == "MA 7" ~ 18    # diamond
    )
  )

p3 <- ggplot(plot_df_ma2, aes(x = date, y = value, color = window, group = interaction(category, window))) +
  geom_line(alpha = 0.6) +
  geom_point(aes(shape = factor(shape)), size = 1.8, alpha = 0.8) +
  facet_wrap(~category, scales = "free_y") +
  scale_shape_manual(values = c("16" = 16, "15" = 15, "17" = 17, "18" = 18),
                     labels = c("Daily", "MA 3", "MA 5", "MA 7")) +
  labs(title = "Daily and Moving Average (MA) Trends by Category: Incidence",
       x = "Date", y = "Incidence",
       color = "Type", shape = "Type") +
  theme_minimal()
p3

save_plot("p3.jpeg", p3)

ggsave(file="MAincidence.jpeg", p3, path = "C:/Users/Yadpiroon Siri/OneDrive - University of Yamanashi/PhD_1drive/PhD year 1/Oversea program/Clinical data/Clinic analysis",
       width= 280, height = 150, units = "mm", dpi=600)

#### plot LM case count ####
plot_df <- combined_df2_lag %>%
  select(date, covid, infect, other, respi,
         covid_lag3, covid_lag5, covid_lag7,
         infect_lag3, infect_lag5, infect_lag7,
         other_lag3, other_lag5, other_lag7,
         respi_lag3, respi_lag5, respi_lag7) %>%
  pivot_longer(-date, names_to = "type", values_to = "value") %>%
  mutate(
    category = case_when(
      grepl("^covid", type) ~ "COVID",
      grepl("^infect", type) ~ "Infection",
      grepl("^other", type) ~ "Other",
      grepl("^respi", type) ~ "Respiratory"
    ),
    window = case_when(
      grepl("_lag3$", type) ~ "Lag 3",
      grepl("_lag5$", type) ~ "Lag 5",
      grepl("_lag7$", type) ~ "Lag 7",
      !grepl("_lag", type) ~ "Daily"
    ),
    shape = case_when(
      window == "Daily" ~ 16,   # circle
      window == "Lag 3" ~ 15,   # square
      window == "Lag 5" ~ 17,   # triangle
      window == "Lag 7" ~ 18    # diamond
    )
  )
ggplot(plot_df, aes(x = date, y = value, color = window, group = interaction(category, window))) +
  geom_line(alpha = 0.6) +
  geom_point(aes(shape = factor(shape)), size = 1.8, alpha = 0.8) +
  facet_wrap(~category, scales = "free_y") +
  scale_shape_manual(values = c("16" = 16, "15" = 15, "17" = 17, "18" = 18),
                     labels = c("Daily", "Lag 3", "Lag 5", "Lag 7")) +
  labs(title = "Daily and Lagged Case Count by Category: Raw case count",
       x = "Date", y = "Cases",
       color = "Type", shape = "Type") +
  theme_minimal()
#### plot LM incidence ####
plot_df2 <- combined_df_lag %>%
  select(date, covid, infect, other, respi,
         covid_lag3, covid_lag5, covid_lag7,
         infect_lag3, infect_lag5, infect_lag7,
         other_lag3, other_lag5, other_lag7,
         respi_lag3, respi_lag5, respi_lag7) %>%
  pivot_longer(-date, names_to = "type", values_to = "value") %>%
  mutate(
    category = case_when(
      grepl("^covid", type) ~ "COVID",
      grepl("^infect", type) ~ "Infection",
      grepl("^other", type) ~ "Other",
      grepl("^respi", type) ~ "Respiratory"
    ),
    window = case_when(
      grepl("_lag3$", type) ~ "Lag 3",
      grepl("_lag5$", type) ~ "Lag 5",
      grepl("_lag7$", type) ~ "Lag 7",
      !grepl("_lag", type) ~ "Daily"
    ),
    shape = case_when(
      window == "Daily" ~ 16,   # circle
      window == "Lag 3" ~ 15,   # square
      window == "Lag 5" ~ 17,   # triangle
      window == "Lag 7" ~ 18    # diamond
    )
  )
ggplot(plot_df2, aes(x = date, y = value, color = window, group = interaction(category, window))) +
  geom_line(alpha = 0.6) +
  geom_point(aes(shape = factor(shape)), size = 1.8, alpha = 0.8) +
  facet_wrap(~category, scales = "free_y") +
  scale_shape_manual(values = c("16" = 16, "15" = 15, "17" = 17, "18" = 18),
                     labels = c("Daily", "Lag 3", "Lag 5", "Lag 7")) +
  labs(title = "Daily and Lagged Case Count by Category: Incidence",
       x = "Date", y = "Cases",
       color = "Type", shape = "Type") +
  theme_minimal()
