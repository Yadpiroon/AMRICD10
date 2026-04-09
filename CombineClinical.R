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

####data cleaning set1####
library(readr)
Clinical_data <- read_csv("Clinical data.csv",
                          col_types = cols(date = col_date(format = "%m/%d/%Y"),
                                           age = col_number(), treat_date = col_date(format = "%m/%d/%Y"),
                                           onset = col_date(format = "%m/%d/%Y"),
                                           diag_date = col_date(format = "%m/%d/%Y")))
head(Clinical_data)

tabyl(Clinical_data$gender, sort = TRUE) #89071 10270
tabyl(Clinical_data$icd, sort = TRUE) #n not equl

oct_data <- Clinical_data %>%
  filter(date >= as.Date("2024-10-01") & date <= as.Date("2024-10-31"))
icd_counts <- oct_data %>%
  group_by(date, gender, icd) %>%
  summarize(count = n(), .groups = "drop")
daily_icd_gender_table <- icd_counts %>%
  pivot_wider(names_from = icd, values_from = count, values_fill = 0)
full_dates <- expand.grid(
  date = seq(as.Date("2024-10-01"), as.Date("2024-10-31"), by = "day"),
  gender = unique(Clinical_data$gender)
)
final_table_gender <- full_dates %>%
  left_join(daily_icd_gender_table, by = c("date", "gender")) %>%
  replace(is.na(.), 0)

print(final_table_gender)

selected_icds <- c("A630", "B084", "J18", "J10", "A90", "B085", "A57", "G039",
                   "B172", "A182", "B171", "A830", "A06", "B06", "A91", "A010")
columns_to_keep <- c("date", "gender", selected_icds)
columns_available <- intersect(columns_to_keep, colnames(final_table_gender))
icd16set1 <- final_table_gender[, columns_available]
head(icd16set1)
write_xlsx(icd16set1, path = "icd16set1.xlsx")

####data cleaning set2####
library(readr)
raw_clinical_data_set_2 <- read_csv("raw_clinical_data_set_2.csv",
                                    col_types = cols(icd = col_character()))
head(raw_clinical_data_set_2)

raw_clinical_data_set_2 <- raw_clinical_data_set_2 %>%
  rename(gender = sex) %>%
  mutate(gender = recode(gender,
                         "male" = "M",
                         "female" = "W"))
head(raw_clinical_data_set_2)
selected_icds <- c("A630", "B084", "J18", "J10", "A90", "B085", "A57", "G039",
                   "B172", "A182", "B171", "A830", "A06", "B06", "A91", "A010")

long_data <- raw_clinical_data_set_2 %>%
  pivot_longer(
    cols = matches("^\\d{1,2}/\\d{1,2}/\\d{4}$"),  # Matches date columns like "2/1/2024"
    names_to = "date",
    values_to = "case_count"
  ) %>%
  mutate(
    date = as.Date(date, format = "%m/%d/%Y")  # Convert to Date format
  )

filtered_data <- long_data %>%
  filter(icd %in% selected_icds)
head(filtered_data)
filtered_data_simple <- filtered_data %>%
  select(date, gender, icd, case_count)
head(filtered_data_simple)

selected_icds <- c("A630", "B084", "J18", "J10", "A90", "B085", "A57", "G039",
                   "B172", "A182", "B171", "A830", "A06", "B06", "A91", "A010")
filtered_icd16_data <- filtered_data_simple %>%
  filter(icd %in% selected_icds)
head(filtered_icd16_data)
write_xlsx(filtered_icd16_data, path = "filtered_icd16_data.xlsx")

#### import after cleaning####

library(readr)
gene <- read_csv("gene.csv", col_types = cols(Date = col_character(),
                                              intl = col_number(), sul = col_number(),
                                              ndm = col_number(), ctx = col_number(),
                                              tet = col_number(), amp = col_number(),
                                              van = col_number(), tem = col_number()))
gene$Date <- dmy(gene$Date)
head(gene)



library(readr)
case <- read_csv("case.csv", col_types = cols(No = col_character(),
                                              date = col_character(), gender = col_character(),
                                              A630 = col_number(), B084 = col_number(),
                                              J18 = col_number(), J10 = col_number(),
                                              A90 = col_number(), B085 = col_number(),
                                              A57 = col_number(), G039 = col_number(),
                                              B172 = col_number(), A182 = col_number(),
                                              B171 = col_number(), A830 = col_number(),
                                              A06 = col_number(), B06 = col_number(),
                                              A91 = col_number(), A010 = col_number()))
case$date <- dmy(case$date)
head(case)

#### gene three day ####

target_dates <- dmy(c("7-Oct-24", "15-Oct-24", "11-Feb-25"))
summary_gene <- gene %>%
  filter(Date %in% target_dates) %>%
  group_by(Date, Site) %>%
  summarise(across(where(is.numeric), mean, na.rm = TRUE), .groups = "drop")
summary_gene

summary(gene$intl)
summary(gene$sul)
summary(gene$ndm)
summary(gene$ctx)
summary(gene$tet)
summary(gene$amp)
summary(gene$van)
summary(gene$tem)
sd(gene$intl)
sd(gene$sul)
sd(gene$ndm)
sd(gene$ctx)
sd(gene$tet)
sd(gene$amp)
sd(gene$van)
sd(gene$tem)
shapiro.test(gene$intl) #p-value = 0.2265 #
shapiro.test(gene$sul) #p-value = 0.8083 #
shapiro.test(gene$ndm) #p-value = 0.03794
shapiro.test(gene$ctx) #p-value = 0.06956 #
shapiro.test(gene$tet) #p-value = 0.001621
shapiro.test(gene$amp) #p-value = 0.001089
shapiro.test(gene$van) #p-value = 1.481e-10
shapiro.test(gene$tem) #p-value = 0.2788 #

#### no site different ####

river_data <- gene %>%
  filter(Site == "river")
head(river_data)
wastewater_data <- gene %>%
  filter(Site == "wastewater")

summary(river_data$intl)
summary(river_data$sul)
summary(river_data$ndm)
summary(river_data$ctx)
summary(river_data$tet)
summary(river_data$amp)
summary(river_data$van)
summary(river_data$tem)
summary(wastewater_data$intl)
summary(wastewater_data$sul)
summary(wastewater_data$ndm)
summary(wastewater_data$ctx)
summary(wastewater_data$tet)
summary(wastewater_data$amp)
summary(wastewater_data$van)
summary(wastewater_data$tem)
sd(river_data$intl)
sd(river_data$sul)
sd(river_data$ndm)
sd(river_data$ctx)
sd(river_data$tet)
sd(river_data$amp)
sd(river_data$van)
sd(river_data$tem)
sd(wastewater_data$intl)
sd(wastewater_data$sul)
sd(wastewater_data$ndm)
sd(wastewater_data$ctx)
sd(wastewater_data$tet)
sd(wastewater_data$amp)
sd(wastewater_data$van)
sd(wastewater_data$tem)
shapiro.test(river_data$intl)
shapiro.test(river_data$sul)
shapiro.test(river_data$ndm)
shapiro.test(river_data$ctx)
shapiro.test(river_data$tet)
shapiro.test(river_data$amp)
shapiro.test(river_data$van)
shapiro.test(river_data$tem)
shapiro.test(wastewater_data$intl)
shapiro.test(wastewater_data$sul)
shapiro.test(wastewater_data$ndm)
shapiro.test(wastewater_data$ctx)
shapiro.test(wastewater_data$tet)
shapiro.test(wastewater_data$amp)
shapiro.test(wastewater_data$van) #non
shapiro.test(wastewater_data$tem)

one.way.anova_event <- aov(gene$intl ~ gene$Site, data = gene) #0.27
summary(one.way.anova_event)
TukeyHSD(one.way.anova_event)

####

#### case Moving average ####
head(case)
#daily
#W + M
case_grouped <- case %>%
  mutate(
    Fecal = B084 + B085 + G039 + B172 + A06 + A010,
    Drop_Air = B084 + J18 + J10 + B085 + A182,
    Other = A91 + A90 + A830 + A630 + A57 + B171 + B06,
  )
head(case_grouped)
write_xlsx(case_grouped, path = "case_groupedxxpercentage.xlsx")

# M 59 × 26
male_data <- case_grouped %>%
  filter(gender == "M")


# W 59 × 26
female_data <- case_grouped %>%
  filter(gender == "W")

# all
case_grouped_allxx <- case_grouped %>%
  group_by(date) %>%
  summarise(across(where(is.numeric), sum, na.rm = TRUE), .groups = "drop")
case_grouped_allxx
write_xlsx(case_grouped_allxx, path = "case_grouped_allxx.xlsx")

male_data
female_data
case_grouped_allxx

case_grouped_all <- case_grouped %>%
  group_by(date) %>%
  summarise(across(where(is.numeric), sum, na.rm = TRUE), .groups = "drop")
case_grouped_all
write_xlsx(case_grouped_all, path = "case_grouped_all.xlsx")

male_data
female_data
case_grouped_allxx

#three days
target_dates <- ymd(c("2024-10-07", "2024-10-15", "2025-02-25"))

#3 × 17 W + M date + icd
three_caseall <- case_grouped %>%
  filter(date %in% target_dates) %>%
  group_by(date) %>%
  summarise(across(where(is.numeric), mean, na.rm = TRUE), .groups = "drop")

# M
three_caseM <- male_data %>%
  filter(date %in% target_dates) %>%
  group_by(date) %>%
  summarise(across(where(is.numeric), mean, na.rm = TRUE), .groups = "drop")


# W
three_caseW <- female_data %>%
  filter(date %in% target_dates) %>%
  group_by(date) %>%
  summarise(across(where(is.numeric), mean, na.rm = TRUE), .groups = "drop")

three_caseall
three_caseM
three_caseW
####Chi-square test ####
head(case_grouped)

#cut only 16#
case_grouped2 <- case_grouped[, 1:19]
case_grouped2

# Packages
library(dplyr)
library(purrr)
library(tidyr)
library(stringr)

# --- 1) Choose the columns to analyze (everything except No/date/gender) ---
var_cols <- setdiff(names(case_grouped2), c("No", "date", "gender"))

# --- 2) Aggregate counts by gender for each variable -----------------------
agg <- case_grouped2 %>%
  group_by(gender) %>%
  summarise(across(all_of(var_cols), ~ sum(.x, na.rm = TRUE)), .groups = "drop")

# Ensure we have both genders labeled "M" and "W"
if (!all(c("M","W") %in% agg$gender)) {
  stop("Expected genders 'M' and 'W' not found in `gender` column.")
}

# --- 3) Set the reference proportion p0 (overall male share across all vars) -
total_male   <- agg %>% filter(gender == "M") %>% select(all_of(var_cols)) %>% as.matrix() %>% sum()
total_female <- agg %>% filter(gender == "W") %>% select(all_of(var_cols)) %>% as.matrix() %>% sum()
grand_total  <- total_male + total_female

# If everything is zero, bail
if (grand_total == 0) stop("All counts are zero across variables; no test possible.")

p0 <- total_male / grand_total  # overall male proportion across all variables

# --- 4) Helper to test one variable ----------------------------------------
test_one_var <- function(vname) {
  male   <- agg %>% filter(gender == "M") %>% pull({{ vname }})
  female <- agg %>% filter(gender == "W") %>% pull({{ vname }})
  total  <- male + female

  # Handle degenerate variable with zero total
  if (total == 0) {
    return(tibble(
      variable = vname, male = male, female = female, total = total,
      exp_male = NA_real_, exp_female = NA_real_,
      test = NA_character_, statistic = NA_real_, df = NA_integer_,
      p_value = NA_real_, note = "All-zero variable; skipped"
    ))
  }

  # Expected counts under H0: Male proportion = p0
  exp_m <- total * p0
  exp_f <- total * (1 - p0)

  # Rule of thumb for chi-square: all expected >= 5
  use_binom <- (exp_m < 5) || (exp_f < 5)

  if (use_binom) {
    bt <- binom.test(x = male, n = total, p = p0, alternative = "two.sided")
    tibble(
      variable = vname, male = male, female = female, total = total,
      exp_male = round(exp_m, 3), exp_female = round(exp_f, 3),
      test = "Binomial (small expected)", statistic = NA_real_, df = NA_integer_,
      p_value = bt$p.value, note = "Expected < 5 → binomial test"
    )
  } else {
    ct <- suppressWarnings(
      chisq.test(x = c(male, female), p = c(p0, 1 - p0), correct = FALSE)
    )
    tibble(
      variable = vname, male = male, female = female, total = total,
      exp_male = round(exp_m, 3), exp_female = round(exp_f, 3),
      test = "Chi-square (good fit)", statistic = unname(ct$statistic),
      df = unname(ct$parameter), p_value = ct$p.value, note = ""
    )
  }
}

# --- 5) Run across all variables, adjust p-values ---------------------------
results <- map_dfr(var_cols, test_one_var) %>%
  mutate(p_adj_BH = p.adjust(p_value, method = "BH"),
         signif_0.05_BH = ifelse(is.na(p_adj_BH), NA, p_adj_BH < 0.05)) %>%
  arrange(p_value)

# --- 6) Nice view -----------------------------------------------------------
results
write_xlsx(results, path = "resultsgenderfq.xlsx")


#### normalized ####
case_grouped_all
male_data
female_data

male_pop <- 2508520
female_pop <- 2874718
pop <- 5383238

male_data_norm <- male_data %>%
  mutate(across(where(is.numeric), ~ (.x / male_pop) * 100000))

female_data_norm <- female_data %>%
  mutate(across(where(is.numeric), ~ (.x / female_pop) * 100000))

case_grouped_all_normx <- case_grouped_all %>%
  mutate(across(where(is.numeric), ~ (.x / pop) * 100000))

case_grouped_all_norm <- case_grouped_all %>%
  mutate(across(where(is.numeric), ~ (.x / pop) * 100000))

case_grouped_all_norm
case_grouped_all_normx
male_data_norm
female_data_norm


#three days
three_caseall_norm <- case_grouped_all_norm %>%
  filter(date %in% target_dates) %>%
  group_by(date) %>%
  summarise(across(where(is.numeric), mean, na.rm = TRUE), .groups = "drop")

three_caseM_norm <- male_data_norm %>%
  filter(date %in% target_dates) %>%
  group_by(date) %>%
  summarise(across(where(is.numeric), mean, na.rm = TRUE), .groups = "drop")

three_caseW_norm <- female_data_norm %>%
  filter(date %in% target_dates) %>%
  group_by(date) %>%
  summarise(across(where(is.numeric), mean, na.rm = TRUE), .groups = "drop")

three_caseall_norm
three_caseM_norm
three_caseW_norm

case
ncol(case) #177 done

library(dplyr)

male_pop   <- 2508520
female_pop <- 2874718

final_incidencex <- case %>%
  mutate(
    .den = if_else(gender == "M", male_pop, female_pop),
    across(where(is.numeric) & !any_of("No"), ~ .x / .den * 1e5)
  ) %>%
  select(-.den)

final_incidencex

case_grouped_all_norm <- final_incidencex %>%
  group_by(date) %>%
  summarise(across(where(is.numeric), sum, na.rm = TRUE), .groups = "drop")
case_grouped_all_norm

case_groupedxall_norm <- case_grouped_all_normx %>%
  mutate(
    Fecal = B084 + B085 + G039 + B172 + A06 + A010,
    Drop_Air = B084 + J18 + J10 + B085 + A182,
    Vec = A91 + A90 + A830,
    Cont = A630 + A57,
    Blood = B171,
    Vert = B06
  )
head(case_groupedxall_norm)

case_grouped_all_normx <- final_incidencex %>%
  group_by(date) %>%
  summarise(across(where(is.numeric), sum, na.rm = TRUE), .groups = "drop")
case_grouped_all_normx

case_groupedxall_normx <- case_grouped_all_normx %>%
  mutate(
    Fecal = B084 + B085 + G039 + B172 + A06 + A010,
    Drop_Air = B084 + J18 + J10 + B085 + A182,
    Vec = A91 + A90 + A830,
    Cont = A630 + A57,
    Blood = B171,
    Vert = B06
  )
head(case_groupedxall_normx)

#### moving average ####
library(zoo)
library(dplyr)
### non norm
case_grouped
male_data
female_data


calculate_MA <- function(df, date_col = "date", window_sizes = c(3, 5, 7)) {
  df_ma <- df

  # Identify numeric columns only (excluding date)
  numeric_cols <- df %>%
    select(where(is.numeric)) %>%
    select(-any_of(date_col)) %>%
    colnames()

  # Calculate MAs
  for (col in numeric_cols) {
    for (k in window_sizes) {
      new_col <- paste0(col, "_ma", k)
      df_ma[[new_col]] <- rollmean(df[[col]], k = k, fill = NA, align = "right")
    }
  }

  # --- Reorder columns ---
  # Separate original and MA columns
  base_cols <- setdiff(names(df_ma), paste0(rep(numeric_cols, each = length(window_sizes)), "_ma", rep(window_sizes, times = length(numeric_cols))))
  ma_cols <- names(df_ma)[!(names(df_ma) %in% base_cols)]

  # Extract MA columns ordered by ma3, ma5, ma7
  ma_ordered <- unlist(lapply(window_sizes, function(k) {
    grep(paste0("_ma", k, "$"), ma_cols, value = TRUE)
  }))

  # Final reordered data frame
  df_ma <- df_ma[, c(base_cols, ma_ordered)]

  return(df_ma)
}

# Apply to your data
case_grouped_ma <- calculate_MA(case_grouped)
male_data_ma    <- calculate_MA(male_data)
female_data_ma  <- calculate_MA(female_data)
case_grouped_ma
male_data_ma
female_data_ma

#three
three_case_grouped_ma <- case_grouped_ma %>%
  filter(date %in% target_dates) %>%
  group_by(date) %>%
  summarise(across(where(is.numeric), mean, na.rm = TRUE), .groups = "drop")

three_male_data_ma <- male_data_ma %>%
  filter(date %in% target_dates) %>%
  group_by(date) %>%
  summarise(across(where(is.numeric), mean, na.rm = TRUE), .groups = "drop")


three_female_data_ma <- female_data_ma %>%
  filter(date %in% target_dates) %>%
  group_by(date) %>%
  summarise(across(where(is.numeric), mean, na.rm = TRUE), .groups = "drop")
three_female_data_ma

three_case_grouped_ma
three_male_data_ma
three_female_data_ma


### norm
case_grouped_all_norm


case_grouped_all_norm
case_grouped_all_normx
male_data_norm
female_data_norm


calculate_MA_norm <- function(df, date_col = "date", window_sizes = c(3, 5, 7)) {
  df_ma <- df

  # Identify numeric columns only (excluding date)
  numeric_cols <- df %>%
    select(where(is.numeric)) %>%
    select(-any_of(date_col)) %>%
    colnames()

  for (col in numeric_cols) {
    for (k in window_sizes) {
      new_col <- paste0(col, "_ma", k)
      df_ma[[new_col]] <- rollmean(df[[col]], k = k, fill = NA, align = "right")
    }
  }

  return(df_ma)
}

case_grouped_ma_norm <- calculate_MA_norm(case_grouped_all_norm)
male_data_ma_norm    <- calculate_MA_norm(male_data_norm)
female_data_ma_norm  <- calculate_MA_norm(female_data_norm)
case_grouped_ma_norm
male_data_ma_norm
female_data_ma_norm

#three
three_case_grouped_ma_norm <- case_grouped_ma_norm %>%
  filter(date %in% target_dates) %>%
  group_by(date) %>%
  summarise(across(where(is.numeric), mean, na.rm = TRUE), .groups = "drop")

three_male_data_ma_norm <- male_data_ma_norm %>%
  filter(date %in% target_dates) %>%
  group_by(date) %>%
  summarise(across(where(is.numeric), mean, na.rm = TRUE), .groups = "drop")

three_female_data_ma_norm <- female_data_ma_norm %>%
  filter(date %in% target_dates) %>%
  group_by(date) %>%
  summarise(across(where(is.numeric), mean, na.rm = TRUE), .groups = "drop")

three_case_grouped_ma_norm
three_male_data_ma_norm
three_female_data_ma_norm

#### combine gene & case three day ####
# gene
summary_gene

# gene in site
river_summary_gene <- summary_gene %>%
  filter(Site == "river")
wastewater_summary_gene <- summary_gene %>%
  filter(Site == "wastewater")

river_summary_gene
wastewater_summary_gene

# daily
case_grouped
male_data
female_data

case_grouped_all_norm
case_grouped_all_normx
male_data_norm
female_data_norm

three_caseall
three_caseM
three_caseW

three_caseall_norm
three_caseM_norm
three_caseW_norm


three_case_grouped_ma
three_male_data_ma
three_female_data_ma

# MA
case_grouped_ma
male_data_ma
female_data_ma

case_grouped_ma_norm
male_data_ma_norm
female_data_ma_norm

three_case_grouped_ma
three_male_data_ma
three_female_data_ma

three_case_grouped_ma_norm
three_male_data_ma_norm
three_female_data_ma_norm

#### correlation ####
library(dplyr)
library(corrplot)

#ww
ww <- wastewater_summary_gene[, 3:10]
allcase <- three_caseall[, 2:17]
ww <- wastewater_summary_gene[, 3:10] %>%
  select(where(is.numeric)) %>%
  select(where(~ var(.x, na.rm = TRUE) > 0))
allcase <- three_caseall[, 2:17] %>%
  select(where(is.numeric)) %>%
  select(where(~ var(.x, na.rm = TRUE) > 0))
if (nrow(ww) != nrow(allcase)) {
  stop("❌ Number of rows do not match between 'ww' and 'allcase'")
}
cor_matrix <- cor(ww, allcase, method = "spearman", use = "complete.obs")
corrplot(cor_matrix, method = "color", type = "upper", tl.cex = 0.7, addCoef.col = "black")

#rv
rv <- river_summary_gene[, 3:10]
allcase <- three_caseall[, 2:17]
rv <- river_summary_gene[, 3:10] %>%
  select(where(is.numeric)) %>%
  select(where(~ var(.x, na.rm = TRUE) > 0))
allcase <- three_caseall[, 2:17] %>%
  select(where(is.numeric)) %>%
  select(where(~ var(.x, na.rm = TRUE) > 0))
if (nrow(rv) != nrow(allcase)) {
  stop("❌ Number of rows do not match between 'ww' and 'allcase'")
}
cor_matrix <- cor(rv, allcase, method = "spearman", use = "complete.obs")
corrplot(cor_matrix, method = "color", type = "upper", tl.cex = 0.7, addCoef.col = "black")

#ww x norm
ww <- wastewater_summary_gene[, 3:10]
allcase_norm <- three_caseall_norm[, 2:17]
allcase_norm
ww <- wastewater_summary_gene[, 3:10] %>%
  select(where(is.numeric)) %>%
  select(where(~ var(.x, na.rm = TRUE) > 0))
allcase_norm <- three_caseall_norm[, 2:17] %>%
  select(where(is.numeric)) %>%
  select(where(~ var(.x, na.rm = TRUE) > 0))
if (nrow(ww) != nrow(allcase_norm)) {
  stop("❌ Number of rows do not match between 'ww' and 'allcase'")
}
cor_matrix <- cor(ww, allcase_norm, method = "spearman", use = "complete.obs")
corrplot(cor_matrix, method = "color", type = "upper", tl.cex = 0.7, addCoef.col = "black")

#ww x norm5
View(three_case_grouped_ma)
ww <- wastewater_summary_gene[, 3:10]
allcase_norm <- three_case_grouped_ma[, 2:17]
allcase_norm
ww <- wastewater_summary_gene[, 3:10] %>%
  select(where(is.numeric)) %>%
  select(where(~ var(.x, na.rm = TRUE) > 0))
allcase_norm <- three_caseall_norm[, 2:17] %>%
  select(where(is.numeric)) %>%
  select(where(~ var(.x, na.rm = TRUE) > 0))
if (nrow(ww) != nrow(allcase_norm)) {
  stop("❌ Number of rows do not match between 'ww' and 'allcase'")
}
cor_matrix <- cor(ww, allcase_norm, method = "spearman", use = "complete.obs")
corrplot(cor_matrix, method = "color", type = "upper", tl.cex = 0.7, addCoef.col = "black")

#### Daily two month graph####
library(ggplot2)

case_grouped_allxx
case_groupedxall_normx

group_cols <- intersect(names(case_grouped_allxx),
                        c("Fecal","Drop_Air","Vec","Cont","Blood","Vert"))

library(readr)
case <- read_csv("case.csv", col_types = cols(No = col_character(),
                                              date = col_character(), gender = col_character(),
                                              A630 = col_number(), B084 = col_number(),
                                              J18 = col_number(), J10 = col_number(),
                                              A90 = col_number(), B085 = col_number(),
                                              A57 = col_number(), G039 = col_number(),
                                              B172 = col_number(), A182 = col_number(),
                                              B171 = col_number(), A830 = col_number(),
                                              A06 = col_number(), B06 = col_number(),
                                              A91 = col_number(), A010 = col_number()))
case$date <- dmy(case$date)
head(case)
case <- case[, 2:19]
ncol(case) #177 done
case
library(dplyr)

male_pop   <- 2508520
female_pop <- 2874718

final_incidencex <- case %>%
  mutate(
    .den = if_else(gender == "M", male_pop, female_pop),
    across(where(is.numeric) & !any_of("No"), ~ .x / .den * 1e5)
  ) %>%
  select(-.den)

final_incidencex


male_pop   <- 2508520
female_pop <- 2874718
total_pop  <- male_pop + female_pop

# 1) Sex-specific incidence from your 'case' (has gender + numeric disease columns)
final_incidencex <- case %>%
  mutate(.den = if_else(gender == "M", male_pop, female_pop)) %>%
  mutate(across(where(is.numeric) & !any_of("No"), ~ .x / .den * 1e5)) %>%
  select(-.den)   # rates per 100k, still one row per gender per date
final_incidencex
# 2) Overall incidence via population-weighted average of the sex-specific rates
rate_cols <- names(final_incidencex)[sapply(final_incidencex, is.numeric) & names(final_incidencex)!="No"]

overall_incidence <- final_incidencex %>%
  mutate(weight = if_else(gender == "M", male_pop, female_pop)) %>%
  group_by(date) %>%
  summarise(
    across(all_of(rate_cols), ~ weighted.mean(.x, w = weight, na.rm = TRUE)),
    .groups = "drop"
  )

# 3) (Equivalent check) Overall incidence from raw totals / total population
overall_from_raw <- case %>%
  group_by(date) %>%
  summarise(across(all_of(rate_cols), sum, na.rm = TRUE), .groups = "drop") %>%
  mutate(across(all_of(rate_cols), ~ .x / total_pop * 1e5))
overall_from_raw

write_xlsx(overall_from_raw, path = "overall_from_raw.xlsx")
#####Group ICD-10####
# Step 1: Convert wide to long format
long_icdx <- case %>%
  pivot_longer(cols = -c(date, gender), names_to = "icd_code", values_to = "count")
long_icdx

# Step 2: Assign ICD group category
long_icdx <- long_icdx %>%
  mutate(category = case_when(
    icd_code %in% c("B084", "B085", "G039", "B172", "A06", "A010") ~ "Fecal",
    icd_code %in% c("J18", "J10", "B085", "A182") ~ "Drop_Air",
    icd_code %in% c("A91", "A90", "A830", "A630", "A57", "B171", "B06") ~ "Other",
    TRUE ~ "unknown"
  ))
long_icdx

# Step 3: Summarize total counts per category per date and gender
summary_dfx <- long_icdx %>%
  group_by(date, gender, category) %>%
  summarize(total = sum(count), .groups = "drop")
summary_dfx

# Step 4: Pivot to wide format: one column per category
final_grouped_dfx <- summary_dfx %>%
  pivot_wider(names_from = category, values_from = total, values_fill = 0)

# Step 5: Save to Excel
write_xlsx(final_grouped_dfx, path = "new_table_case_count_by_gender_groupxx.xlsx")
print(final_grouped_dfx)

# Get top 3 ICD codes with highest count for each category
top_icd_by_categoryx <- long_icdx %>%
  group_by(category, icd_code) %>%
  summarize(total_count = sum(count), .groups = "drop") %>%
  arrange(category, desc(total_count)) %>%
  group_by(category) %>%
  slice_max(order_by = total_count, n = 3, with_ties = FALSE)
print(top_icd_by_categoryx)

#incidence
# Step 1: Convert wide to long format
long_icd2x <- overall_from_raw %>%
  pivot_longer(cols = -c(date), names_to = "icd_code", values_to = "count")
long_icd2x

# Step 2: Assign ICD group category
long_icd2x <- long_icd2x %>%
  mutate(category = case_when(
    icd_code %in% c("B084", "B085", "G039", "B172", "A06", "A010") ~ "Fecal",
    icd_code %in% c("J18", "J10", "B085", "A182") ~ "Drop_Air",
    icd_code %in% c("A91", "A90", "A830", "A630", "A57", "B171", "B06") ~ "Other",
    TRUE ~ "unknown"
  ))
long_icd2x

# Step 3: Summarize total counts per category per date and gender
summary_df2x <- long_icd2x %>%
  group_by(date, category) %>%
  summarize(total = sum(count), .groups = "drop")
summary_df2x
write_xlsx(summary_df2x, path = "summary_df2x.xlsx")
# Step 4: Pivot to wide format: one column per category
final_grouped_df2x <- summary_df2x %>%
  pivot_wider(names_from = category, values_from = total, values_fill = 0)

# Step 5: Save to Excel
write_xlsx(final_grouped_df2x, path = "new_table_case_count_by_gender_group2x.xlsx")
print(final_grouped_df2x)

# Get top 3 ICD codes with highest count for each category
top_icd_by_category2x <- long_icd2x %>%
  group_by(category, icd_code) %>%
  summarize(total_count = sum(count), .groups = "drop") %>%
  arrange(category, desc(total_count)) %>%
  group_by(category) %>%
  slice_max(order_by = total_count, n = 3, with_ties = FALSE)
print(top_icd_by_category2x)

#####combine date W + M #group code####
#incidence
combined_df2x <- final_grouped_df2x %>%
  filter(
    (date >= as.Date("2024-10-01") & date <= as.Date("2024-10-31")) |
      (date >= as.Date("2025-02-01") & date <= as.Date("2025-02-28"))
  ) %>%
  group_by(date) %>%
  summarize(
    across(c(Drop_Air, Fecal, Other), sum, na.rm = TRUE),
    .groups = "drop"
  )

print(combined_df2x)

#case count
combined_dfx <- final_grouped_dfx %>%
  filter(
    (date >= as.Date("2024-10-01") & date <= as.Date("2024-10-31")) |
      (date >= as.Date("2025-02-01") & date <= as.Date("2025-02-28"))
  ) %>%
  group_by(date) %>%
  summarize(
    across(c(Drop_Air, Fecal, Other), sum, na.rm = TRUE),
    .groups = "drop"
  )

print(combined_dfx)

##### graph month ####
library(ggplot2)
library(tidyr)
library(dplyr)

# Label the source for each data set
combined_dfx$source <- "Raw Case Count"
combined_df2x$source <- "Incidence Rate (per 100k)"

# Combine data set
plot_df <- bind_rows(combined_dfx, combined_df2x)

# Set factor levels to control facet order (case count on top)
plot_df$source <- factor(plot_df$source, levels = c("Raw Case Count", "Incidence Rate (per 100k)"))

# Pivot to long format
plot_long <- plot_df %>%
  pivot_longer(cols = c(Drop_Air, Fecal, Other),
               names_to = "category",
               values_to = "value")

# Plot
plot_long <- plot_long %>%
  mutate(date_label = format(date, "%m-%d-%y"),
         date_factor = factor(date_label, levels = unique(date_label)))

# Plot using factor instead of continuous date
p1 <- ggplot(plot_long, aes(x = date_factor, y = value, color = category, group = category)) +
  geom_line(size = 1) +
  geom_point(size = 2) +
  facet_wrap(~source, scales = "free_y", ncol = 1) +
  labs(x = "Date", y = "Value", title = "Daily Trend by Disease Category") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, size = 8))

p1

save_plot("p1.jpeg", p1)

ggsave(file="dailyplot.jpeg", p1, width= 280, height = 150, units = "mm", dpi=600)


#man -2 is case count
final_grouped_df2x

library(tidyr)
library(dplyr)
library(tidyr)
library(dplyr)
library(ggplot2)

# Reshape to long format
plot_data <- final_grouped_dfx %>%
  pivot_longer(cols = c(Drop_Air, Fecal, Other),
               names_to = "category",
               values_to = "value") %>%
  mutate(date_factor = factor(format(date, "%m-%d-%y"),
                              levels = unique(format(date, "%m-%d-%y"))))

# Plot without the big gap
casep <- ggplot(plot_data, aes(x = date_factor, y = value,
                      color = gender,
                      shape = gender,
                      group = interaction(category, gender))) +
  geom_line(size = 1) +
  geom_point(size = 3) +
  facet_wrap(~ category, scales = "free_y", ncol = 1) +
  labs(title = "Raw case count by Category and Gender",
       x = "Date",
       y = "Case count",
       color = "Gender",
       shape = "Gender") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, size = 8))

casep

ggsave(file="casep.jpeg", casep, width= 240, height = 150, units = "mm", dpi=600)

#man -2 is case count
final_grouped_df2x

library(dplyr)
library(tidyr)
library(ggplot2)

plot_data <- final_grouped_dfx %>%
  pivot_longer(
    cols = c(Drop_Air, Fecal, Other),
    names_to = "category",
    values_to = "value"
  ) %>%
  # cccc
    # Recode gender labels
    gender = recode(gender, M = "Male", W = "Female"),
    # keep x as ordered factor
    date_factor = factor(format(date, "%m-%d-%y"),
                         levels = unique(format(date, "%m-%d-%y")))
  )

plot_data$category <- factor(plot_data$category,
                             levels = c("Respiratory", "Fecal-oral", "Other"))
#####Figure 3 #####

casep <- ggplot(
  plot_data,
  aes(x = date_factor, y = value,
      color = gender, shape = gender,
      group = interaction(category, gender))
) +
  geom_line(size = 1) +
  geom_point(size = 3) +
  facet_wrap(~ category, scales = "fixed", ncol = 1) +
  labs(x = "Date (m/d/y)", y = "Case number", color = "Gender", shape = "Gender") +
  scale_color_discrete(breaks = c("Male", "Female")) +
  scale_shape_discrete(breaks = c("Male", "Female")) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
    strip.background = element_rect(fill = "grey95", color = NA),
    strip.text = element_text(face = "bold", size = 12),
    axis.text.x = element_text(angle = 90, vjust = 0.5, size = 8),
    # put ticks outside
    axis.ticks = element_line(color = "black"),
    axis.ticks.length = unit(0.2, "cm"),
    axis.text.x.top = element_text(margin = margin(b = 3)), # spacing for top ticks
    axis.text.y.right = element_text(margin = margin(l = 3))
  )
casep


ggsave(file="casep.jpeg", casep, width= 280, height = 150, units = "mm", dpi=600)


##### Calculate moving averages####
print(final_grouped_dfx) #grouping case
print(final_grouped_df2x) #grouping incidence

combined_df2_ma <- final_grouped_dfx
cols_to_ma <- c("Drop_Air", "Fecal", "Other")
for (col in cols_to_ma) {
  combined_df2_ma[[paste0(col, "_ma3")]] <- rollmean(final_grouped_dfx[[col]], k = 3, fill = NA, align = "right")
  combined_df2_ma[[paste0(col, "_ma5")]] <- rollmean(final_grouped_dfx[[col]], k = 5, fill = NA, align = "right")
  combined_df2_ma[[paste0(col, "_ma7")]] <- rollmean(final_grouped_dfx[[col]], k = 7, fill = NA, align = "right")
}
cat("Number of columns in the new dataset:", ncol(combined_df2_ma), "\n")
write_xlsx(combined_df2_ma, path = "grouping case_ma.xlsx")

combined_df_ma <- final_grouped_df2x
cols_to_ma <- c("Drop_Air", "Fecal", "Other")
for (col in cols_to_ma) {
  combined_df_ma[[paste0(col, "_ma3")]] <- rollmean(final_grouped_df2x[[col]], k = 3, fill = NA, align = "right")
  combined_df_ma[[paste0(col, "_ma5")]] <- rollmean(final_grouped_df2x[[col]], k = 5, fill = NA, align = "right")
  combined_df_ma[[paste0(col, "_ma7")]] <- rollmean(final_grouped_df2x[[col]], k = 7, fill = NA, align = "right")
}
cat("Number of columns in the new dataset:", ncol(combined_df_ma), "\n")
write_xlsx(combined_df_ma, path = "grouping incidence_ma.xlsx")

#### plot MA case count ####
library(dplyr)
library(tidyr)
library(ggplot2)

# ---------- 1) Helpers ----------
# reshape MA data (Daily + MA3/MA5/MA7) for Drop_Air, Fecal, Other
prep_ma_long <- function(df){
  df %>%
    select(date,
           Drop_Air, Fecal, Other,
           Drop_Air_ma3, Drop_Air_ma5, Drop_Air_ma7,
           Fecal_ma3,    Fecal_ma5,    Fecal_ma7,
           Other_ma3,    Other_ma5,    Other_ma7) %>%
    pivot_longer(-c(date), names_to = "type", values_to = "value") %>%
    mutate(
      category = case_when(
        grepl("^Drop_Air", type) ~ "Drop_Air",
        grepl("^Fecal",    type) ~ "Fecal",
        grepl("^Other",    type) ~ "Other",
        TRUE ~ "Unknown"
      ),
      window = case_when(
        grepl("_ma3$", type) ~ "MA 3",
        grepl("_ma5$", type) ~ "MA 5",
        grepl("_ma7$", type) ~ "MA 7",
        !grepl("_ma", type)  ~ "Daily"
      ),
      shape = case_when(
        window == "Daily" ~ 16,  # circle
        window == "MA 3"  ~ 15,  # square
        window == "MA 5"  ~ 17,  # triangle
        window == "MA 7"  ~ 18   # diamond
      )
    )
}


# make an ordered factor x-axis (skips empty dates between months)
make_date_factor <- function(df, fmt = "%m-%d-%y"){
  df %>%
    arrange(date) %>%
    mutate(
      date_factor = factor(
        format(date, fmt),
        levels = unique(format(date, fmt)),
        ordered = TRUE
      )
    )
}

# unified plot builder (vertical facets via ncol=1, uses date_factor to skip empty span)
plot_ma_or_lag <- function(df_long, title, ylab){
  ggplot(df_long,
         aes(x = date_factor, y = value, color = window,
             group = interaction(category, window))) +
    geom_line(alpha = 0.7) +
    geom_point(aes(shape = factor(shape)), size = 1.8, alpha = 0.9) +
    facet_wrap(~ category, scales = "free_y", ncol = 1) +  # <<< vertical facets
    scale_shape_manual(values = c("16"=16,"15"=15,"17"=17,"18"=18),
                       labels = function(x) x) +
    labs(title = title, x = "Date", y = ylab,
         color = "Type", shape = "Type") +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 90, vjust = 0.5, size = 8),
      plot.title  = element_text(face = "bold")
    )
}

# ---------- 2) MA: case count ----------
plot_df_ma_cases <- combined_df2_ma %>%
  prep_ma_long() %>%
  make_date_factor(fmt = "%m-%d-%y")

p_ma_cases <- plot_ma_or_lag(
  plot_df_ma_cases,
  title = "Daily and Moving Average (MA) by Category: Raw case count",
  ylab  = "Cases"
)

# ---------- 3) MA: incidence ----------
plot_df_ma_inc <- combined_df_ma %>%
  prep_ma_long() %>%
  make_date_factor(fmt = "%m-%d-%y")

p_ma_inc <- plot_ma_or_lag(
  plot_df_ma_inc,
  title = "Daily and Moving Average (MA) by Category: Incidence",
  ylab  = "Incidence (per 100k)"
)

# ---------- 6) Print ----------
p_ma_cases
p_ma_inc
p_lag_cases
p_lag_inc

save_plot("p_ma_cases.jpeg", p_ma_cases)
ggsave(file="p_ma_cases.jpeg", p_ma_cases, width= 280, height = 150, units = "mm", dpi=600)

save_plot("p_ma_inc.jpeg", p_ma_inc)
ggsave(file="p_ma_inc.jpeg", p_ma_inc, width= 280, height = 150, units = "mm", dpi=600)

save_plot("p_lag_cases.jpeg", p_lag_cases)
ggsave(file="p_lag_cases.jpeg", p_lag_cases, width= 280, height = 150, units = "mm", dpi=600)

save_plot("p_lag_inc.jpeg", p_lag_inc)
ggsave(file="p_lag_inc.jpeg", p_lag_inc, width= 280, height = 150, units = "mm", dpi=600)
#### Figure 4####
colnames(combined_df_ma) #grouping incidence

library(dplyr)
library(tidyr)
library(ggplot2)

prep_ma_long <- function(df){
  df %>%
    select(
      date,
      Drop_Air, Fecal, Other,
      Drop_Air_ma3, Drop_Air_ma5, Drop_Air_ma7,
      Fecal_ma3,    Fecal_ma5,    Fecal_ma7,
      Other_ma3,    Other_ma5,    Other_ma7
    ) %>%
    pivot_longer(-date, names_to = "type", values_to = "value") %>%
    mutate(
      category = case_when(
        grepl("^Drop_Air", type) ~ "Drop_Air",
        grepl("^Fecal",    type) ~ "Fecal",
        grepl("^Other",    type) ~ "Other",
        TRUE ~ "Unknown"
      ),
      window = case_when(
        grepl("_ma3$", type) ~ "MA 3",
        grepl("_ma5$", type) ~ "MA 5",
        grepl("_ma7$", type) ~ "MA 7",
        !grepl("_ma", type)  ~ "Daily"
      )
    )
}

make_date_factor <- function(df, fmt = "%m-%d-%y"){
  df %>%
    mutate(date = as.Date(date)) %>%
    arrange(date) %>%
    mutate(
      date_factor = factor(
        format(date, fmt),
        levels = unique(format(date, fmt)),
        ordered = TRUE
      )
    )
}

plot_ma_or_lag <- function(df_long, title, ylab){
  ggplot(
    df_long,
    aes(x = date_factor, y = value,
        color = window, shape = window,
        group = interaction(category, window))
  ) +
    geom_line(alpha = 0.7) +
    geom_point(size = 1.8, alpha = 0.9) +
    facet_wrap(~ category, scales = "free_y", ncol = 1) +
    scale_shape_manual(values = c("Daily" = 16, "MA 3" = 15, "MA 5" = 17, "MA 7" = 18)) +
    labs(title = title, x = "Date", y = ylab, color = "Type", shape = "Type") +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 90, vjust = 0.5, size = 8),
      plot.title  = element_text(face = "bold")
    )
}

plot_df_ma_inc <- combined_df_ma %>%
  prep_ma_long() %>%
  make_date_factor(fmt = "%m-%d-%y")

p_ma_inc <- plot_ma_or_lag(
  plot_df_ma_inc,
  title = "Daily and Moving Average (MA) by Category: Incidence",
  ylab  = "Incidence (per 100k)"
)

p_ma_inc

# Build the long-format data and recode facet labels/order
plot_df_ma_inc <- combined_df_ma %>%
  prep_ma_long() %>%
  mutate(
    # Recode facet labels
    category = dplyr::recode(category,
                             Drop_Air = "Respiratory",
                             Fecal    = "Fecal-oral",
                             Other    = "Other"),
    # Fix facet order (top→bottom)
    category = factor(category, levels = c("Respiratory", "Fecal-oral", "Other")),
    # Ensure legend order for lines/points
    window   = factor(window, levels = c("Daily", "MA 3", "MA 5", "MA 7"))
  ) %>%
  make_date_factor(fmt = "%m-%d-%y")   # keeps your compact x-axis labels

# Create the plot (same styling as your casep)
p_ma_inc <- ggplot(
  plot_df_ma_inc,
  aes(x = date_factor, y = value,
      color = window, shape = window,
      group = interaction(category, window))
) +
  geom_line(size = 1) +
  geom_point(size = 3) +
  facet_wrap(~ category, scales = "fixed", ncol = 1) +
  labs(
    title = "Daily incidence and moving averages per 100,000 population",
    x = "Date (m/d/y)",
    y = "Incidence rate/100,000 population",
    color = "Type",
    shape = "Type"
  ) +
  scale_color_discrete(breaks = c("Daily","MA 3","MA 5","MA 7")) +
  scale_shape_manual(
    values = c("Daily" = 16, "MA 3" = 15, "MA 5" = 17, "MA 7" = 18),
    breaks = c("Daily","MA 3","MA 5","MA 7")
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
    strip.background = element_rect(fill = "grey95", color = NA),
    strip.text = element_text(face = "bold", size = 12),
    axis.text.x = element_text(angle = 90, vjust = 0.5, size = 8),
    # tick marks (set negative length if you want them outside)
    axis.ticks = element_line(color = "black"),
    axis.ticks.length = unit(0.2, "cm"),
    axis.text.x.top = element_text(margin = margin(b = 3)),
    axis.text.y.right = element_text(margin = margin(l = 3)),
    plot.title = element_text(face = "bold")
  )

# Print / export
p_ma_inc
ggsave(file="p_ma_inc.jpeg", p_ma_inc, width= 280, height = 150, units = "mm", dpi=600)


#### cut only three days ####
# Pick only 3 sampling dates
target_dates <- as.Date(c("2024-10-07", "2024-10-15", "2025-02-11"))

# Helper to keep only target dates, then make an ordered factor for clean x-axis
filter_and_factor <- function(df, fmt = "%d-%b-%y") {
  df %>%
    dplyr::filter(date %in% target_dates) %>%
    dplyr::arrange(date) %>%
    dplyr::mutate(
      date_factor = factor(
        format(date, fmt),                        # e.g., "7-Oct-24", "15-Oct-24", "11-Feb-25"
        levels = format(sort(unique(date)), fmt), # keep the 3 dates in chronological order
        ordered = TRUE
      )
    )
}

# MA: case count
plot_df_ma_cases <- combined_df2_C %>%
  prep_ma_long() %>%
  filter_and_factor(fmt = "%d-%b-%y")

p_ma_cases <- plot_ma_or_lag(
  plot_df_ma_cases,
  title = "Daily and Moving Average (MA) by Category: Raw case count",
  ylab  = "Cases"
)

# MA: incidence
plot_df_ma_inc <- combined_df_ma %>%
  prep_ma_long() %>%
  filter_and_factor(fmt = "%d-%b-%y")

p_ma_inc <- plot_ma_or_lag(
  plot_df_ma_inc,
  title = "Daily and Moving Average (MA) by Category: Incidence",
  ylab  = "Incidence (per 100k)"
)

# Show or save
p_ma_cases
p_ma_inc
p_lag_cases
p_lag_inc


save_plot("p_ma_cases.jpeg", p_ma_cases)
ggsave(file="p_ma_cases.jpeg", p_ma_cases, width= 280, height = 150, units = "mm", dpi=600)

save_plot("p_ma_inc.jpeg", p_ma_inc)
ggsave(file="p_ma_inc.jpeg", p_ma_inc, width= 280, height = 150, units = "mm", dpi=600)

save_plot("p_lag_cases.jpeg", p_lag_cases)
ggsave(file="p_lag_cases.jpeg", p_lag_cases, width= 280, height = 150, units = "mm", dpi=600)

save_plot("p_lag_inc.jpeg", p_lag_inc)
ggsave(file="p_lag_inc.jpeg", p_lag_inc, width= 280, height = 150, units = "mm", dpi=600)


####three day with gene ####
target_dates <- dmy(c("7-Oct-24", "15-Oct-24", "11-Feb-25"))
summary_gene <- gene %>%
  filter(Date %in% target_dates) %>%
  group_by(Date, Site) %>%
  summarise(across(where(is.numeric), mean, na.rm = TRUE), .groups = "drop")
summary_gene

wastewater_data <- gene %>%
  filter(Site == "wastewater")
wastewater_data

library(dplyr)
library(tidyr)

# --- 0) pick the three sampling dates ---
target_dates <- as.Date(c("2024-10-07", "2024-10-15", "2025-02-11"))

# --- 1) columns to keep ---
ma_cols <- c(
  "Drop_Air","Fecal","Other",
  "Drop_Air_ma3","Drop_Air_ma5","Drop_Air_ma7",
  "Fecal_ma3","Fecal_ma5","Fecal_ma7",
  "Other_ma3","Other_ma5","Other_ma7"
)

# --- 2) if your *_lag3/5/7 columns haven't been created yet, build them once ---
make_lags <- function(df){
  df %>%
    arrange(date) %>%
    group_by(date) %>%
    mutate(
      across(c(Drop_Air, Fecal, Other),
             list(lag3 = ~ dplyr::lag(.x, 3),
                  lag5 = ~ dplyr::lag(.x, 5),
                  lag7 = ~ dplyr::lag(.x, 7)))
    ) %>%
    ungroup()
}


# --- 3) create the four requested variables -------------------------------

# A) Moving average: CASE COUNTS (from combined_df2_ma)
ma_cases_3dates <- combined_df2_ma %>%
  filter(date %in% target_dates) %>%
  select(date, all_of(ma_cols)) %>%
  arrange(date)

# B) Moving average: INCIDENCE (from combined_df_ma)
ma_inc_3dates <- combined_df_ma %>%
  filter(date %in% target_dates) %>%
  select(date, all_of(ma_cols)) %>%
  arrange(date)

# --- 4) (optional) collapse M+W into one row per date for each table ------
ma_cases_3dates_all <- ma_cases_3dates %>%
  group_by(date) %>% summarise(across(where(is.numeric), sum, na.rm = TRUE), .groups="drop")
ma_inc_3dates_all <- ma_inc_3dates %>%
  group_by(date) %>% summarise(across(where(is.numeric), sum, na.rm = TRUE), .groups="drop")

# Peek
ma_cases_3dates
ma_inc_3dates

write_xlsx(ma_cases_3dates, path = "ma_cases_3dates.xlsx")
write_xlsx(ma_inc_3dates, path = "ma_inc_3dates.xlsx")

#### correlation 2####
macase <- ma_cases_3dates[, 3:13]
mainc <- ma_inc_3dates[, 3:13]
genex <- summary_gene[, 3:10]
macase
mainc
genex

write_xlsx(macase, path = "macase.xlsx")
write_xlsx(mainc, path = "mainc.xlsx")
write_xlsx(genex, path = "genex.xlsx")

library(dplyr)
library(tidyr)
library(purrr)
library(broom)
library(writexl)
library(ggplot2)
library(forcats)

stopifnot(nrow(macase)  == nrow(genex))
stopifnot(nrow(mainc)   == nrow(genex))

# Make sure everything is numeric
macase  <- macase  %>% mutate(across(everything(), as.numeric))
mainc   <- mainc   %>% mutate(across(everything(), as.numeric))
genex   <- genex   %>% mutate(across(everything(), as.numeric))

# 1) Helper: correlation table (Pearson) for gene-matrix vs outcome-matrix
#    - genes_df: columns are genes (e.g., intl, sul, ...)
#    - outcomes_df: columns are outcomes (e.g., Drop_Air, Fecal, Other, *_ma3, etc.)
corr_table <- function(genes_df, outcomes_df, dataset_name) {
  gene_names    <- colnames(genes_df)
  outcome_names <- colnames(outcomes_df)

  expand_grid(gene = gene_names, outcome = outcome_names) %>%
    mutate(
      # for each pair run cor.test on the matching rows
      res = map2(gene, outcome, ~{
        x <- genes_df[[.x]]
        y <- outcomes_df[[.y]]
        keep <- is.finite(x) & is.finite(y)
        n <- sum(keep)
        if (n < 3) {
          tibble(r = NA_real_, r2 = NA_real_, p = NA_real_, n = n)
        } else {
          ct <- suppressWarnings(cor.test(x[keep], y[keep], method = "pearson"))
          r  <- unname(ct$estimate)
          tibble(r = r, r2 = r^2, p = ct$p.value, n = n)
        }
      })
    ) %>%
    unnest(res) %>%
    mutate(dataset = dataset_name) %>%
    select(dataset, gene, outcome, n, r, r2, p)
}

# 2) Run correlations for the 4 clinical datasets vs genes
macase_corr  <- corr_table(genex, macase,  "MA cases")
mainc_corr   <- corr_table(genex, mainc,   "MA incidence")

# 3) Export to Excel (4 sheets)
write_xlsx(
  list(
    macase_r   = macase_corr,
    mainc_r    = mainc_corr,
  ),
  path = "correlations_genes_vs_outcomes.xlsx"
)

# 4) Plot R^2 bars for each dataset
library(dplyr)
library(ggplot2)
library(forcats)
library(broom)
library(dplyr)
library(ggplot2)
library(forcats)

plot_corr_r2 <- function(corr_df, title_txt, alpha_p = 0.05) {
  # 1) palette for up to 12 outcomes (expand or trim as needed)
  my_colors <- c(
    "#1f77b4","#ff7f0e","#2ca02c","#d62728",
    "#9467bd","#8c564b","#e377c2","#7f7f7f",
    "#bcbd22","#17becf","#ff9896","#c5b0d5"
  )

  # 2) basic prep
  df <- corr_df %>%
    mutate(
      gene = fct_reorder(gene, r2, .fun = function(z) mean(z, na.rm = TRUE), .desc = TRUE),
      outcome = factor(outcome)
    )

  # ensure we have enough colors for the outcomes present
  out_levels <- levels(df$outcome)
  pal <- setNames(my_colors[seq_along(out_levels)], out_levels)

  ymax <- max(df$r2, na.rm = TRUE)
  pad  <- if (is.finite(ymax)) 0.06 * ymax else 0.06
  pos  <- position_dodge(width = 0.8)

  # 3) base plot
  p <- ggplot(df, aes(x = gene, y = r2, fill = outcome)) +
    geom_col(position = pos) +
    geom_text(aes(label = ifelse(is.na(r2), "", sprintf("%.2f", r2))),
              position = pos, vjust = -0.25, size = 3) +
    labs(title = title_txt, x = "Gene", y = expression(R^2), fill = "Outcome") +
    scale_fill_manual(values = pal) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1)
    ) +
    coord_cartesian(ylim = c(0, ymax + pad * 2))  # room for stars

  # 4) add stars only if we have p-values and any are significant
  if ("p" %in% names(df)) {
    sig_df <- df %>%
      filter(is.finite(r2), !is.na(p), p < alpha_p) %>%
      mutate(y_star = r2 + pad)
    if (nrow(sig_df) > 0) {
      p <- p + geom_text(data = sig_df,
                         aes(y = y_star, label = "*"),
                         position = pos, size = 5, color = "black")
    }
  }

  p
}

p_macase_r2   <- plot_corr_r2(macase_corr,  "R²: Genes vs Outcomes (MA cases)")
p_mainc_r2    <- plot_corr_r2(mainc_corr,   "R²: Genes vs Outcomes (MA incidence)")
p_lagcase_r2  <- plot_corr_r2(lagcase_corr, "R²: Genes vs Outcomes (Lag cases)")
p_laginc_r2   <- plot_corr_r2(laginc_corr,  "R²: Genes vs Outcomes (Lag incidence)")

# Show
p_macase_r2
p_mainc_r2
p_lagcase_r2
p_laginc_r2

save_plot("p_macase_r2.jpeg", p_macase_r2)
ggsave(file="p_macase_r2.jpeg", p_macase_r2, width= 280, height = 150, units = "mm", dpi=600)

save_plot("p_mainc_r2.jpeg", p_mainc_r2)
ggsave(file="p_mainc_r2.jpeg", p_mainc_r2, width= 280, height = 150, units = "mm", dpi=600)

save_plot("p_lagcase_r2.jpeg", p_lagcase_r2)
ggsave(file="p_lagcase_r2.jpeg", p_lagcase_r2, width= 280, height = 150, units = "mm", dpi=600)

save_plot("p_laginc_r2.jpeg", p_laginc_r2)
ggsave(file="p_laginc_r2.jpeg", p_laginc_r2, width= 280, height = 150, units = "mm", dpi=600)


