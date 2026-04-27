library(haven)
library(dplyr)
library(tidyr)
library(car)

# Load NHANES 2017-March 2020 data files
demo <- read_xpt("D:/jones/Studies/MS/Sem2/ASDS 6301/Final/Dataset/P_DEMO.XPT")
bmx <- read_xpt("D:/jones/Studies/MS/Sem2/ASDS 6301/Final/Dataset/P_BMX.XPT")
hdl <- read_xpt("D:/jones/Studies/MS/Sem2/ASDS 6301/Final/Dataset/P_HDL.XPT")
tchol <- read_xpt("D:/jones/Studies/MS/Sem2/ASDS 6301/Final/Dataset/P_TCHOL.XPT")
trigly <- read_xpt("D:/jones/Studies/MS/Sem2/ASDS 6301/Final/Dataset/P_TRIGLY.XPT")

# Merge all datasets by unique participant ID
df <- trigly %>%
  inner_join(demo, by = "SEQN") %>%
  inner_join(bmx, by = "SEQN") %>%
  inner_join(hdl, by = "SEQN") %>%
  inner_join(tchol, by = "SEQN")

# Keep only variables needed for analysis
df <- df %>%
  select(SEQN, LBXTR, BMXBMI, BMXWAIST, LBDHDD, LBXTC, RIDAGEYR, 
         RIAGENDR, RIDRETH3, INDFMPIR, SDMVPSU, SDMVSTRA, WTSAFPRP)

# Apply filters: adults 20+, valid survey weights, non-missing triglycerides
df <- df %>%
  filter(RIDAGEYR >= 20, WTSAFPRP > 0, !is.na(LBXTR))

# Impute missing continuous variables with median
df <- df %>%
  mutate(
    BMXBMI = ifelse(is.na(BMXBMI), median(BMXBMI, na.rm = TRUE), BMXBMI),
    BMXWAIST = ifelse(is.na(BMXWAIST), median(BMXWAIST, na.rm = TRUE), BMXWAIST),
    LBDHDD = ifelse(is.na(LBDHDD), median(LBDHDD, na.rm = TRUE), LBDHDD),
    LBXTC = ifelse(is.na(LBXTC), median(LBXTC, na.rm = TRUE), LBXTC),
    INDFMPIR = ifelse(is.na(INDFMPIR), median(INDFMPIR, na.rm = TRUE), INDFMPIR)
  )

# Create factor variables and dummy codes for modeling
df <- df %>%
  mutate(
    sex = factor(RIAGENDR, levels = c(1,2), labels = c("Male", "Female")),
    race = factor(RIDRETH3, levels = c(1,2,3,4,6),
                  labels = c("Mexican American", "Other Hispanic", 
                             "Non-Hispanic White", "Non-Hispanic Black", "Other")),
    race_ME = ifelse(race == "Mexican American", 1, 0),
    race_OH = ifelse(race == "Other Hispanic", 1, 0),
    race_NHB = ifelse(race == "Non-Hispanic Black", 1, 0),
    race_Other = ifelse(race == "Other", 1, 0),
    sex_male = ifelse(sex == "Male", 1, 0)
  )

# Remove any remaining rows with missing values
df_clean <- df %>% drop_na()

# Winsorize triglycerides at 99th percentile to reduce influence of extreme outliers
upper_99 <- quantile(df_clean$LBXTR, 0.99)
df_clean <- df_clean %>%
  mutate(LBXTR = ifelse(LBXTR > upper_99, upper_99, LBXTR))

# Apply natural log transformation to address right skew
df_clean <- df_clean %>%
  mutate(LBXTR_log = log(LBXTR))

# Check multicollinearity using Variance Inflation Factor
model_check <- lm(LBXTR_log ~ BMXBMI + BMXWAIST + LBDHDD + LBXTC + 
                    RIDAGEYR + sex + race, data = df_clean)
vif_values <- vif(model_check)
print(vif_values)

# Select final variables for modeling (raw numeric, no standardization)
# Ridge/Lasso teammate should standardize numeric predictors before modeling
df_clean <- df_clean %>%
  select(LBXTR_log, BMXBMI, BMXWAIST, LBDHDD, LBXTC, RIDAGEYR, 
         sex_male, race_ME, race_OH, race_NHB, race_Other)

# Print final dataset summary
cat("Final sample size:", nrow(df_clean), "\n")
cat("Variables:", paste(names(df_clean), collapse=", "), "\n")
summary(df_clean)

# Export cleaned dataset
write.csv(df_clean, "df_clean.csv", row.names = FALSE)