###############################################################################
# PHOSPHORUS ANALYSIS SCRIPT - Final Version
# 
###############################################################################

# Clear workspace and load libraries
rm(list = ls())
suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(car)          # For Anova()
  library(emmeans)      # For marginal means
  library(broom)        # For tidy output
})

# Set working directory (adjust path as needed)
# setwd("~/R_MRes/")

cat("=== PHOSPHORUS ANALYSIS - RELIABLE VERSION ===\n")

# STEP 1: Load and prepare data -----------------------------------------------
cat("Loading data...\n")
raw <- read_excel("data/XRF_data.xlsx") %>%
  rename(
    Pathogen  = Macrophomina,
    Treatment = AMF,
    P_ppm     = `P   (ppm)`
  ) %>%
  mutate(Timepoint = trimws(Timepoint))

# Filter and create factors
wanted <- c("Before Pathogen", "1 week after", "2 week after")
xf <- raw %>%
  filter(Timepoint %in% wanted) %>%
  mutate(
    Treatment = factor(Treatment, levels = c("No AMF", "AM_1", "AM_2"),
                       labels = c("No AMF", "AM community I", "AM community II")),
    Pathogen  = factor(Pathogen, levels = c("Absent", "Present")),
    Timepoint = factor(Timepoint, levels = wanted)
  )

cat("Data loaded successfully. N =", nrow(xf), "observations\n")
cat("Phosphorus range:", round(range(xf$P_ppm, na.rm=TRUE), 1), "ppm\n\n")

# STEP 2: Check experimental design structure ----------------------------------
cat("=== EXPERIMENTAL DESIGN CHECK ===\n")
design_summary <- xf %>%
  count(Timepoint, Pathogen, Treatment) %>%
  arrange(Timepoint, Pathogen, Treatment)
print(design_summary)
cat("\n")

# STEP 3: Before Pathogen Analysis (One-way ANOVA) ----------------------------
cat("=== BEFORE PATHOGEN ANALYSIS ===\n")
before_data <- filter(xf, Timepoint == "Before Pathogen")

# Check assumptions for before pathogen
mod_before <- lm(P_ppm ~ Treatment, data = before_data)
shapiro_before <- shapiro.test(residuals(mod_before))
levene_before <- leveneTest(P_ppm ~ Treatment, data = before_data)

cat("ASSUMPTIONS (Before Pathogen):\n")
cat("Shapiro-Wilk p =", format(shapiro_before$p.value, scientific = TRUE), "\n")
cat("Levene's Test p =", format(levene_before$`Pr(>F)`[1], scientific = TRUE), "\n")

if(shapiro_before$p.value >= 0.05) {
  cat("✓ Normality assumption met\n")
} else {
  cat("⚠ Mild normality violation (acceptable for balanced design)\n")
}

if(levene_before$`Pr(>F)`[1] >= 0.05) {
  cat("✓ Homogeneity assumption met\n")
} else {
  cat("⚠ Homogeneity violated\n")
}

# Run ANOVA for before pathogen
anova_before <- Anova(mod_before, type = "III")
cat("\nANOVA Results - Before Pathogen:\n")
print(anova_before)

# Post-hoc comparisons
if(anova_before$`Pr(>F)`[2] < 0.05) {
  cat("\nPost-hoc comparisons (Tukey HSD):\n")
  emm_before <- emmeans(mod_before, ~ Treatment)
  print(pairs(emm_before, adjust = "tukey"))
}

# STEP 4: Post-inoculation Analysis (Three-way ANOVA) -------------------------
cat("\n=== POST-INOCULATION ANALYSIS ===\n")
post_data <- filter(xf, Timepoint != "Before Pathogen")

# Check assumptions for post-inoculation
mod_post_check <- lm(P_ppm ~ Treatment * Pathogen * Timepoint, data = post_data)
shapiro_post <- shapiro.test(residuals(mod_post_check))
levene_post <- leveneTest(P_ppm ~ Treatment * Pathogen * Timepoint, data = post_data)

cat("ASSUMPTIONS (Post-inoculation):\n")
cat("Shapiro-Wilk p =", format(shapiro_post$p.value, scientific = TRUE), "\n")
cat("Levene's Test p =", format(levene_post$`Pr(>F)`[1], scientific = TRUE), "\n")

# Test log transformation (to confirm raw data is better)
post_data_test <- post_data %>% mutate(log_P_ppm = log1p(P_ppm))
mod_log_check <- lm(log_P_ppm ~ Treatment * Pathogen * Timepoint, data = post_data_test)
shapiro_log <- shapiro.test(residuals(mod_log_check))

cat("Log transformation test - Shapiro p =", format(shapiro_log$p.value, scientific = TRUE), "\n")

if(shapiro_post$p.value > shapiro_log$p.value) {
  cat("✓ RAW DATA is better (log transformation worsens normality)\n")
  use_transform <- FALSE
} else {
  cat("→ Log transformation improves normality\n")
  use_transform <- TRUE
}

# Set appropriate contrasts for Type III ANOVA
options(contrasts = c("contr.sum", "contr.poly"))

# Run the appropriate model
if(use_transform) {
  post_data <- post_data %>% mutate(log_P_ppm = log1p(P_ppm))
  mod_post <- lm(log_P_ppm ~ Treatment * Pathogen * Timepoint, data = post_data)
  cat("\nUsing LOG-TRANSFORMED data for analysis\n")
} else {
  mod_post <- lm(P_ppm ~ Treatment * Pathogen * Timepoint, data = post_data)
  cat("\nUsing RAW data for analysis\n")
}

# ANOVA table
anova_post <- Anova(mod_post, type = "III")
cat("\nANOVA Results - Post-inoculation:\n")
print(anova_post)

# STEP 5: Extract key results for thesis table --------------------------------
cat("\n=== RESULTS FOR THESIS TABLE ===\n")

# Extract specific effects for table
extract_effect <- function(anova_result, effect_name) {
  idx <- which(rownames(anova_result) == effect_name)
  if(length(idx) > 0) {
    f_val <- round(anova_result$`F value`[idx], 2)
    p_val <- anova_result$`Pr(>F)`[idx]
    return(c(F = f_val, P = p_val))
  } else {
    return(c(F = NA, P = NA))
  }
}

effects_to_extract <- c("Treatment", "Pathogen", "Timepoint", 
                        "Treatment:Pathogen", "Treatment:Timepoint", 
                        "Pathogen:Timepoint", "Treatment:Pathogen:Timepoint")

results_table <- data.frame(
  Effect = effects_to_extract,
  F_value = sapply(effects_to_extract, function(x) extract_effect(anova_post, x)[1]),
  P_value = sapply(effects_to_extract, function(x) extract_effect(anova_post, x)[2])
) %>%
  mutate(
    P_formatted = ifelse(P_value < 0.001, 
                         format(P_value, scientific = TRUE), 
                         format(round(P_value, 6), scientific = FALSE)),
    Significance = case_when(
      P_value < 0.001 ~ "***",
      P_value < 0.01 ~ "**", 
      P_value < 0.05 ~ "*",
      TRUE ~ ""
    )
  )

cat("PHOSPHORUS RESULTS FOR THESIS TABLE:\n")
print(results_table)

# STEP 6: Summary statistics for interpretation -------------------------------
cat("\n=== SUMMARY STATISTICS ===\n")

# Before pathogen means
before_means <- before_data %>%
  group_by(Treatment) %>%
  summarise(
    n = n(),
    mean = round(mean(P_ppm, na.rm = TRUE), 1),
    se = round(sd(P_ppm, na.rm = TRUE) / sqrt(n()), 1),
    .groups = "drop"
  ) %>%
  mutate(mean_se = paste0(mean, " ± ", se))

cat("Before Pathogen Means (ppm):\n")
print(before_means)

# Post-inoculation means by timepoint and treatment
post_means <- post_data %>%
  group_by(Timepoint, Treatment, Pathogen) %>%
  summarise(
    n = n(),
    mean = round(mean(P_ppm, na.rm = TRUE), 1),
    se = round(sd(P_ppm, na.rm = TRUE) / sqrt(n()), 1),
    .groups = "drop"
  ) %>%
  mutate(mean_se = paste0(mean, " ± ", se))

cat("\nPost-inoculation Means (ppm):\n")
print(post_means)

# STEP 7: Save results --------------------------------------------------------
cat("\n=== SAVING RESULTS ===\n")

# Save ANOVA table
write.csv(results_table, "phosphorus_anova_results.csv", row.names = FALSE)

# Save summary statistics
write.csv(before_means, "phosphorus_before_means.csv", row.names = FALSE)
write.csv(post_means, "phosphorus_post_means.csv", row.names = FALSE)

cat("Results saved to CSV files\n")
cat("Analysis completed successfully!\n")

# Final summary message
cat("\n", paste(rep("=", 60), collapse=""), "\n")
cat("FINAL SUMMARY:\n")
cat("1. Data transformation:", ifelse(use_transform, "LOG-TRANSFORMED", "RAW DATA"), "\n")
cat("2. Before pathogen AMF effect: F =", round(anova_before$`F value`[2], 2), 
    ", P =", format(anova_before$`Pr(>F)`[2], scientific = TRUE), "\n")
cat("3. Post-inoculation AMF effect: F =", results_table$F_value[1], 
    ", P =", results_table$P_formatted[1], "\n")
cat("4. Pathogen main effect: F =", results_table$F_value[2], 
    ", P =", results_table$P_formatted[2], "\n")
cat("5. AMF × Pathogen interaction: F =", results_table$F_value[4], 
    ", P =", results_table$P_formatted[4], "\n")
cat("Use these values for your thesis table!\n")
