###############################################################################
# COMPLETE GC-MS HORMONE ANALYSIS - SA & ABA with Missing Data Handling
# Final Version for MRes Thesis
###############################################################################

# Clear workspace and load libraries
suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggtext)       # element_markdown()
  library(ggpubr)       # theme_pubr()
  library(car)          # Anova()
  library(emmeans)      # emmeans(), cld()
  library(multcomp)     # cld()
  library(broom)        # tidy()
  library(rstatix)      # identify_outliers, shapiro_test, levene_test
  library(scales)       # formatting
})

options(contrasts = c("contr.sum", "contr.poly"))

cat("=== COMPLETE GC-MS HORMONE ANALYSIS ===\n")
cat("Analyzing SA and ABA concentrations with proper missing data handling\n\n")

# 1) Data Loading with Correct Network Path -----------------------------------
cat("=== DATA LOADING & PREPROCESSING ===\n")

# Use your network path (adjust if needed)
file_path <- "\\\\ad.uws.edu.au\\dfshare\\HomesBLK$\\90962809\\My Documents\\R_MRes\\data\\GCMS data.xlsx"

# Alternative: Set working directory first
# setwd("\\\\ad.uws.edu.au\\dfshare\\HomesBLK$\\90962809\\My Documents\\R_MRes")
# file_path <- "data/GCMS data.xlsx"

# Load and check column names
raw_gcms <- read_excel(file_path)
cat("Actual column names in your file:\n")
print(colnames(raw_gcms))

# ROBUST SOLUTION: Clean column names first, then rename
gcms_clean <- raw_gcms %>%
  # Remove trailing spaces from all column names
  rename_with(~trimws(.x)) %>%
  # Now rename with clean column names
  rename(
    Plant_ID = Plant_ID,           # Keep existing Plant_ID
    Pathogen = Macrophomina,       # Now without trailing space
    Treatment = AMF,
    SA_Conc = `SA Final Conc.`,
    ABA_Conc = `ABA Final Conc.`,
    JA_Conc = `JA Final Conc.`
  ) %>%
  # Remove Name column if it exists to avoid confusion
  select(-any_of("Name")) %>%
  mutate(
    # Clean up timepoint names
    Timepoint = case_when(
      Timepoint == "Before Pathogen" ~ "Before Pathogen",
      Timepoint == "1 week after" ~ "1 week after",
      Timepoint == "2 week after" ~ "2 week after",
      TRUE ~ as.character(Timepoint)
    ),
    # Factor levels
    Timepoint = factor(Timepoint, levels = c("Before Pathogen", "1 week after", "2 week after")),
    Pathogen = factor(Pathogen, levels = c("Absent", "Present")),
    Treatment = factor(Treatment,
                       levels = c("No AMF", "AM_1", "AM_2"),
                       labels = c("No AM Fungi", "AM community I", "AM community II")),
    # Convert concentrations to numeric
    SA  = as.numeric(SA_Conc),
    ABA = as.numeric(ABA_Conc),
    JA  = as.numeric(JA_Conc)
  ) %>%
  # Remove rows with no treatment information
  filter(!is.na(Treatment), !is.na(Timepoint)) %>%
  select(Plant_ID, Treatment, Timepoint, Pathogen, SA, ABA, JA)

cat("✓ Data processed successfully!\n")
cat("Total plants in dataset:", nrow(gcms_clean), "\n")

# 2) Missing Data Assessment ---------------------------------------------------
cat("\n=== MISSING DATA ASSESSMENT ===\n")

# Overall missing data summary
missing_summary <- gcms_clean %>%
  summarise(
    Total_Plants   = n(),
    SA_Available   = sum(!is.na(SA)),
    SA_Missing     = sum(is.na(SA)),
    SA_Missing_Pct = round(sum(is.na(SA))/n()*100, 1),
    ABA_Available  = sum(!is.na(ABA)),
    ABA_Missing    = sum(is.na(ABA)),
    ABA_Missing_Pct= round(sum(is.na(ABA))/n()*100, 1),
    JA_Available   = sum(!is.na(JA)),
    JA_Missing     = sum(is.na(JA)),
    JA_Missing_Pct = round(sum(is.na(JA))/n()*100, 1)
  )

print(missing_summary)

# JA Assessment
jA_status <- ifelse(all(is.na(gcms_clean$JA)),
                    "JA data completely missing - technical issues reported",
                    paste0("JA data partially available: ", sum(!is.na(gcms_clean$JA)), " samples"))
cat("\nJA Status:", jA_status, "\n")

# Missing data by treatment group
missing_by_group <- gcms_clean %>%
  group_by(Timepoint, Treatment, Pathogen) %>%
  summarise(
    Expected_n   = n(),
    SA_available = sum(!is.na(SA)),
    SA_missing   = sum(is.na(SA)),
    ABA_available= sum(!is.na(ABA)),
    ABA_missing  = sum(is.na(ABA)),
    .groups = "drop"
  ) %>%
  arrange(Timepoint, Treatment, Pathogen)

cat("\nMissing data by treatment group:\n")
print(missing_by_group)

# 3) Create analysis dataset (SA and ABA only) --------------------------------
cat("\n=== CREATING ANALYSIS DATASET ===\n")

# Pivot to long format for analysis (SA and ABA only)
hormone_data <- gcms_clean %>%
  select(-JA) %>%  # Remove JA due to complete/major missing data
  pivot_longer(cols = c(SA, ABA),
               names_to = "Hormone",
               values_to = "Concentration") %>%
  filter(!is.na(Concentration)) %>%
  mutate(
    Hormone = factor(Hormone, levels = c("SA", "ABA"),
                     labels = c("Salicylic Acid", "Abscisic Acid"))
  )

# Sample sizes after removing missing data
sample_sizes <- hormone_data %>%
  group_by(Hormone, Timepoint, Treatment, Pathogen) %>%
  summarise(n = n(), .groups = "drop") %>%
  arrange(Hormone, Timepoint, Treatment, Pathogen)

cat("Sample sizes after removing missing data:\n")
print(sample_sizes)

# Check for groups with very small sample sizes
small_groups <- sample_sizes %>% filter(n < 3)
if (nrow(small_groups) > 0) {
  cat("\nWARNING: Groups with n < 3 (may affect statistical power):\n")
  print(small_groups)
}

# 4) Statistical Analysis Function --------------------------------------------
run_hormone_analysis <- function(hormone_name, timepoint_name) {
  
  cat("\n--- Analyzing", hormone_name, "at", timepoint_name, "---\n")
  
  # Filter data
  subset_data <- hormone_data %>%
    filter(Hormone == hormone_name, Timepoint == timepoint_name)
  
  if (nrow(subset_data) < 5) {
    cat("Insufficient data for analysis (n =", nrow(subset_data), ")\n")
    return(NULL)
  }
  
  # Check if we have both treatment and pathogen variation
  if (n_distinct(subset_data$Treatment) < 2 || n_distinct(subset_data$Pathogen) < 2) {
    cat("Insufficient factor variation for full factorial analysis\n")
    
    # Run simpler analysis
    if (n_distinct(subset_data$Treatment) > 1) {
      model_check  <- lm(Concentration ~ Treatment, data = subset_data)
      anova_result <- Anova(model_check, type = "III")
      cat("One-way ANOVA (Treatment effect):\n")
      print(anova_result)
      return(list(data = subset_data, model = model_check, anova = anova_result))
    }
    return(NULL)
  }
  
  # Full factorial analysis
  cat("Assumption checks:\n")
  
  # Check for outliers
  tryCatch({
    outliers <- subset_data %>%
      group_by(Treatment, Pathogen) %>%
      identify_outliers(Concentration)
    
    if (any(outliers$is.extreme.outlier, na.rm = TRUE)) {
      cat("  EXTREME OUTLIERS detected:\n")
      print(outliers %>% filter(is.extreme.outlier))
    } else if (any(outliers$is.outlier, na.rm = TRUE)) {
      cat("  Mild outliers detected (", sum(outliers$is.outlier, na.rm = TRUE), ")\n")
    } else {
      cat("  No outliers detected\n")
    }
  }, error = function(e) {
    cat("  Could not check for outliers\n")
  })
  
  # Normality and homogeneity
  model_check    <- lm(Concentration ~ Treatment * Pathogen, data = subset_data)
  shapiro_result <- shapiro.test(residuals(model_check))
  levene_result  <- leveneTest(Concentration ~ Treatment * Pathogen, data = subset_data)
  
  cat("  Shapiro-Wilk p =", format(shapiro_result$p.value, scientific = TRUE))
  if (shapiro_result$p.value < 0.05) cat(" (Normality violated)")
  cat("\n")
  
  cat("  Levene's Test p =", format(levene_result$`Pr(>F)`[1], scientific = TRUE))
  if (levene_result$`Pr(>F)`[1] < 0.05) cat(" (Homogeneity violated)")
  cat("\n")
  
  # ANOVA
  anova_result <- Anova(model_check, type = "III")
  cat("\nANOVA Results:\n")
  print(anova_result)
  
  # Post-hoc comparisons if significant effects
  significant_effects <- rownames(anova_result)[anova_result$`Pr(>F)` < 0.05 &
                                                  !is.na(anova_result$`Pr(>F)`)]
  
  if (length(significant_effects) > 0) {
    cat("\nSignificant effects found. Post-hoc comparisons (Tukey HSD):\n")
    
    # Main effects
    if ("Treatment" %in% significant_effects) {
      tryCatch({
        emm_treat <- emmeans(model_check, ~ Treatment)
        cat("\nTreatment comparisons:\n")
        print(pairs(emm_treat, adjust = "tukey"))
      }, error = function(e) cat("Could not perform Treatment comparisons\n"))
    }
    
    if ("Pathogen" %in% significant_effects) {
      tryCatch({
        emm_path <- emmeans(model_check, ~ Pathogen)
        cat("\nPathogen comparisons:\n")
        print(pairs(emm_path, adjust = "tukey"))
      }, error = function(e) cat("Could not perform Pathogen comparisons\n"))
    }
    
    # Interaction
    if ("Treatment:Pathogen" %in% significant_effects) {
      tryCatch({
        emm_int <- emmeans(model_check, ~ Treatment * Pathogen)
        cat("\nTreatment × Pathogen interaction:\n")
        print(pairs(emm_int, adjust = "tukey"))
      }, error = function(e) cat("Could not perform Interaction comparisons\n"))
    }
  } else {
    cat("\nNo significant effects detected\n")
  }
  
  return(list(
    data        = subset_data,
    model       = model_check,
    anova       = anova_result,
    assumptions = list(shapiro = shapiro_result, levene = levene_result),
    sample_size = nrow(subset_data)
  ))
}

# 5) Run Analysis for All Hormone-Timepoint Combinations ----------------------
cat("\n=== RUNNING COMPLETE STATISTICAL ANALYSIS ===\n")

hormones  <- c("Salicylic Acid", "Abscisic Acid")
timepoints <- c("Before Pathogen", "1 week after", "2 week after")

analysis_results <- list()
for (hormone in hormones) {
  for (timepoint in timepoints) {
    key <- paste(hormone, timepoint, sep = "_")
    analysis_results[[key]] <- run_hormone_analysis(hormone, timepoint)
  }
}

# 6) Summary Statistics for Thesis --------------------------------------------
cat("\n=== CREATING THESIS-READY SUMMARIES ===\n")

summary_stats <- hormone_data %>%
  group_by(Hormone, Timepoint, Treatment, Pathogen) %>%
  summarise(
    n    = n(),
    mean = mean(Concentration, na.rm = TRUE),
    sd   = sd(Concentration, na.rm = TRUE),
    se   = sd(Concentration, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  ) %>%
  mutate(mean_se = paste0(round(mean, 2), " ± ", round(se, 2)))

cat("Summary statistics by group:\n")
print(summary_stats)

# 7) Export Results for Thesis -------------------------------------------------
write.csv(summary_stats, "GCMS_Summary_Statistics_Complete.csv", row.names = FALSE)

# Create ANOVA results summary table
anova_summary <- data.frame()
for (name in names(analysis_results)) {
  if (!is.null(analysis_results[[name]]) && !is.null(analysis_results[[name]]$anova)) {
    
    parts     <- strsplit(name, "_")[[1]]
    hormone   <- paste(parts[1], parts[2])  # "Salicylic Acid" or "Abscisic Acid"
    timepoint <- paste(parts[-c(1,2)], collapse = " ")
    anova_res <- analysis_results[[name]]$anova
    
    for (i in 1:nrow(anova_res)) {
      effect <- rownames(anova_res)[i]
      if (effect != "Residuals") {
        anova_summary <- rbind(anova_summary, data.frame(
          Hormone      = hormone,
          Timepoint    = timepoint,
          Effect       = effect,
          F_value      = round(anova_res$`F value`[i], 2),
          P_value      = anova_res$`Pr(>F)`[i],
          Significance = ifelse(anova_res$`Pr(>F)`[i] < 0.001, "***",
                                ifelse(anova_res$`Pr(>F)`[i] < 0.01, "**",
                                       ifelse(anova_res$`Pr(>F)`[i] < 0.05, "*", "ns")))
        ))
      }
    }
  }
}

if (nrow(anova_summary) > 0) {
  write.csv(anova_summary, "GCMS_ANOVA_Results_Complete.csv", row.names = FALSE)
  cat("ANOVA summary table created with", nrow(anova_summary), "effects\n")
  
  cat("\nANOVA Results Summary:\n")
  print(anova_summary)
}

# 8) PLOTS — Biomass-style aesthetics (STATS UNCHANGED) -----------------------
cat("\n=== CREATING BIOMASS-STYLE PLOTS ===\n")

# Map your long data to plotting-friendly columns (fixes recode masking issue)
gcms_pub <- hormone_data %>%
  transmute(
    Analyte = dplyr::recode(
      as.character(Hormone),        # avoid factor-level masking
      "Abscisic Acid"  = "ABA",
      "Salicylic Acid" = "SA"
    ),
    Timepoint,
    Treatment,
    Pathogen,
    Conc = Concentration
  ) %>%
  mutate(Analyte = factor(Analyte, levels = c("ABA", "SA")))

# Palette, shapes, and text sizes to MATCH BIOMASS ----------------------------
pal_colon  <- c("Absent" = "#2C3E50", "Present" = "#E74C3C")   # same as biomass
shape_vals <- c("Absent" = 21, "Present" = 22)                 # same as biomass

# Biomass-style text scaling (Times * 1.61)
BASE      <- 15 * 1.61
AXIS_TEXT <- 13.5 * 1.61
AXIS_TIT  <- 15 * 1.61
STRIP_TXT <- 15 * 1.61
TITLE_SZ  <- 20 * 1.61
LEG_TIT   <- 13 * 1.61
LEG_TXT   <- 12.5 * 1.61

timepoint_labels <- c(
  "Before Pathogen" = "Before pathogen inoculation",
  "1 week after"    = "1 week post-inoculation",
  "2 week after"    = "2 weeks post-inoculation"
)

# Plot function (includes Tukey letters for ALL timepoints) -------------------
plot_gcms <- function(dat, analyte, title_main, ylab, include_cld = TRUE) {
  d <- dplyr::filter(dat, Analyte == analyte)
  
  if (include_cld) {
    cld_all <- d %>%
      group_by(Timepoint) %>%
      do({
        subdat <- .
        # If both factors have >1 level, run proper Tukey; else assign "a"
        if (dplyr::n_distinct(subdat$Treatment) > 1 && dplyr::n_distinct(subdat$Pathogen) > 1) {
          mod <- lm(Conc ~ Treatment * Pathogen, data = subdat)
          em  <- emmeans(mod, ~ Treatment * Pathogen)
          out <- as_tibble(cld(em, adjust = "tukey", Letters = letters, type = "response"))
          out$Timepoint <- unique(subdat$Timepoint)
          out
        } else {
          expand.grid(Treatment = unique(subdat$Treatment),
                      Pathogen  = unique(subdat$Pathogen)) %>%
            mutate(.group = "a",
                   Timepoint = unique(subdat$Timepoint))
        }
      }) %>%
      ungroup() %>%
      rename(Signif = .group) %>%
      left_join(
        d %>% group_by(Timepoint, Treatment, Pathogen) %>%
          summarise(y_pos = max(Conc, na.rm = TRUE) * 1.13, .groups = "drop"),
        by = c("Timepoint", "Treatment", "Pathogen")
      )
  }
  
  p <- ggplot(d, aes(x = Treatment, y = Conc, fill = Pathogen)) +
    geom_boxplot(
      width = 0.42,
      position = position_dodge(0.8),
      colour = "black",
      linewidth = 0.65,
      alpha  = 0.78,
      outlier.shape = NA
    ) +
    geom_jitter(
      aes(shape = Pathogen),
      position = position_jitterdodge(jitter.width = 0.13, dodge.width = 0.8),
      size = 1.2 * 1.61, alpha = 0.5, stroke = 0.2, colour = "black"
    ) +
    { if (include_cld) geom_text(
      data = cld_all,
      aes(label = Signif, y = y_pos, group = Pathogen),
      position = position_dodge(0.8), vjust = -0.2,
      family = "Times", fontface = "bold", size = 5.3 * 1.61
    )
    } +
    facet_wrap(~Timepoint, nrow = 1, labeller = labeller(Timepoint = timepoint_labels)) +
    scale_x_discrete(labels = c(
      "No AM Fungi"   = "No AM Fungi",
      "AM community I"  = "AM community I",
      "AM community II" = "AM community II"
    )) +
    scale_fill_manual(values = pal_colon, name = "Pathogen",
                      guide = guide_legend(override.aes = list(alpha = 1, size = 2.5 * 1.61))) +
    scale_shape_manual(values = shape_vals, name = "Pathogen") +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.20))) +  # headroom for CLD
    labs(
      title = title_main,
      x = "",
      y = ylab,
      fill = "Pathogen"
    ) +
    # Biomass-style theme: Times, scaled text, border, dotted horizontal grid
    theme_pubr(base_size = BASE, base_family = "Times", border = TRUE) +
    theme(
      plot.title         = ggtext::element_markdown(size = TITLE_SZ, face = "bold", family = "Times"),
      axis.text.x        = element_text(angle = 20, hjust = 1, size = AXIS_TEXT, family = "Times"),
      axis.text.y        = element_text(size = AXIS_TEXT, family = "Times"),
      axis.title         = element_text(size = AXIS_TIT,  family = "Times", margin = margin(r = 10)),
      strip.text         = element_text(face = "bold", size = STRIP_TXT, family = "Times"),
      legend.position    = "bottom",
      legend.title       = element_text(face = "bold", family = "Times", size = LEG_TIT),
      legend.text        = element_text(size = LEG_TXT, family = "Times"),
      panel.grid.major.y = element_line(colour = "#EEEEEE", linetype = "dotted"),
      panel.grid.major.x = element_blank(),
      plot.margin        = margin(t = 8, r = 12, b = 8, l = 8)
    ) +
    coord_cartesian(clip = "off")
  
  print(p)
  return(p)
}

# 9) Generate & save plots -----------------------------------------------------
p_ABA <- plot_gcms(
  gcms_pub,
  "ABA",
  title_main = "**Abscisic acid (ABA)**",
  ylab = "Abscisic acid (mg/L)",
  include_cld = TRUE
)
ggsave("GCMS_Abscisic_Acid_Plot.png", plot = p_ABA, width = 12, height = 6, dpi = 300)
cat("Plot saved: GCMS_Abscisic_Acid_Plot.png\n")

p_SA <- plot_gcms(
  gcms_pub,
  "SA",
  title_main = "**Salicylic acid (SA)**",
  ylab = "Salicylic acid (mg/L)",
  include_cld = TRUE
)
ggsave("GCMS_Salicylic_Acid_Plot.png", plot = p_SA, width = 12, height = 6, dpi = 300)
cat("Plot saved: GCMS_Salicylic_Acid_Plot.png\n")

# 10) Final Results Summary ----------------------------------------------------
cat("\n=== ANALYSIS COMPLETED SUCCESSFULLY ===\n")
cat("Files generated:\n")
cat("- GCMS_Summary_Statistics_Complete.csv\n")
if (exists("anova_summary") && nrow(anova_summary) > 0) {
  cat("- GCMS_ANOVA_Results_Complete.csv\n")
}
cat("- GCMS_*_Plot.png (hormone plots)\n")

cat("\nMissing Data Summary:\n")
cat("- Total samples in dataset:", nrow(gcms_clean), "\n")
cat("- SA samples available:", sum(!is.na(gcms_clean$SA)), "/", nrow(gcms_clean), "\n")
cat("- ABA samples available:", sum(!is.na(gcms_clean$ABA)), "/", nrow(gcms_clean), "\n")
cat("- JA samples: Completely missing due to technical issues\n")

# Save analysis results for future reference
save(analysis_results, hormone_data, missing_summary, gcms_clean,
     file = "GCMS_Complete_Analysis_Results.RData")

cat("\nKey Findings:\n")
if (exists("anova_summary") && nrow(anova_summary) > 0) {
  significant_effects <- anova_summary %>% filter(Significance != "ns")
  if (nrow(significant_effects) > 0) {
    cat("Significant effects found:\n")
    print(significant_effects %>% select(Hormone, Timepoint, Effect, F_value, P_value, Significance))
  } else {
    cat("No significant effects detected in hormone concentrations\n")
  }
}

cat("\nScript completed successfully! ✓\n")
cat("Ready for thesis results section writing.\n")
