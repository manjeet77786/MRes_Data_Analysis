###############################################################################
# Foliar C, N & C:N Ratio —  analysis & plots
###############################################################################

## 0) Libraries ---------------------------------------------------------------
suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggtext)
  library(car)
  library(multcomp)
  library(scales)
  library(broom)
  library(effectsize)
  library(emmeans)
  library(rstatix)
  library(ggpubr)   # theme_pubr()
})

options(contrasts = c("contr.sum", "contr.poly"))
set.seed(123)  # for reproducible jitter points

## Biomass-style palette, shapes, and sizing ----------------------------------
fill_pal   <- c(Absent = "#2C3E50", Present = "#E74C3C")
shape_vals <- c(Absent = 21,        Present = 22)

BASE      <- 15 * 1.61
AXIS_TEXT <- 13.5 * 1.61
AXIS_TIT  <- 15 * 1.61
STRIP_TXT <- 15 * 1.61
TITLE_SZ  <- 20 * 1.61
LEG_TIT   <- 13 * 1.61
LEG_TXT   <- 12.5 * 1.61

# Headroom controls (cap = y_max * CAP; letters at CAP * LABEL)
CAP_DEF    <- 1.10      # default (C:N)
LABEL_DEF  <- 0.93
CAP_CARB   <- 1.04      # tighter for Carbon
LABEL_CARB <- 0.990
CAP_N      <- 1.36      # extra headroom for Nitrogen
LABEL_N    <- 0.85

## 1) Data import & tidy ------------------------------------------------------
# Choose ONE of the following data_dir lines
data_dir <- "//ad.uws.edu.au/dfshare/HomesBLK$/90962809/My Documents/R_MRes/data"
# data_dir <- "\\\\ad.uws.edu.au\\dfshare\\HomesBLK$\\90962809\\My Documents\\R_MRes\\data"

stopifnot(file.exists(file.path(data_dir, "CN analysis.xlsx")))

cn <- read_excel(file.path(data_dir, "CN analysis.xlsx")) %>%
  rename(
    Treatment = AMF,
    Pathogen  = Macrophomina,
    N_pct     = `N%`,
    C_pct     = `C%`
  ) %>%
  mutate(
    Treatment = factor(Treatment,
                       levels = c("No AMF", "AM_1", "AM_2"),
                       labels = c("No AM Fungi",
                                  "AM fungal community I",
                                  "AM fungal community II")),
    Pathogen  = factor(Pathogen, levels = c("Absent", "Present")),
    Timepoint = factor(Timepoint,
                       levels = c("Before Pathogen", "1 week after", "2 week after"),
                       labels = c("Before pathogen inoculation",
                                  "1 week post-inoculation",
                                  "2 weeks post-inoculation")),
    CN_ratio  = C_pct / N_pct
  )

## 2) Summary stats table -----------------------------------------------------
summary_cn <- cn %>%
  group_by(Timepoint, Treatment, Pathogen) %>%
  summarise(
    across(c(N_pct, C_pct, CN_ratio),
           list(mean = mean, se = ~sd(.x) / sqrt(n())),
           .names = "{.col}_{.fn}"),
    .groups = "drop"
  )
print(summary_cn)
# Optional save:
# write.csv(summary_cn, "CN_summary_stats.csv", row.names = FALSE)

## 3) Assumption checks -------------------------------------------------------
vars <- c("N_pct", "C_pct", "CN_ratio")

# 3a) Outliers (per cell)
outliers <- bind_rows(lapply(vars, function(v) {
  cn %>%
    group_by(Timepoint, Treatment, Pathogen) %>%
    identify_outliers(.data[[v]])
}))
print(outliers)

# 3b) Homogeneity & normality (Levene, Shapiro of model residuals)
to_transform <- character()
for (v in vars) {
  f <- as.formula(paste(v, "~ Treatment*Pathogen*Timepoint"))
  levp <- tryCatch(leveneTest(f, data = cn)$`Pr(>F)`[1], error = function(e) NA)
  swp  <- tryCatch(shapiro.test(residuals(aov(f, data = cn)))$p.value, error = function(e) NA)
  cat("\nVariable:", v, "| Levene P:", levp, "| Shapiro P:", swp, "\n")
  if (!is.na(levp) && !is.na(swp) && (levp < 0.05 || swp < 0.05)) to_transform <- c(to_transform, v)
}
cat("Variables to log1p-transform:", ifelse(length(to_transform)==0, "none", paste(to_transform, collapse=", ")), "\n")
for (v in to_transform) cn[[paste0("log1p_", v)]] <- log1p(cn[[v]])

## 4) Robust ANOVAs (no aliasing) --------------------------------------------
safe_tidy <- function(expr, what = "ANOVA") {
  out <- try(expr, silent = TRUE)
  if (inherits(out, "try-error")) {
    tibble(Variable = NA_character_, Block = what, Effect = "—", F = NA_real_, P = NA_character_)
  } else out
}

# 4a) Global 3-way Type-III ANOVA on post-inoc only (exclude baseline label)
post_dat <- cn %>% filter(Timepoint != "Before pathogen inoculation")

anova_results <- bind_rows(lapply(vars, function(var){
  var_used <- if (var %in% to_transform) paste0("log1p_", var) else var
  if (!any(!is.na(post_dat[[var_used]]))) {
    return(tibble(Variable = var, Block = "Global(POST)", Effect="(no data)", F=NA_real_, P=NA_character_))
  }
  mod <- aov(as.formula(paste(var_used, "~ Treatment*Pathogen*Timepoint")), data = post_dat)
  safe_tidy(
    broom::tidy(car::Anova(mod, type = "III")) %>%
      filter(term != "Residuals") %>%
      transmute(
        Variable = var, Block = "Global(POST)",
        Effect = dplyr::recode(
          term,
          "Treatment" = "AMF",
          "Pathogen"  = "Pathogen",
          "Timepoint" = "Timepoint",
          "Treatment:Pathogen" = "AMF×Pathogen",
          "Treatment:Timepoint" = "AMF×Timepoint",
          "Pathogen:Timepoint" = "Pathogen×Timepoint",
          "Treatment:Pathogen:Timepoint" = "AMF×Pathogen×Timepoint"
        ),
        F = round(statistic, 2),
        P = format.pval(p.value, digits = 3)
      ),
    what = "ANOVA-Global"
  )
}))

# 4b) Per-timepoint 2-way ANOVAs (Treatment×Pathogen), incl. baseline
anova_by_tp <- bind_rows(lapply(vars, function(var){
  var_used <- if (var %in% to_transform) paste0("log1p_", var) else var
  bind_rows(lapply(levels(cn$Timepoint), function(tp){
    d <- cn %>% filter(Timepoint == tp)
    if (dplyr::n_distinct(d$Treatment) > 1 && dplyr::n_distinct(d$Pathogen) > 1) {
      mod <- aov(as.formula(paste(var_used, "~ Treatment*Pathogen")), data = d)
      broom::tidy(car::Anova(mod, type = "III")) %>%
        filter(term != "Residuals") %>%
        transmute(
          Variable = var, Block = paste0("ByTP: ", tp),
          Effect = dplyr::recode(
            term,
            "Treatment" = "AMF",
            "Pathogen"  = "Pathogen",
            "Treatment:Pathogen" = "AMF×Pathogen"
          ),
          F = round(statistic, 2),
          P = format.pval(p.value, digits = 3)
        )
    } else {
      tibble(Variable = var, Block = paste0("ByTP: ", tp),
             Effect = "(insufficient levels)", F = NA_real_, P = NA_character_)
    }
  }))
}))

anova_results <- bind_rows(anova_results, anova_by_tp)
cat("\n=== ANOVA Results ===\n")
print(anova_results, n = 200)
# Optional save:
# write.csv(anova_results, "CN_anova_results.csv", row.names = FALSE)

cat("\n=== Partial Eta Squared (post-inoc global models) ===\n")
for (var in vars) {
  var_used <- if (var %in% to_transform) paste0("log1p_", var) else var
  mod <- aov(as.formula(paste(var_used, "~ Treatment*Pathogen*Timepoint")), data = post_dat)
  print(eta_squared(mod))
}

## 5) Pairwise Tukey contrasts (per timepoint; safe) --------------------------
pairwise_cn <- bind_rows(lapply(vars, function(var){
  var_used <- if (var %in% to_transform) paste0("log1p_", var) else var
  bind_rows(lapply(levels(cn$Timepoint), function(tp){
    d <- cn %>% filter(Timepoint == tp)
    if (dplyr::n_distinct(d$Treatment) > 1 && dplyr::n_distinct(d$Pathogen) > 1) {
      mod <- aov(as.formula(paste(var_used, "~ Treatment*Pathogen")), data = d)
      emm <- emmeans(mod, ~ Treatment*Pathogen)
      contrast(emm, method = "pairwise", adjust = "tukey") %>%
        as_tibble() %>%
        transmute(Variable = var, Timepoint = tp,
                  contrast, estimate, SE, df, t_ratio = `t.ratio`, p_value = p.value)
    } else {
      tibble(Variable = var, Timepoint = tp,
             contrast = "(insufficient levels)", estimate = NA_real_, SE = NA_real_,
             df = NA_real_, t_ratio = NA_real_, p_value = NA_real_)
    }
  }))
}))
cat("\n=== Pairwise contrasts (per timepoint) ===\n")
print(pairwise_cn, n = 200)
# Optional save:
# write.csv(pairwise_cn, "CN_pairwise_contrasts.csv", row.names = FALSE)

## 6) Plotting with safe CLDs + variable-specific headroom --------------------
# CLDs computed on model scale; plots displayed in RAW units
make_cld <- function(df) {
  if (dplyr::n_distinct(df$Treatment) > 1 && dplyr::n_distinct(df$Pathogen) > 1) {
    df$G <- interaction(df$Treatment, df$Pathogen, sep = " × ")
    m  <- aov(Y ~ G, data = df)
    Ls <- tryCatch(
      multcomp::cld(multcomp::glht(m, linfct = multcomp::mcp(G = "Tukey")),
                    adjust = "tukey")$mcletters$Letters,
      error = function(e) setNames(rep("a", nlevels(df$G)), levels(df$G))
    )
    tibble(
      Treatment = sub(" ×.*", "", names(Ls)),
      Pathogen  = sub(".* × ", "", names(Ls)),
      Signif    = unname(Ls)
    )
  } else {
    m  <- aov(Y ~ Treatment, data = df)
    Ls <- tryCatch(
      multcomp::cld(multcomp::glht(m, linfct = multcomp::mcp(Treatment = "Tukey")),
                    adjust = "tukey")$mcletters$Letters,
      error = function(e) setNames(rep("a", nlevels(df$Treatment)), levels(df$Treatment))
    )
    expand.grid(Treatment = names(Ls),
                Pathogen  = levels(df$Pathogen)[levels(df$Pathogen) %in% unique(df$Pathogen)],
                KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE) %>%
      mutate(Signif = unname(Ls[Treatment]))
  }
}

var_labels <- list(
  N_pct    = list(title = "**Foliar Nitrogen (N %)**", y = "N (%)"),
  C_pct    = list(title = "**Foliar Carbon (C %)**",   y = "C (%)"),
  CN_ratio = list(title = "**Foliar C : N Ratio**",    y = "C : N")
)

for (var in vars) {
  lbl <- var_labels[[var]]
  
  # Build raw + model columns
  df <- cn %>%
    mutate(
      Y_model = if (var %in% to_transform) .data[[paste0("log1p_", var)]] else .data[[var]],
      Y_plot  = .data[[var]]
    )
  
  # Select per-variable headroom
  if (var == "C_pct") {
    CAP <- CAP_CARB; LABEL <- LABEL_CARB
  } else if (var == "N_pct") {
    CAP <- CAP_N;    LABEL <- LABEL_N
  } else {
    CAP <- CAP_DEF;  LABEL <- LABEL_DEF
  }
  
  # CLDs per timepoint on MODEL scale; y_pos computed in RAW units
  cld_df <- df %>%
    group_by(Timepoint) %>%
    group_modify(~ make_cld(.x %>% transmute(Treatment, Pathogen, Y = Y_model))) %>%
    ungroup() %>%
    left_join(
      df %>% group_by(Timepoint, Treatment, Pathogen) %>%
        summarise(y_pos = max(Y_plot, na.rm = TRUE) * CAP * LABEL, .groups = "drop"),
      by = c("Timepoint", "Treatment", "Pathogen")
    )
  
  # Bounds in RAW units
  min_global <- min(df$Y_plot, na.rm = TRUE)
  max_global <- max(df$Y_plot, na.rm = TRUE)
  rng        <- max_global - min_global
  lower      <- max(0, min_global - 0.15 * rng)
  upper_mult <- if (var == "N_pct") 1.08 else 1.02
  upper      <- max(cld_df$y_pos, na.rm = TRUE) * upper_mult
  
  p <- ggplot(df, aes(x = Treatment, y = Y_plot, fill = Pathogen)) +
    geom_boxplot(width = 0.42, position = position_dodge(0.8),
                 colour = "black", linewidth = 0.65, alpha = 0.78, outlier.shape = NA) +
    geom_jitter(aes(shape = Pathogen),
                position = position_jitterdodge(jitter.width = 0.14, dodge.width = 0.8),
                size = 1.2 * 1.61, alpha = 0.5, stroke = 0.2, colour = "black") +
    geom_text(data = cld_df,
              aes(label = Signif, y = y_pos, group = Pathogen),
              position = position_dodge(0.8), vjust = -0.2,
              family = "Times", fontface = "bold", size = 5.3 * 1.61) +
    facet_wrap(~Timepoint, nrow = 1) +
    scale_x_discrete(labels = c(
      "No AM Fungi"            = "No AM Fungi",
      "AM fungal community I"  = "AM fungal community I",
      "AM fungal community II" = "AM fungal community II"
    )) +
    scale_fill_manual(values = fill_pal, name = "Pathogen",
                      guide = guide_legend(override.aes = list(alpha = 1, size = 2.5 * 1.61))) +
    scale_shape_manual(values = shape_vals, name = "Pathogen") +
    labs(title = lbl$title, x = "", y = lbl$y, fill = "Pathogen") +
    theme_pubr(base_size = BASE, base_family = "Times", border = TRUE) +
    theme(
      plot.title         = element_markdown(size = TITLE_SZ, face = "bold", family = "Times"),
      axis.text.x        = element_text(angle = 38, hjust = 1, size = AXIS_TEXT, family = "Times"),
      axis.text.y        = element_text(size = AXIS_TEXT, family = "Times"),
      axis.title         = element_text(size = AXIS_TIT,  family = "Times", margin = margin(r = 10)),
      strip.text         = element_text(face = "bold", size = STRIP_TXT, family = "Times"),
      legend.position    = "bottom",
      legend.title       = element_text(face = "bold", family = "Times", size = LEG_TIT),
      legend.text        = element_text(size = LEG_TXT, family = "Times"),
      panel.grid.major.y = element_line(colour = "#EEEEEE", linetype = "dotted"),
      panel.grid.major.x = element_blank()
    ) +
    scale_y_continuous(breaks = pretty_breaks(6), expand = c(0,0)) +
    coord_cartesian(ylim = c(lower, upper))
  
  print(p)
  # Optional save:
  # ggsave(paste0("CN_", var, "_plot.png"), plot = p, width = 12, height = 6, dpi = 300)
}

# Done.
