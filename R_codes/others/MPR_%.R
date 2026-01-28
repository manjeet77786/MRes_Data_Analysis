# =============================================================================
# Foliar Phosphorus — Mycorrhizal P response (MPR, %)
# MPR = ([P - mean P of No AM Fungi]/mean P of No AM Fungi) × 100
# - Baseline (Before pathogen) uses Pathogen = Absent only
# - Violin + box + jitter + mean diamonds, CLD letters, 0% line
# =============================================================================
rm(list = ls())
suppressPackageStartupMessages({
  library(tibble); library(dplyr); library(purrr); library(stringr)
  library(ggplot2); library(ggtext); library(ggpubr); library(scales)
  library(emmeans); library(multcomp); library(car)
})

options(contrasts = c("contr.sum","contr.poly"))

CAP   <- 1.30
LABEL <- 0.83

# ------------------------ Hardcoded phosphorus (ppm) --------------------------
dat <- tibble::tribble(
  ~Plant_ID, ~Treatment, ~Timepoint, ~Pathogen, ~P_ppm,
  1, 'No AM Fungi', 'Before Pathogen', 'Absent', 977.0,
  2, 'No AM Fungi', 'Before Pathogen', 'Absent', 1258.0,
  3, 'No AM Fungi', 'Before Pathogen', 'Absent', 1254.0,
  52, 'No AM Fungi', 'Before Pathogen', 'Absent', 1065.0,
  53, 'No AM Fungi', 'Before Pathogen', 'Absent', 1160.0,
  54, 'No AM Fungi', 'Before Pathogen', 'Absent', 1220.0,
  18, 'Community I', 'Before Pathogen', 'Absent', 1129.0,
  19, 'Community I', 'Before Pathogen', 'Absent', 1350.0,
  20, 'Community I', 'Before Pathogen', 'Absent', 1101.0,
  69, 'Community I', 'Before Pathogen', 'Absent', 1375.0,
  70, 'Community I', 'Before Pathogen', 'Absent', 886.0,
  71, 'Community I', 'Before Pathogen', 'Absent', 1596.0,
  35, 'Community II', 'Before Pathogen', 'Absent', 1605.0,
  36, 'Community II', 'Before Pathogen', 'Absent', 1469.0,
  37, 'Community II', 'Before Pathogen', 'Absent', 1320.0,
  86, 'Community II', 'Before Pathogen', 'Absent', 1489.0,
  87, 'Community II', 'Before Pathogen', 'Absent', 1333.0,
  88, 'Community II', 'Before Pathogen', 'Absent', 1475.0,
  4, 'No AM Fungi', '1 week after', 'Absent', 601.0,
  6, 'No AM Fungi', '1 week after', 'Absent', 652.0,
  7, 'No AM Fungi', '1 week after', 'Absent', 710.0,
  8, 'No AM Fungi', '1 week after', 'Absent', 744.0,
  9, 'No AM Fungi', '1 week after', 'Absent', 691.0,
  12, 'No AM Fungi', '1 week after', 'Absent', 125.0,
  13, 'No AM Fungi', '1 week after', 'Absent', 42.0,
  14, 'No AM Fungi', '1 week after', 'Absent', 270.0,
  16, 'No AM Fungi', '1 week after', 'Absent', 683.0,
  17, 'No AM Fungi', '1 week after', 'Absent', 607.0,
  56, 'No AM Fungi', '1 week after', 'Present', 535.0,
  57, 'No AM Fungi', '1 week after', 'Present', 494.0,
  59, 'No AM Fungi', '1 week after', 'Present', 606.0,
  61, 'No AM Fungi', '1 week after', 'Present', 792.0,
  62, 'No AM Fungi', '1 week after', 'Present', 603.0,
  63, 'No AM Fungi', '1 week after', 'Present', 552.0,
  64, 'No AM Fungi', '1 week after', 'Present', 516.0,
  65, 'No AM Fungi', '1 week after', 'Present', 605.0,
  67, 'No AM Fungi', '1 week after', 'Present', 1168.0,
  68, 'No AM Fungi', '1 week after', 'Present', 627.0,
  21, 'Community I', '1 week after', 'Absent', 965.0,
  22, 'Community I', '1 week after', 'Absent', 1088.0,
  23, 'Community I', '1 week after', 'Absent', 743.0,
  24, 'Community I', '1 week after', 'Absent', 759.0,
  25, 'Community I', '1 week after', 'Absent', 936.0,
  27, 'Community I', '1 week after', 'Absent', 1018.0,
  28, 'Community I', '1 week after', 'Absent', 1000.0,
  29, 'Community I', '1 week after', 'Absent', 946.0,
  31, 'Community I', '1 week after', 'Absent', 692.0,
  33, 'Community I', '1 week after', 'Absent', 723.0,
  73, 'Community I', '1 week after', 'Present', 908.0,
  74, 'Community I', '1 week after', 'Present', 800.0,
  75, 'Community I', '1 week after', 'Present', 684.0,
  77, 'Community I', '1 week after', 'Present', 916.0,
  79, 'Community I', '1 week after', 'Present', 673.0,
  80, 'Community I', '1 week after', 'Present', 658.0,
  82, 'Community I', '1 week after', 'Present', 669.0,
  83, 'Community I', '1 week after', 'Present', 652.0,
  84, 'Community I', '1 week after', 'Present', 686.0,
  85, 'Community I', '1 week after', 'Present', 827.0,
  38, 'Community II', '1 week after', 'Absent', 1370.0,
  39, 'Community II', '1 week after', 'Absent', 1272.0,
  40, 'Community II', '1 week after', 'Absent', 1038.0,
  41, 'Community II', '1 week after', 'Absent', 1178.0,
  42, 'Community II', '1 week after', 'Absent', 1063.0,
  44, 'Community II', '1 week after', 'Absent', 1262.0,
  46, 'Community II', '1 week after', 'Absent', 1731.0,
  47, 'Community II', '1 week after', 'Absent', 862.0,
  49, 'Community II', '1 week after', 'Absent', 974.0,
  50, 'Community II', '1 week after', 'Absent', 885.0,
  89, 'Community II', '1 week after', 'Present', 727.0,
  92, 'Community II', '1 week after', 'Present', 690.0,
  94, 'Community II', '1 week after', 'Present', 978.0,
  95, 'Community II', '1 week after', 'Present', 814.0,
  96, 'Community II', '1 week after', 'Present', 526.0,
  97, 'Community II', '1 week after', 'Present', 1532.0,
  99, 'Community II', '1 week after', 'Present', 726.0,
  100, 'Community II', '1 week after', 'Present', 1041.0,
  101, 'Community II', '1 week after', 'Present', 1215.0,
  102, 'Community II', '1 week after', 'Present', 741.0,
  5, 'No AM Fungi', '2 week after', 'Absent', 622.0,
  10, 'No AM Fungi', '2 week after', 'Absent', 520.0,
  11, 'No AM Fungi', '2 week after', 'Absent', 109.0,
  15, 'No AM Fungi', '2 week after', 'Absent', 317.0,
  55, 'No AM Fungi', '2 week after', 'Present', 498.0,
  58, 'No AM Fungi', '2 week after', 'Present', 470.0,
  60, 'No AM Fungi', '2 week after', 'Present', 528.0,
  66, 'No AM Fungi', '2 week after', 'Present', 605.0,
  26, 'Community I', '2 week after', 'Absent', 768.0,
  30, 'Community I', '2 week after', 'Absent', 1058.0,
  32, 'Community I', '2 week after', 'Absent', 783.0,
  34, 'Community I', '2 week after', 'Absent', 859.0,
  72, 'Community I', '2 week after', 'Present', 866.0,
  76, 'Community I', '2 week after', 'Present', 1071.0,
  78, 'Community I', '2 week after', 'Present', 889.0,
  81, 'Community I', '2 week after', 'Present', 1012.0,
  43, 'Community II', '2 week after', 'Absent', 995.0,
  45, 'Community II', '2 week after', 'Absent', 866.0,
  48, 'Community II', '2 week after', 'Absent', 985.0,
  51, 'Community II', '2 week after', 'Absent', 758.0,
  90, 'Community II', '2 week after', 'Present', 841.0,
  91, 'Community II', '2 week after', 'Present', 806.0,
  93, 'Community II', '2 week after', 'Present', 702.0,
  98, 'Community II', '2 week after', 'Present', 748.0
)

# ------------------------ Factors + MPR calculation ---------------------------
wanted_levels <- c("Before Pathogen","1 week after","2 week after")
time_labels   <- c("Before Pathogen" = "Before pathogen inoculation",
                   "1 week after"    = "1 week post-inoculation",
                   "2 week after"    = "2 weeks post-inoculation")

df <- dat %>%
  mutate(
    Treatment = factor(Treatment,
                       levels = c("No AM Fungi","Community I","Community II")),
    Pathogen  = factor(Pathogen, levels = c("Absent","Present")),
    Timepoint = factor(Timepoint, levels = wanted_levels)
  )

df_mpr <- df %>%
  group_by(Timepoint, Pathogen) %>%
  mutate(
    mean_P_NoAM = mean(P_ppm[Treatment == "No AM Fungi"], na.rm = TRUE),
    MPR         = (P_ppm - mean_P_NoAM) / mean_P_NoAM * 100
  ) %>%
  ungroup() %>%
  mutate(
    FillGroup = ifelse(Timepoint == "Before Pathogen",
                       "Baseline", as.character(Pathogen))
  )

cat("Head of MPR:\n")
print(
  df_mpr %>%
    dplyr::select(Plant_ID, Treatment, Timepoint, Pathogen, P_ppm, MPR) %>%
    head()
)

# Only mycorrhizal plants for modelling/plotting
mpr_df <- df_mpr %>%
  filter(Treatment != "No AM Fungi", !is.na(MPR)) %>%
  mutate(Timepoint = factor(Timepoint, levels = wanted_levels, ordered = TRUE))

# ------------------------ Type III ANOVA on MPR ------------------------------
# Before pathogen: Treatment effect only
mpr_before <- mpr_df %>% filter(Timepoint == "Before Pathogen")
mod_before <- lm(MPR ~ Treatment, data = mpr_before)
cat("\nType-III ANOVA for MPR (Before pathogen):\n")
print(car::Anova(mod_before, type = 3))

# Post-inoculation: Treatment × Pathogen × Timepoint
mpr_post <- mpr_df %>% filter(Timepoint != "Before Pathogen")
mod_mpr  <- lm(MPR ~ Treatment * Pathogen * Timepoint, data = mpr_post)
cat("\nType-III ANOVA for MPR (post-inoculation):\n")
print(car::Anova(mod_mpr, type = 3))

# ------------------------ Shared plotting layers -----------------------------
add_layers <- function(dodge_w = 0.80, violin_w = 0.58) {
  list(
    geom_violin(
      aes(group = interaction(Treatment, Pathogen)),
      position = position_dodge(width = dodge_w),
      width = violin_w, alpha = 0.55, colour = "black",
      trim = FALSE, scale = "width", adjust = 1.1, linewidth = 0.5
    ),
    geom_boxplot(
      aes(group = interaction(Treatment, Pathogen)),
      width = 0.12, position = position_dodge(dodge_w),
      colour = "black", alpha = 0.9, linewidth = 0.6,
      outlier.shape = NA
    ),
    stat_summary(
      aes(group = interaction(Treatment, Pathogen)),
      fun = mean, geom = "point",
      shape = 23, size = 2.4, stroke = 0.45,
      fill = "white", colour = "black",
      position = position_dodge(dodge_w),
      na.rm = TRUE, show.legend = FALSE
    ),
    geom_point(
      aes(group = interaction(Treatment, Pathogen)),
      position = position_jitterdodge(jitter.width = 0.12,
                                      dodge.width = dodge_w),
      size = 1.2, alpha = 0.55, stroke = 0,
      colour = "black", show.legend = FALSE
    )
  )
}

# ------------------------ CLD helper for MPR ---------------------------------
make_cld_mpr <- function(dat) {
  tp_levels <- levels(dat$Timepoint)
  
  purrr::map_dfr(tp_levels, function(tp) {
    sub <- dat %>% filter(Timepoint == tp)
    
    if (tp == "Before Pathogen") {
      if (n_distinct(sub$Treatment) > 1) {
        m  <- lm(MPR ~ Treatment, data = sub)
        em <- emmeans(m, ~ Treatment)
        cl <- as.data.frame(cld(em, Letters = letters, type = "response"))
        cl$Pathogen <- "Absent"
      } else {
        cl <- data.frame(Treatment = unique(sub$Treatment),
                         .group = "a", Pathogen = "Absent")
      }
    } else {
      if (n_distinct(sub$Treatment) > 1 & n_distinct(sub$Pathogen) > 1) {
        m  <- lm(MPR ~ Treatment * Pathogen, data = sub)
        em <- emmeans(m, ~ Treatment * Pathogen)
        cl <- as.data.frame(cld(em, Letters = letters, type = "response"))
      } else {
        cl <- expand.grid(
          Treatment = unique(sub$Treatment),
          Pathogen  = unique(sub$Pathogen),
          .group    = "a"
        )
      }
    }
    
    cl$Timepoint <- tp
    cl
  }) %>%
    rename(Signif = .group) %>%
    mutate(Timepoint = factor(Timepoint, levels = tp_levels, ordered = TRUE)) %>%
    left_join(
      dat %>%
        group_by(Timepoint, Treatment, FillGroup) %>%
        summarise(y_pos = max(MPR, na.rm = TRUE) * CAP * LABEL,
                  .groups = "drop") %>%
        mutate(
          Pathogen = case_when(
            FillGroup == "Baseline" ~ "Absent",
            FillGroup == "Absent"   ~ "Absent",
            FillGroup == "Present"  ~ "Present"
          )
        ),
      by = c("Timepoint", "Treatment", "Pathogen")
    ) %>%
    mutate(y_pos = y_pos + 10)   # push CLD letters above violins
}

cld_mpr <- make_cld_mpr(mpr_df)

# ------------------------ Theme + scales -------------------------------------
fill_vals  <- c(Baseline = "#BDBDBD", Absent = "gray10", Present = "darkred")

theme_set(theme_minimal(base_size = 14 * 1.61, base_family = "Arial"))
theme_update(
  panel.grid.major.x = element_blank(),
  panel.grid.minor   = element_blank(),
  panel.grid.major.y = element_line(color = "#DDDDDD", linewidth = 0.4),
  axis.title         = element_text(face = "bold"),
  axis.title.y       = element_markdown(face = "bold", size = 22, angle = 90, vjust = 0.5),
  strip.text         = element_text(face = "bold", size = 22),
  plot.title         = element_markdown(face = "bold", size = 0),
  legend.position    = "bottom",
  legend.title       = element_text(face = "bold", size = 24),
  legend.text        = element_text(size = 22), 
  axis.text.y        = element_text(size = 20, margin = margin(t = 4), color = "black"), 
  axis.text.x        = element_text(size = 20, margin = margin(t = 4), color = "black")
)

xguide_single_line <- scale_x_discrete(guide = guide_axis(n.dodge = 1))

# ------------------------ MPR plot -------------------------------------------
make_mpr_singleframe <- function() {
  y_min_raw <- min(mpr_df$MPR, na.rm = TRUE)
  y_max_raw <- max(mpr_df$MPR, na.rm = TRUE)
  y_min     <- ifelse(y_min_raw > 0, 0, y_min_raw * 1.1)
  y_max     <- y_max_raw * CAP
  
  ggplot(mpr_df, aes(Treatment, MPR, fill = FillGroup)) +
    add_layers(0.80, 0.58) +
    geom_text(
      data = cld_mpr,
      aes(Treatment, y_pos, label = Signif,
          group = interaction(Treatment, Pathogen)),
      inherit.aes = FALSE,
      position = position_dodge2(width = 0.80, preserve = "single"),
      vjust = 0.1, size = 6, fontface = "bold", family = "Times"
    ) +
    facet_wrap(
      ~ factor(Timepoint,
               levels = wanted_levels,
               labels = time_labels[wanted_levels]),
      nrow = 1
    ) +
    xguide_single_line +
    scale_fill_manual(
      values = fill_vals,
      breaks = c("Absent", "Present"),
      name   = "Pathogen",
      guide  = guide_legend(override.aes = list(alpha = 1, size = 4))
    ) +
    scale_y_continuous(
      limits = c(y_min, y_max),
      expand = expansion(mult = c(0.05, 0.22)),
      breaks = pretty_breaks(6)
    ) +
    geom_hline(yintercept = 0, linetype = "dashed",
               colour = "grey40", linewidth = 0.5) +
    labs(
      title = "",
      x = "",
      y = "Mycorrhizal Phosph. response (%)",
      caption = ""
    ) +
    theme_pubr(base_size = 13, base_family = "Times", border = TRUE) +
    theme(
      axis.text.x        = element_text(angle = 0, hjust = 0.5,
                                        size = 18, family = "Times"),
      axis.text.y        = element_text(size = 18, family = "Times"),
      axis.title         = element_text(size = 20, family = "Times",
                                        margin = margin(r = 8)),
      strip.text         = element_text(size = 17, family = "Times",
                                        face = "bold"),
      strip.background   = element_rect(fill = "grey95",
                                        colour = "grey60", linewidth = 0.6),
      legend.position    = "bottom",
      legend.title       = element_text(face = "bold", family = "Times",
                                        size = 22),
      legend.text        = element_text(size = 20, family = "Times"),
      legend.spacing.x   = unit(8, "pt"),
      panel.grid.major.y = element_line(colour = "#DDDDDD",
                                        linetype = "dotted"),
      panel.grid.major.x = element_blank(),
      panel.spacing.x    = unit(0.9, "lines"),
      plot.margin        = margin(t = 8, r = 14, b = 6, l = 6)
    )
}

p_mpr <- make_mpr_singleframe()
print(p_mpr)

# Optional HD export
# ggsave("Foliar_P_MPR_pubready.png", p_mpr,
#        width = 12, height = 6.2, dpi = 400, bg = "white")
