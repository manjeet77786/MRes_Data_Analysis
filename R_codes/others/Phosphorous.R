# =============================================================================
# Foliar Phosphorus (ppm) — MEAN DIAMONDS INSIDE EACH BOXPLOT
# =============================================================================
rm(list = ls())
suppressPackageStartupMessages({
  library(tibble); library(dplyr); library(purrr); library(stringr)
  library(ggplot2); library(ggtext); library(ggpubr); library(scales)
  library(emmeans); library(multcomp); library(car)
})
options(contrasts = c("contr.sum","contr.poly"))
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
# ------------------------ Factors with shorter labels -------------------------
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
# ------------------------ Type III ANOVA + CLDs -------------------------------
run_type3_and_cld <- function(formula, data, specs, labels) {
  m  <- lm(formula, data = data)
  print(car::Anova(m, type = 3))
  cl <- multcomp::cld(emmeans::emmeans(m, specs), adjust = "tukey", Letters = letters)
  as.data.frame(cl) %>% dplyr::rename(Signif = .group) %>% dplyr::mutate(!!!labels)
}
base_df <- df %>% filter(Timepoint == "Before Pathogen") %>% rename(Y = P_ppm)
cld0 <- run_type3_and_cld(
  Y ~ Treatment, base_df,
  specs = ~ Treatment,
  labels = list(Pathogen = "Absent", Timepoint = "Before Pathogen")
)
post_levels <- setdiff(levels(df$Timepoint), "Before Pathogen")
cld_post <- purrr::map_dfr(post_levels, function(tp) {
  dd <- df %>% filter(Timepoint == tp) %>% rename(Y = P_ppm)
  run_type3_and_cld(
    Y ~ Treatment * Pathogen, dd,
    specs = ~ Treatment * Pathogen,
    labels = list(Timepoint = tp)
  )
})
cld_all <- dplyr::bind_rows(cld0, cld_post)
# ------------------------ Updated font sizes to match second example -----------
fill_vals  <- c(Baseline = "#BDBDBD", Absent = "#bdd373" , Present = "chocolate4")
shape_vals <- c(Absent = 21, Present = 22)
BASE       <- 14 * 1.61
AXIS_TEXT  <- 24  # Changed from 8.5 * 1.61
AXIS_TIT   <- 24  # Changed from 12 * 1.61
STRIP_TXT  <- 24  # Changed from 9 * 1.61
TITLE_SZ   <- 24  # Changed from 16 * 1.61
LEG_TIT    <- 24  # Changed from 8.5 * 1.61
LEG_TXT    <- 27  # Changed from 8 * 1.61
axis_pad   <- 1.18
LETTER_FRAC <- 0.96
df_plot <- df %>%
  rename(Y = P_ppm) %>%
  mutate(FillGroup = ifelse(Timepoint == "Before Pathogen",
                            "Baseline", as.character(Pathogen)))
# CLD label positions
pos_df <- df_plot %>%
  group_by(Timepoint, Treatment, Pathogen) %>%
  summarise(y_pos = max(Y, na.rm = TRUE) * axis_pad * LETTER_FRAC, .groups = "drop")
cld_plot_df <- left_join(cld_all, pos_df, by = c("Timepoint","Treatment","Pathogen"))
lower <- 0
upper <- max(df_plot$Y, na.rm = TRUE) * axis_pad
# ------------------------ Plot with updated font sizes ---------------
p <- ggplot(df_plot, aes(x = Treatment, y = Y)) +
  # Violins with dodge
  geom_violin(aes(fill = FillGroup), width = 0.85, position = position_dodge(0.65),
              colour = "black", alpha = 0.19, trim = TRUE, linewidth = 0.4) +
  # Boxplots with dodge  
  geom_boxplot(aes(fill = FillGroup), width = 0.28, position = position_dodge(0.65), 
               colour = "black", outlier.shape = NA, alpha = 0.75, linewidth = 0.65) +
  # Jittered points with dodge
  geom_jitter(aes(shape = Pathogen, group = interaction(Treatment, Pathogen)),
              position = position_jitterdodge(jitter.width = 0.10, dodge.width = 0.65),
              size = 1.2 * 1.61, colour = "black", alpha = 0.5, stroke = 0.2, show.legend = FALSE) +
  # MEAN DIAMONDS - PROPERLY POSITIONED INSIDE EACH BOXPLOT
  stat_summary(aes(group = interaction(Treatment, Pathogen)), 
               fun = mean, geom = "point",
               position = position_dodge(width = 0.65),
               shape = 23, size = 2.0 * 1.61, fill = "white",
               colour = "black", stroke = 0.35, show.legend = FALSE) +
  # CLD letters
  geom_text(data = cld_plot_df,
            inherit.aes = FALSE,
            aes(x = Treatment, y = y_pos, label = Signif, group = Pathogen),
            position = position_dodge2(width = 0.65, preserve = "single"),
            vjust = -0.2, size = 4.5 * 1.61, fontface = "bold", family = "Times") +
  # Facets
  facet_wrap(~ factor(Timepoint, levels = wanted_levels, labels = time_labels),
             nrow = 1, scales = "fixed") +
  # Scales
  scale_y_continuous(limits = c(lower, upper), breaks = pretty_breaks(6), expand = c(0, 0)) +
  scale_fill_manual(values = fill_vals, breaks = c("Absent","Present"), name = "Pathogen",
                    guide = guide_legend(override.aes = list(alpha = 1, size = 2 * 1.61))) +
  scale_shape_manual(values = shape_vals, name = "Pathogen") +
  # Labels
  labs(title =NULL, x =NULL,
       y = expression(Phosphorus ~"(ppm)"),
       caption =NULL) +
  # Theme with updated font sizes
  theme_pubr(base_size = BASE, base_family = "Times", border = TRUE) +
  theme(
    plot.title         = ggtext::element_markdown(size = TITLE_SZ, face = "bold", family = "Times"),
    axis.text.x        = element_text(angle = 0, hjust = 0.5, size = 20, family = "Times", color = "black"),
    axis.text.y        = element_text(size = 16, family = "Times", color = "black"),
    axis.title         = element_text(size = AXIS_TIT, family = "Times", face = "bold", margin = margin(r = 8)),
    strip.text         = element_text(face = "bold", size = 20, family = "Times"),
    legend.position    = "bottom",
    legend.title       = element_text(face = "bold", family = "Times", size = LEG_TIT),
    legend.text        = element_text(size = 21, family = "Times"),
    panel.grid.major.y = element_line(colour = "#EEEEEE", linetype = "dotted"),
    panel.grid.major.x = element_blank(),
  )
print(p)
ggsave("Foliar_P_FIXED.png", p, width = 20, height = 8, units = "in", dpi = 450)
