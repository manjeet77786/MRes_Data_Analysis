###############################################################################
# Lesion Severity – Relative to No AM Fungi (Control removed from plot)
# - Stats (lm + Type-III ANOVA + CLD) still use log_lesion ~ Treatment
#   with ALL three treatments, including No AM Fungi.
# - Plot shows Community I & II as difference in loge(lesion length, cm)
#   relative to the No AM Fungi mean at each timepoint.
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggtext)
  library(scales)
  library(car)
  library(emmeans)
  library(multcomp)
})

# 1) Hard-coded lesion length data from Excel
csv_data <- "Plant_ID,AMF,Timepoint,Macrophomina,Lesion length (cm)
1,No AMF,Before Pathogen,Absent,0.0
2,No AMF,Before Pathogen,Absent,0.0
3,No AMF,Before Pathogen,Absent,0.0
4,No AMF,1 week after,Absent,0.0
5,No AMF,2 week after,Absent,0.0
6,No AMF,1 week after,Absent,0.0
7,No AMF,1 week after,Absent,0.0
8,No AMF,1 week after,Absent,0.0
9,No AMF,1 week after,Absent,0.0
10,No AMF,2 week after,Absent,0.0
11,No AMF,2 week after,Absent,0.0
12,No AMF,1 week after,Absent,0.0
13,No AMF,1 week after,Absent,0.0
14,No AMF,1 week after,Absent,0.0
15,No AMF,2 week after,Absent,0.0
16,No AMF,1 week after,Absent,0.0
17,No AMF,1 week after,Absent,0.0
18,AM_1,Before Pathogen,Absent,0.0
19,AM_1,Before Pathogen,Absent,0.0
20,AM_1,Before Pathogen,Absent,0.0
21,AM_1,1 week after,Absent,0.0
22,AM_1,1 week after,Absent,0.0
23,AM_1,1 week after,Absent,0.0
24,AM_1,1 week after,Absent,0.0
25,AM_1,1 week after,Absent,0.0
26,AM_1,2 week after,Absent,0.0
27,AM_1,1 week after,Absent,0.0
28,AM_1,1 week after,Absent,0.0
29,AM_1,1 week after,Absent,0.0
30,AM_1,2 week after,Absent,0.0
31,AM_1,1 week after,Absent,0.0
32,AM_1,2 week after,Absent,0.0
33,AM_1,1 week after,Absent,0.0
34,AM_1,2 week after,Absent,0.0
35,AM_2,Before Pathogen,Absent,0.0
36,AM_2,Before Pathogen,Absent,0.0
37,AM_2,Before Pathogen,Absent,0.0
38,AM_2,1 week after,Absent,0.0
39,AM_2,1 week after,Absent,0.0
40,AM_2,1 week after,Absent,0.0
41,AM_2,1 week after,Absent,0.0
42,AM_2,1 week after,Absent,0.0
43,AM_2,2 week after,Absent,0.0
44,AM_2,1 week after,Absent,0.0
45,AM_2,2 week after,Absent,0.0
46,AM_2,1 week after,Absent,0.0
47,AM_2,1 week after,Absent,0.0
48,AM_2,2 week after,Absent,0.0
49,AM_2,1 week after,Absent,0.0
50,AM_2,1 week after,Absent,0.0
51,AM_2,2 week after,Absent,0.0
52,No AMF,Before Pathogen,Absent,0.0
53,No AMF,Before Pathogen,Absent,0.0
54,No AMF,Before Pathogen,Absent,0.0
55,No AMF,2 week after,Present,5.5
56,No AMF,1 week after,Present,3.0
57,No AMF,1 week after,Present,11.0
58,No AMF,2 week after,Present,6.0
59,No AMF,1 week after,Present,10.8
60,No AMF,2 week after,Present,4.5
61,No AMF,1 week after,Present,5.5
62,No AMF,1 week after,Present,2.5
63,No AMF,1 week after,Present,5.0
64,No AMF,1 week after,Present,2.5
65,No AMF,1 week after,Present,4.4
66,No AMF,2 week after,Present,5.5
67,No AMF,1 week after,Present,7.7
68,No AMF,1 week after,Present,2.9
69,AM_1,Before Pathogen,Absent,0.0
70,AM_1,Before Pathogen,Absent,0.0
71,AM_1,Before Pathogen,Absent,0.0
72,AM_1,2 week after,Present,1.8
73,AM_1,1 week after,Present,0.7
74,AM_1,1 week after,Present,0.9
75,AM_1,1 week after,Present,3.3
76,AM_1,2 week after,Present,1.5
77,AM_1,1 week after,Present,0.65
78,AM_1,2 week after,Present,5.3
79,AM_1,1 week after,Present,0.9
80,AM_1,1 week after,Present,1.2
81,AM_1,2 week after,Present,2.1
82,AM_1,1 week after,Present,3.0
83,AM_1,1 week after,Present,0.85
84,AM_1,1 week after,Present,7.5
85,AM_1,1 week after,Present,0.5
86,AM_2,Before Pathogen,Absent,0.0
87,AM_2,Before Pathogen,Absent,0.0
88,AM_2,Before Pathogen,Absent,0.0
89,AM_2,1 week after,Present,9.0
90,AM_2,2 week after,Present,4.3
91,AM_2,2 week after,Present,6.0
92,AM_2,1 week after,Present,7.0
93,AM_2,2 week after,Present,3.3
94,AM_2,1 week after,Present,6.2
95,AM_2,1 week after,Present,7.7
96,AM_2,1 week after,Present,7.0
97,AM_2,1 week after,Present,4.1
98,AM_2,2 week after,Present,4.3
99,AM_2,1 week after,Present,8.3
100,AM_2,1 week after,Present,8.0
101,AM_2,1 week after,Present,4.9
102,AM_2,1 week after,Present,6.5"

raw_data <- read.csv(text = csv_data, check.names = FALSE)
names(raw_data) <- trimws(names(raw_data))
raw_data[] <- lapply(raw_data, function(x) if (is.character(x)) trimws(x) else x)

# 2) Data preprocessing
les <- raw_data %>%
  rename(
    Treatment = AMF,
    Pathogen = Macrophomina,
    lesion_cm = `Lesion length (cm)`
  ) %>%
  filter(
    Timepoint %in% c("1 week after", "2 week after"),
    Pathogen == "Present"
  ) %>%
  mutate(
    Treatment = factor(
      Treatment,
      levels = c("No AMF", "AM_1", "AM_2"),
      labels = c("No AM Fungi", "Community I", "Community II")
    ),
    Timepoint = factor(
      Timepoint,
      levels = c("1 week after", "2 week after")
    ),
    log_lesion = log(lesion_cm)
  )

# 3) Statistical analysis (UNCHANGED: uses full data incl. control)
options(contrasts = c("contr.treatment", "contr.treatment"))

models <- split(les, les$Timepoint) %>%
  map(~ lm(log_lesion ~ Treatment, data = .x))

# ANOVA results
results <- imap(models, function(mod, tp) {
  a3 <- Anova(mod, type = "III")
  list(F = a3$`F value`["Treatment"], p = a3$`Pr(>F)`["Treatment"])
})

# EMMs and Tukey letters
emm <- map(models, emmeans, specs = ~ Treatment, type = "response")
cld_df <- imap_dfr(emm, \(em, tp) {
  as.data.frame(suppressMessages(cld(em, Letters = letters, adjust = "tukey"))) %>%
    mutate(Timepoint = tp)
}) %>%
  rename(Signif = .group)

# Sample sizes per group (for reporting)
sample_sizes <- les %>%
  group_by(Timepoint, Treatment) %>%
  summarise(n = n(), .groups = "drop")

cld_df <- left_join(cld_df, sample_sizes, by = c("Timepoint", "Treatment"))

# 4) NEW: Dataset for plotting = Community I & II RELATIVE to No AM Fungi
#    log_diff = log_lesion_AM - mean(log_lesion_NoAM) within each timepoint
control_means <- les %>%
  filter(Treatment == "No AM Fungi") %>%
  group_by(Timepoint) %>%
  summarise(control_mean = mean(log_lesion), .groups = "drop")

les_rel <- les %>%
  filter(Treatment != "No AM Fungi") %>%
  left_join(control_means, by = "Timepoint") %>%
  mutate(
    log_diff = log_lesion - control_mean   # 0 = same as control; <0 = less disease
  )

# y-axis breaks for the relative plot
y_breaks <- pretty(range(les_rel$log_diff, na.rm = TRUE), n = 7)

# CLD letter positions for the relative plot (only AM communities)
letter_pos_rel <- les_rel %>%
  group_by(Timepoint, Treatment) %>%
  summarise(
    y = max(log_diff, na.rm = TRUE) + 0.25,
    .groups = "drop"
  )

cld_plot <- cld_df %>%
  filter(Treatment != "No AM Fungi") %>%
  left_join(letter_pos_rel, by = c("Timepoint", "Treatment"))

# 5) Color palette
pal_colors <- c(
  "No AM Fungi" = "#8C8C8C",
  "Community I" = "steelblue",
  "Community II" = "#E69F00"
)

# 6) Theme
theme_enhanced <- function(base_size = 14) {
  theme_minimal(base_size = base_size, base_family = "Arial") %+replace%
    theme(
      plot.title = element_markdown(face = "bold", size = 18, hjust = 0,
                                    margin = margin(b = 8)),
      plot.subtitle = element_markdown(size = 14, hjust = 0.5, color = "grey40",
                                       margin = margin(b = 15)),
      axis.title = element_text(face = "bold", size = 22),
      axis.title.y = element_markdown(face = "bold", size = 22, angle = 90, vjust = 0.5),
      axis.text = element_text(size = 19, color = "black"),
      strip.text = element_text(face = "bold", size = 22,
                                margin = margin(t = 8, b = 8)),
      strip.background = element_rect(fill = "#F5F5F5", color = "grey60",
                                      linewidth = 0.5),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(color = "#E8E8E8", linewidth = 0.4),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "grey50", fill = NA, linewidth = 0.6),
      panel.spacing.x = unit(24, "pt"),
      legend.title = element_text(face = "bold", size = 24),
      legend.text = element_text(size = 24),
      legend.position = "bottom",
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA)
    )
}

# 7) Layers (same as before)
add_enhanced_layers <- function() {
  list(
    geom_violin(aes(fill = Treatment), alpha = 0.5, trim = FALSE,
                scale = "width", adjust = 1.2),
    geom_boxplot(aes(fill = Treatment), width = 0.09, alpha = 1,
                 color = "black", linewidth = 0.7, outlier.shape = NA),
    stat_summary(fun = mean, geom = "point", shape = 23, size = 1.9,
                 stroke = 0.5, fill = "#FFFAFA", color = "#666666")
  )
}

# 8) Plot: ONLY Community I & II, expressed relative to No AM Fungi
p_enhanced <- ggplot(les_rel, aes(x = Treatment, y = log_diff)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  add_enhanced_layers() +
  geom_text(data = cld_plot,
            aes(x = Treatment, y = y, label = Signif),
            size = 8, fontface = "bold", color = "black") +
  geom_text(data = cld_plot,
            aes(x = Treatment,
                y = min(les_rel$log_diff, na.rm = TRUE) - 0.15,
                label = paste0("n=", n)),
            size = 0.00001, color = "white") +   # effectively hidden
  facet_wrap(
    ~ Timepoint, nrow = 1, scales = "fixed",
    labeller = labeller(Timepoint = c(
      "1 week after" = "1 week post-inoculation",
      "2 week after" = "2 weeks post-inoculation"
    ))
  ) +
  scale_fill_manual(values = pal_colors, name = "Treatment") +
  scale_shape_manual(values = c(21, 22, 23), name = "Treatment") +
  scale_y_continuous(
    name = "Difference in log<sub>e</sub>(Lesion length, cm)<br>relative to No AM Fungi",
    breaks = y_breaks,
    expand = expansion(mult = c(0.05, 0.08))
  ) +
  labs(
    title = "",
    subtitle = "",
    x = NULL
  ) +
  theme_enhanced() +
  guides(shape = "none")

# 9) Save function
save_full_hd <- function(plot, filename, width_px = 2560, height_px = 1440, dpi = 320) {
  if (requireNamespace("ragg", quietly = TRUE)) {
    ggsave(filename, plot = plot, device = ragg::agg_png,
           width = width_px, height = height_px, units = "px", dpi = dpi, bg = "white")
  } else {
    ggsave(filename, plot = plot, width = width_px / 300, height = height_px / 300,
           units = "in", dpi = 320, bg = "white")
  }
}

# 10) Display and save
print(p_enhanced)
save_full_hd(p_enhanced, "lesion_severity_relative_to_NoAM_HD.png")

# 11) Print summary statistics (unchanged)
F1 <- results[["1 week after"]]$F
p1 <- results[["1 week after"]]$p
F2 <- results[["2 week after"]]$F
p2 <- results[["2 week after"]]$p

cat("\n=== STATISTICAL SUMMARY ===\n")
cat("1 week post-inoculation: F(2,27) =", round(F1, 2), ", p =", round(p1, 4), "\n")
cat("2 weeks post-inoculation: F(2,9)  =", round(F2, 2), ", p =", round(p2, 4), "\n")
cat("\nCLD Letters (based on full model incl. control):\n")
print(dplyr::select(cld_df, Timepoint, Treatment, Signif, n))
