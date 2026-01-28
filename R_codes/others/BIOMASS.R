###############################################################################
# Biomass — Single-frame (weeks), violin+box+jitter, snow-white diamond means
#           No error bars, modern palette, clear panel boundary, HD exports
#           Small single-line x-axis labels (no overlap) - INCREASED FONT SIZES
#           INCLUDING BEFORE PATHOGEN TIMEPOINTS - CORRECT ORDER
###############################################################################
suppressPackageStartupMessages({
  library(tidyverse)
  library(ggtext)
  library(ggpubr)
  library(car)
  library(rstatix)
  library(broom)
  library(emmeans)
  library(multcomp)
  library(scales)
  if (!requireNamespace("ragg", quietly = TRUE)) {
    message("Tip: install.packages('ragg') for the crispest PNG exports.")
  }
})

# Type-III contrasts
options(contrasts = c("contr.sum", "contr.poly"))

# Placement constants for CLD letters
CAP   <- 1.30
LABEL <- 0.83

# ----------------------- 1) Hardcoded dataset (from Excel) -------------------
csv_data <- "Plant_ID,AMF,Timepoint,Macrophomina,Root (g),Leaf (g),Shoot (g),Panicle (g)
1,No AMF,Before Pathogen,Absent,2.08,2.16,2.58,0.0
2,No AMF,Before Pathogen,Absent,2.7,2.89,5.07,0.98
3,No AMF,Before Pathogen,Absent,2.1,1.81,4.3,1.48
4,No AMF,1 week after,Absent,2.9,3.26,8.33,2.91
5,No AMF,2 week after,Absent,2.51,2.75,7.15,7.31
6,No AMF,1 week after,Absent,1.97,2.06,6.62,4.03
7,No AMF,1 week after,Absent,2.12,2.06,8.14,6.89
8,No AMF,1 week after,Absent,2.22,2.05,5.52,3.0
9,No AMF,1 week after,Absent,2.04,2.0,6.41,4.01
10,No AMF,2 week after,Absent,2.45,2.43,7.91,4.91
11,No AMF,2 week after,Absent,2.29,1.95,5.48,6.14
12,No AMF,1 week after,Absent,2.14,2.17,6.86,4.73
13,No AMF,1 week after,Absent,1.85,1.75,6.21,2.88
14,No AMF,1 week after,Absent,2.6,2.64,7.01,3.77
15,No AMF,2 week after,Absent,3.12,2.76,7.32,4.75
16,No AMF,1 week after,Absent,1.91,2.26,5.14,2.51
17,No AMF,1 week after,Absent,2.07,2.34,7.04,3.77
18,AM_1,Before Pathogen,Absent,2.1,1.94,1.37,0.0
19,AM_1,Before Pathogen,Absent,1.21,1.79,1.43,0.0
20,AM_1,Before Pathogen,Absent,0.9,1.3,0.82,0.0
21,AM_1,1 week after,Absent,2.45,2.54,4.93,7.8
22,AM_1,1 week after,Absent,1.1,1.65,2.27,0.61
23,AM_1,1 week after,Absent,2.46,2.76,6.81,8.98
24,AM_1,1 week after,Absent,1.43,2.29,3.7,3.19
25,AM_1,1 week after,Absent,1.5,2.12,3.63,3.15
26,AM_1,2 week after,Absent,2.37,2.93,5.22,4.33
27,AM_1,1 week after,Absent,1.53,2.52,3.69,2.5
28,AM_1,1 week after,Absent,2.55,2.74,6.21,3.55
29,AM_1,1 week after,Absent,0.84,1.49,1.57,0.0
30,AM_1,2 week after,Absent,3.55,4.15,8.66,1.17
31,AM_1,1 week after,Absent,1.58,3.29,4.49,1.18
32,AM_1,2 week after,Absent,2.48,2.9,6.04,5.72
33,AM_1,1 week after,Absent,2.65,3.29,6.77,4.86
34,AM_1,2 week after,Absent,2.92,3.67,6.58,6.81
35,AM_2,Before Pathogen,Absent,4.08,2.99,7.11,3.1
36,AM_2,Before Pathogen,Absent,3.16,2.94,5.62,1.81
37,AM_2,Before Pathogen,Absent,4.65,2.5,5.49,2.22
38,AM_2,1 week after,Absent,3.0,2.76,4.92,9.28
39,AM_2,1 week after,Absent,2.71,2.64,4.56,7.65
40,AM_2,1 week after,Absent,3.67,2.45,5.82,10.62
41,AM_2,1 week after,Absent,3.23,2.96,5.48,9.88
42,AM_2,1 week after,Absent,2.55,2.52,4.78,8.25
43,AM_2,2 week after,Absent,2.74,2.6,5.77,11.14
44,AM_2,1 week after,Absent,3.7,2.9,5.32,9.45
45,AM_2,2 week after,Absent,2.6,1.9,5.02,9.43
46,AM_2,1 week after,Absent,2.27,2.04,5.12,5.18
47,AM_2,1 week after,Absent,4.35,2.83,6.28,11.17
48,AM_2,2 week after,Absent,2.93,2.36,4.71,10.92
49,AM_2,1 week after,Absent,3.2,2.75,5.75,10.5
50,AM_2,1 week after,Absent,2.95,3.15,6.64,8.4
51,AM_2,2 week after,Absent,3.3,2.65,6.32,10.01
52,No AMF,Before Pathogen,Absent,3.27,2.1,3.35,0.85
53,No AMF,Before Pathogen,Absent,2.12,2.48,3.82,0.0
54,No AMF,Before Pathogen,Absent,1.82,1.86,3.85,1.28
55,No AMF,2 week after,Present,2.67,2.25,5.55,8.19
56,No AMF,1 week after,Present,2.27,2.24,4.66,2.73
57,No AMF,1 week after,Present,2.23,1.72,4.86,3.88
58,No AMF,2 week after,Present,2.33,2.09,5.89,6.3
59,No AMF,1 week after,Present,2.34,2.26,5.01,6.24
60,No AMF,2 week after,Present,2.45,1.98,4.77,0.5
61,No AMF,1 week after,Present,2.54,2.64,7.28,2.57
62,No AMF,1 week after,Present,1.85,1.6,4.19,2.72
63,No AMF,1 week after,Present,2.6,2.35,6.02,7.03
64,No AMF,1 week after,Present,2.53,2.22,6.7,4.32
65,No AMF,1 week after,Present,2.5,1.9,5.63,3.22
66,No AMF,2 week after,Present,2.21,2.2,5.99,7.02
67,No AMF,1 week after,Present,2.25,2.09,6.39,3.3
68,No AMF,1 week after,Present,2.05,1.6,5.19,3.31
69,AM_1,Before Pathogen,Absent,1.3,2.09,1.64,0.0
70,AM_1,Before Pathogen,Absent,0.3,0.38,0.44,0.0
71,AM_1,Before Pathogen,Absent,1.25,1.6,1.07,0.0
72,AM_1,2 week after,Present,3.0,3.33,6.78,8.1
73,AM_1,1 week after,Present,1.18,2.3,3.2,0.66
74,AM_1,1 week after,Present,1.46,2.1,3.36,0.93
75,AM_1,1 week after,Present,2.68,3.19,6.09,5.27
76,AM_1,2 week after,Present,2.04,3.08,4.63,6.81
77,AM_1,1 week after,Present,3.25,2.57,5.25,1.5
78,AM_1,2 week after,Present,3.06,3.21,5.8,9.56
79,AM_1,1 week after,Present,1.93,2.51,4.34,3.61
80,AM_1,1 week after,Present,2.26,2.35,3.75,2.59
81,AM_1,2 week after,Present,1.35,2.42,4.17,7.99
82,AM_1,1 week after,Present,2.36,2.54,4.98,6.02
83,AM_1,1 week after,Present,3.38,3.82,8.81,5.69
84,AM_1,1 week after,Present,2.6,2.65,5.61,7.45
85,AM_1,1 week after,Present,3.12,3.67,7.61,1.7
86,AM_2,Before Pathogen,Absent,4.76,2.72,6.4,2.4
87,AM_2,Before Pathogen,Absent,4.75,3.36,6.53,2.46
88,AM_2,Before Pathogen,Absent,4.4,2.66,4.9,2.01
89,AM_2,1 week after,Present,3.5,2.81,6.4,8.95
90,AM_2,2 week after,Present,3.05,2.39,6.86,5.83
91,AM_2,2 week after,Present,3.03,2.48,4.2,7.68
92,AM_2,1 week after,Present,2.45,2.4,5.96,9.08
93,AM_2,2 week after,Present,3.54,2.95,7.21,5.43
94,AM_2,1 week after,Present,3.22,2.14,4.95,8.1
95,AM_2,1 week after,Present,3.55,1.9,6.14,7.12
96,AM_2,1 week after,Present,2.5,2.27,4.17,6.2
97,AM_2,1 week after,Present,3.95,1.85,4.76,6.42
98,AM_2,2 week after,Present,2.1,2.02,5.17,9.25
99,AM_2,1 week after,Present,2.82,2.45,7.61,10.3
100,AM_2,1 week after,Present,2.2,2.32,4.73,9.03
101,AM_2,1 week after,Present,3.7,2.65,5.03,9.05
102,AM_2,1 week after,Present,2.5,1.55,4.95,8.0"

bio_raw <- read.csv(text = csv_data, check.names = FALSE)

# Trim headers and character values
names(bio_raw) <- trimws(names(bio_raw))
bio_raw[] <- lapply(bio_raw, function(x) if (is.character(x)) trimws(x) else x)

# ----------------------- 2) Tidy & derive variables -------------------------
bio <- bio_raw %>%
  rename(
    Pathogen  = Macrophomina,
    Root      = `Root (g)`,
    Leaf      = `Leaf (g)`,
    Shoot     = `Shoot (g)`,
    Panicle   = `Panicle (g)`
  ) %>%
  filter(Timepoint %in% c("Before Pathogen", "1 week after", "2 week after")) %>%
  mutate(
    Pathogen  = factor(Pathogen, levels = c("Absent", "Present")),
    AMF       = factor(AMF,
                       levels = c("No AMF", "AM_1", "AM_2"),
                       labels = c("No AM Fungi", "Community I", "Community II")),
    # FIXED: Ensure correct chronological order
    Timepoint = factor(Timepoint, 
                       levels = c("Before Pathogen", "1 week after", "2 week after"),
                       ordered = TRUE),
    total     = Root + Leaf + Shoot + Panicle,
    RSratio   = Root / Shoot,
    FillGroup = ifelse(Timepoint == "Before Pathogen", "Baseline", as.character(Pathogen))
  ) %>% 
  # Ensure proper ordering by refactoring
  arrange(Timepoint, AMF, Pathogen) %>%
  droplevels()

# Verify the factor levels
print("Timepoint factor levels:")
print(levels(bio$Timepoint))

# ----------------------- 3) Labels, palette, theme --------------------------
# ENSURE labels match the correct chronological order
tp_labels <- c(
  "Before Pathogen" = "Before pathogen inoculation",
  "1 week after" = "1 week post-inoculation", 
  "2 week after" = "2 weeks post-inoculation"
)

fill_vals <- c(Baseline = "#BDBDBD", Absent = "#bdd373", Present = "chocolate4")
shape_vals <- c(Baseline = 21, Absent = 21, Present = 22)

theme_set(theme_minimal(base_size = 14 * 1.61, base_family = "Arial"))
theme_update(
  panel.grid.major.x = element_blank(),
  panel.grid.minor   = element_blank(),
  panel.grid.major.y = element_line(color = "#E6E6E6", linewidth = 0.4),
  axis.title         = element_text(face = "bold"),
  axis.title.y = element_markdown(face = "bold", size = 24, angle = 90, vjust = 0.5),
  strip.text         = element_text(face = "bold", size=24),
  plot.title         = element_markdown(face = "bold", size = 24),
  legend.position    = "bottom",
  legend.title       = element_text(face = "bold", size = 24),
  legend.text = element_text(size = 27), 
  axis.text.y        = element_text(size = 24, margin = margin(t = 4), color = "black"), 
  axis.text.x        = element_text(size = 24, margin = margin(t = 4), color = "black")
)

panel_boundary <- theme(
  panel.border     = element_rect(color = "grey55", fill = NA, linewidth = 0.6),
  panel.spacing.x  = unit(14, "pt"),
  strip.background = element_rect(fill = "#F2F2F2", color = "grey60")
)

xguide_single_line <- scale_x_discrete(guide = guide_axis(n.dodge = 1))

# ----------------------- 4) ANOVA -------
bio_post <- bio %>% filter(Timepoint != "Before Pathogen")
mod_post <- lm(total ~ AMF * Pathogen * Timepoint, data = bio_post)
cat("ANOVA for Post-Inoculation timepoints:\n")
print(car::Anova(mod_post, type = 3))

bio_before <- bio %>% filter(Timepoint == "Before Pathogen")
mod_before <- lm(total ~ AMF, data = bio_before)
cat("\nANOVA for Before Pathogen timepoint:\n")
print(car::Anova(mod_before, type = 3))

# ----------------------- 5) CLD letters function ---------------------
get_cld_letters <- function(dat, timepoint_val) {
  sub <- dat %>% filter(Timepoint == timepoint_val)
  
  if (timepoint_val == "Before Pathogen") {
    if (n_distinct(sub$AMF) > 1) {
      m <- lm(total ~ AMF, data = sub)
      em <- emmeans(m, ~ AMF)
      cl <- as.data.frame(cld(em, Letters = letters, type = "response"))
      cl$Pathogen <- "Baseline"
    } else {
      cl <- data.frame(AMF = unique(sub$AMF), .group = "a", Pathogen = "Baseline")
    }
  } else {
    if (n_distinct(sub$AMF) > 1 & n_distinct(sub$Pathogen) > 1) {
      m <- lm(total ~ AMF * Pathogen, data = sub)
      em <- emmeans(m, ~ AMF * Pathogen)
      cl <- as.data.frame(cld(em, Letters = letters, type = "response"))
    } else {
      cl <- expand.grid(
        AMF = unique(sub$AMF),
        Pathogen = unique(sub$Pathogen),
        .group = "a"
      )
    }
  }
  
  cl$Timepoint <- timepoint_val
  return(cl)
}

# Generate CLD maintaining order
cld_total <- map_dfr(levels(bio$Timepoint), ~get_cld_letters(bio, .x)) %>%
  rename(Signif = .group) %>%
  mutate(Timepoint = factor(Timepoint, levels = levels(bio$Timepoint), ordered = TRUE)) %>%
  left_join(
    bio %>% 
      group_by(Timepoint, AMF, FillGroup) %>%
      summarise(y_pos = max(total, na.rm = TRUE) * CAP * LABEL, .groups = "drop") %>%
      mutate(Pathogen = case_when(
        FillGroup == "Baseline" ~ "Baseline",
        FillGroup == "Absent" ~ "Absent", 
        FillGroup == "Present" ~ "Present"
      )),
    by = c("Timepoint", "AMF", "Pathogen")
  )

# ----------------------- 6) Updated organ CLD function -----------------------
make_cld_organ <- function(df_o) {
  map_dfr(levels(df_o$Timepoint), function(timepoint_val) {
    sub <- df_o %>% filter(Timepoint == timepoint_val)
    
    if (timepoint_val == "Before Pathogen") {
      if (n_distinct(sub$AMF) > 1) {
        m <- lm(Biomass ~ AMF, data = sub)
        em <- emmeans(m, ~ AMF)
        cl <- as.data.frame(cld(em, Letters = letters, type = "response"))
        cl$Pathogen <- "Baseline"
      } else {
        cl <- data.frame(AMF = unique(sub$AMF), .group = "a", Pathogen = "Baseline")
      }
    } else {
      if (n_distinct(sub$AMF) > 1 & n_distinct(sub$Pathogen) > 1) {
        m <- lm(Biomass ~ AMF * Pathogen, data = sub)
        em <- emmeans(m, ~ AMF * Pathogen)
        cl <- as.data.frame(cld(em, Letters = letters, type = "response"))
      } else {
        cl <- expand.grid(
          AMF = unique(sub$AMF),
          Pathogen = unique(sub$Pathogen),
          .group = "a"
        )
      }
    }
    
    cl$Timepoint <- timepoint_val
    return(cl)
  }) %>%
    rename(Signif = .group) %>%
    mutate(Timepoint = factor(Timepoint, levels = levels(df_o$Timepoint), ordered = TRUE)) %>%
    left_join(
      df_o %>% 
        group_by(Timepoint, AMF, FillGroup) %>%
        summarise(y_pos = max(Biomass, na.rm = TRUE) * CAP * LABEL, .groups = "drop") %>%
        mutate(Pathogen = case_when(
          FillGroup == "Baseline" ~ "Baseline",
          FillGroup == "Absent" ~ "Absent",
          FillGroup == "Present" ~ "Present"
        )),
      by = c("Timepoint", "AMF", "Pathogen")
    )
}

# ----------------------- 7) Plotting layers -------------------------
add_layers <- function(dodge_w = 0.80, violin_w = 0.58) {
  list(
    geom_violin(aes(group = interaction(AMF, Pathogen)), 
                position = position_dodge(width = dodge_w),
                width = violin_w, alpha = 0.19, colour = "black",
                trim = TRUE, scale = "width", adjust = 1.1, linewidth = 0.46),
    
    geom_boxplot(aes(group = interaction(AMF, Pathogen)), 
                 width = 0.31, position = position_dodge(dodge_w),
                 colour = "black", alpha = 0.75, linewidth = 0.7,
                 outlier.shape = NA),
    
    geom_jitter(aes(shape = FillGroup, group = interaction(AMF, Pathogen)),
                position = position_jitterdodge(jitter.width = 0.09, dodge.width = dodge_w),
                size = 1.4, colour = "black", alpha = 0.43, stroke = 0.18,
                show.legend = FALSE),
    
    stat_summary(aes(group = Pathogen), fun = mean, geom = "point",
                 shape = 23, size = 2.2, stroke = 0.38,
                 fill = "white", colour = "black",
                 position = position_dodge(dodge_w), na.rm = TRUE,
                 show.legend = FALSE)
  )
}

# ----------------------- 8) Plotting functions ----------------------
make_total_singleframe <- function() {
  y_max <- max(bio$total, na.rm = TRUE) * CAP
  ggplot(bio, aes(AMF, total, fill = FillGroup)) +
    add_layers(0.80, 0.58) +
    geom_text(data = cld_total, aes(AMF, y_pos, label = Signif, group = Pathogen),
              inherit.aes = FALSE,
              position = position_dodge2(width = 0.80, preserve = "single"),
              vjust = 0.15, size = 7, fontface = "bold", family = "Times") +
    # FIXED: Ensure proper facet ordering
    facet_wrap(~factor(Timepoint, levels = levels(bio$Timepoint), labels = tp_labels[levels(bio$Timepoint)]), 
               nrow = 1) +
    xguide_single_line +
    scale_fill_manual(values = fill_vals, breaks = c("Absent", "Present"), 
                      name = "Pathogen", guide = guide_legend(override.aes = list(alpha = 1, size = 4))) +
    scale_shape_manual(values = shape_vals, name = "FillGroup") +
    scale_y_continuous(limits = c(0, y_max), expand = expansion(mult = c(0.04, 0.22)),
                       breaks = pretty_breaks(6)) +
    labs(
      title = "",
      x = "", y = "Total Biomass (g)",
      caption = ""
    ) + 
    theme_pubr(base_size = 13, base_family = "Times", border = TRUE) +
    theme(
      axis.text.x        = element_text(angle = 0, hjust = 0.5, size = 18, family = "Times"),
      axis.text.y        = element_text(size = 20, family = "Times"),
      axis.title         = element_text(size = 22, family = "Times", margin = margin(r = 8)),
      strip.text         = element_text(size = 20, family = "Times", face = "bold"),
      legend.position    = "bottom",
      legend.title       = element_text(face = "bold", family = "Times", size = 22),
      legend.text        = element_text(size = 22, family = "Times"),
      panel.grid.major.y = element_line(colour = "#EEEEEE", linetype = "dotted"),
      panel.grid.major.x = element_blank(),
      plot.margin        = margin(t = 10, r = 12, b = 8, l = 8), 
    )
}

make_organ_singleframe <- function(org) {
  df_o <- bio %>%
    pivot_longer(c(Root, Leaf, Shoot, Panicle), names_to = "Organ", values_to = "Biomass") %>%
    filter(Organ == org) %>%
    mutate(Timepoint = factor(Timepoint, levels = levels(bio$Timepoint), ordered = TRUE))
  
  ycap <- max(df_o$Biomass, na.rm = TRUE) * CAP
  cld_o <- make_cld_organ(df_o)
  
  ggplot(df_o, aes(AMF, Biomass, fill = FillGroup)) +
    add_layers(0.80, 0.58) +
    geom_text(data = cld_o, aes(AMF, y_pos, label = Signif, group = Pathogen),
              inherit.aes = FALSE,
              position = position_dodge2(width = 0.80, preserve = "single"),
              vjust = 0.15, size = 7, fontface = "bold", family = "Times") +
    facet_wrap(~factor(Timepoint, levels = levels(bio$Timepoint), labels = tp_labels[levels(bio$Timepoint)]), 
               nrow = 1) +
    xguide_single_line +
    scale_fill_manual(values = fill_vals, breaks = c("Absent", "Present"), 
                      name = "Pathogen", guide = guide_legend(override.aes = list(alpha = 1, size = 4))) +
    scale_shape_manual(values = shape_vals, name = "FillGroup") +
    scale_y_continuous(limits = c(0, ycap), expand = expansion(mult = c(0.04, 0.22)),
                       breaks = pretty_breaks(6)) +
    labs(
      title = NULL,
      x = "", y = paste0(org, " Biomass (g)"),
      caption = ""
    ) + 
    theme_pubr(base_size = 13, base_family = "Times", border = TRUE) +
    theme(
      axis.text.x        = element_text(angle = 0, hjust = 0.5, size = 18, family = "Times"),
      axis.text.y        = element_text(size = 20, family = "Times"),
      axis.title         = element_text(size = 22, family = "Times", margin = margin(r = 8)),
      strip.text         = element_text(size = 20, family = "Times", face = "bold"),
      legend.position    = "bottom",
      legend.title       = element_text(face = "bold", family = "Times", size = 22),
      legend.text        = element_text(size = 22, family = "Times"),
      panel.grid.major.y = element_line(colour = "#EEEEEE", linetype = "dotted"),
      panel.grid.major.x = element_blank(),
      plot.margin        = margin(t = 10, r = 12, b = 8, l = 8)
    )
}

make_ratio_singleframe <- function() {
  ratio_df <- bio %>%
    transmute(AMF, Pathogen, Timepoint, FillGroup, R_S = Root / Shoot) %>%
    filter(is.finite(R_S)) %>%
    mutate(Timepoint = factor(Timepoint, levels = levels(bio$Timepoint), ordered = TRUE))
  
  rc <- map_dfr(levels(ratio_df$Timepoint), function(timepoint_val) {
    sub <- ratio_df %>% filter(Timepoint == timepoint_val)
    
    if (timepoint_val == "Before Pathogen") {
      if (n_distinct(sub$AMF) > 1) {
        m <- lm(R_S ~ AMF, data = sub)
        em <- emmeans(m, ~ AMF)
        cl <- as.data.frame(cld(em, Letters = letters, type = "response"))
        cl$Pathogen <- "Baseline"
      } else {
        cl <- data.frame(AMF = unique(sub$AMF), .group = "a", Pathogen = "Baseline")
      }
    } else {
      if (n_distinct(sub$AMF) > 1 & n_distinct(sub$Pathogen) > 1) {
        m <- lm(R_S ~ AMF * Pathogen, data = sub)
        em <- emmeans(m, ~ AMF * Pathogen)
        cl <- as.data.frame(cld(em, Letters = letters, type = "response"))
      } else {
        cl <- expand.grid(
          AMF = unique(sub$AMF),
          Pathogen = unique(sub$Pathogen),
          .group = "a"
        )
      }
    }
    
    cl$Timepoint <- timepoint_val
    return(cl)
  }) %>%
    rename(Signif = .group) %>%
    mutate(Timepoint = factor(Timepoint, levels = levels(ratio_df$Timepoint), ordered = TRUE)) %>%
    left_join(
      ratio_df %>% 
        group_by(Timepoint, AMF, FillGroup) %>%
        summarise(y_pos = max(R_S, na.rm = TRUE) * CAP * LABEL, .groups = "drop") %>%
        mutate(Pathogen = case_when(
          FillGroup == "Baseline" ~ "Baseline",
          FillGroup == "Absent" ~ "Absent",
          FillGroup == "Present" ~ "Present"
        )),
      by = c("Timepoint", "AMF", "Pathogen")
    )
  
  ycap_rs <- max(ratio_df$R_S, na.rm = TRUE) * CAP
  
  ggplot(ratio_df, aes(AMF, R_S, fill = FillGroup)) +
    add_layers(0.80, 0.58) +
    geom_text(data = rc, aes(AMF, y_pos, label = Signif, group = Pathogen),
              inherit.aes = FALSE,
              position = position_dodge2(width = 0.80, preserve = "single"),
              vjust = 0.15, size = 7, fontface = "bold", family = "Times") +
    facet_wrap(~factor(Timepoint, levels = levels(bio$Timepoint), labels = tp_labels[levels(bio$Timepoint)]), 
               nrow = 1) +
    xguide_single_line +
    scale_fill_manual(values = fill_vals, breaks = c("Absent", "Present"), 
                      name = "Pathogen", guide = guide_legend(override.aes = list(alpha = 1, size = 4))) +
    scale_shape_manual(values = shape_vals, name = "FillGroup") +
    scale_y_continuous(limits = c(0, ycap_rs), expand = expansion(mult = c(0.04, 0.22)),
                       labels = label_number(accuracy = 0.1)) +
    labs(
      title = "",
      x = "", y = "Root:Shoot ratio",
      caption = ""
    ) + 
    theme_pubr(base_size = 13, base_family = "Times", border = TRUE) +
    theme(
      axis.text.x        = element_text(angle = 0, hjust = 0.5, size = 18, family = "Times"),
      axis.text.y        = element_text(size = 20, family = "Times"),
      axis.title         = element_text(size = 22, family = "Times", margin = margin(r = 8)),
      strip.text         = element_text(size = 20, family = "Times", face = "bold"),
      legend.position    = "bottom",
      legend.title       = element_text(face = "bold", family = "Times", size = 22),
      legend.text        = element_text(size = 22, family = "Times"),
      panel.grid.major.y = element_line(colour = "#EEEEEE", linetype = "dotted"),
      panel.grid.major.x = element_blank(),
      plot.margin        = margin(t = 10, r = 12, b = 8, l = 8)
    )
}

# ----------------------- 9) Build figures -----------------------
p_total_sf   <- make_total_singleframe()
p_root_sf    <- make_organ_singleframe("Root")
p_leaf_sf    <- make_organ_singleframe("Leaf")
p_shoot_sf   <- make_organ_singleframe("Shoot")
p_panicle_sf <- make_organ_singleframe("Panicle")
p_rs_sf      <- make_ratio_singleframe()

print(p_total_sf); print(p_panicle_sf); print(p_root_sf); print(p_shoot_sf); print(p_rs_sf)

# ----------------------- 10) HD exports ---------
save_hd <- function(plot, filename) {
  if (requireNamespace("ragg", quietly = TRUE)) {
    ggsave(filename, plot = plot, device = ragg::agg_png,
           width = 2400, height = 1080, units = "px", dpi = 320, bg = "white")
  } else {
    ggsave(filename, plot = plot, width = 12, height = 6.2, dpi = 400, bg = "white")
  }
}
# show it
print(p_leaf_sf)

# export it
save_hd(p_leaf_sf, "leaf_biomass_with_baseline_HD.png")


save_hd(p_total_sf,   "total_biomass_with_baseline_HD.png")
save_hd(p_panicle_sf, "panicle_biomass_with_baseline_HD.png")
save_hd(p_root_sf,    "root_biomass_with_baseline_HD.png")
save_hd(p_shoot_sf,   "shoot_biomass_with_baseline_HD.png")
save_hd(p_rs_sf,      "root_shoot_ratio_with_baseline_HD.png")
