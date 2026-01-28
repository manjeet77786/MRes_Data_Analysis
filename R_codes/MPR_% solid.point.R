###############################################################################
# Mycorrhizal Phosphorus Response (MPR) — foliar P from XRF_data
# KEEP EVERYTHING (stats/calculations/CLD logic) EXACTLY SAME
# ONLY change: PLOT STYLE to match your LESION code style (theme_minimal, grey strip bg,
#              bold strip text, x text angle 45, no legend, clean grid, no heavy borders)
###############################################################################

rm(list = ls())
suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(ggtext)
  library(ggpubr)
  library(car)
  library(emmeans)
  library(multcomp)
  library(scales)
})

options(contrasts = c("contr.sum","contr.poly"))
CAP <- 1.30  # headroom for y-axis

# ======================= 0) FILE & LEVEL SETTINGS ============================
XRF_FILE <- "XRF_data.xlsx"   # change to "XRF_data.csv" if needed

wanted_levels <- c("Before Pathogen","1 week after","2 week after")
time_labels   <- c(
  "Before Pathogen" = "Before inoculation",
  "1 week after"    = "1 WPI",
  "2 week after"    = "2 WPI"
)

drop_plants <- c("67","68")

# ======================= 1) READ & TIDY XRF DATA =============================
xrf_raw <- readxl::read_excel(XRF_FILE)

names(xrf_raw) <- trimws(names(xrf_raw))
xrf_raw[] <- lapply(xrf_raw, function(x) if (is.character(x)) trimws(x) else x)

mpr_df_all <- xrf_raw %>%
  rename(
    Pathogen  = Macrophomina,
    P_ppm     = `P   (ppm)`   # note: spaces in your header
  ) %>%
  filter(!as.character(Plant_ID) %in% drop_plants) %>%
  filter(Timepoint %in% wanted_levels) %>%
  mutate(
    Treatment = dplyr::recode(
      AMF,
      "No AMF"       = "No AM Fungi",
      "AM_1"         = "Community I",
      "AM_2"         = "Community II",
      "No AM Fungi"  = "No AM Fungi",
      "Community I"  = "Community I",
      "Community II" = "Community II",
      .default       = AMF
    ),
    Pathogen  = factor(Pathogen, levels = c("Absent","Present")),
    Treatment = factor(Treatment, levels = c("No AM Fungi","Community I","Community II")),
    Timepoint = factor(Timepoint, levels = wanted_levels, ordered = TRUE)
  )

# ======================= 2) MPR calculation ==================================
df_mpr <- mpr_df_all %>%
  group_by(Timepoint, Pathogen) %>%
  mutate(
    mean_P_NoAM = mean(P_ppm[Treatment == "No AM Fungi"], na.rm = TRUE),
    MPR         = (P_ppm - mean_P_NoAM) / mean_P_NoAM * 100
  ) %>%
  ungroup()

cat("Head of MPR (mycorrhizal only):\n")
print(
  df_mpr %>%
    filter(Treatment != "No AM Fungi") %>%
    dplyr::select(Plant_ID, Treatment, Timepoint, Pathogen, P_ppm, MPR) %>%
    head()
)

mpr_df <- df_mpr %>% filter(Treatment != "No AM Fungi")

# ======================= 3) Linear model (post-inoculation) ==================
mpr_post <- mpr_df %>% filter(Timepoint != "Before Pathogen")
mod_mpr  <- lm(MPR ~ Treatment * Pathogen * Timepoint, data = mpr_post)

cat("\nType-III ANOVA for MPR (post-inoculation, mycorrhizal plants):\n")
print(car::Anova(mod_mpr, type = 3))

# ======================= 4) CLD letters by Timepoint =========================
make_cld_mpr <- function(dat) {
  tp_levels <- levels(dat$Timepoint)
  
  purrr::map_dfr(tp_levels, function(tp) {
    sub <- dat %>% filter(Timepoint == tp)
    
    if (tp == "Before Pathogen") {
      if (dplyr::n_distinct(sub$Treatment) > 1) {
        m  <- lm(MPR ~ Treatment, data = sub)
        em <- emmeans(m, ~ Treatment)
        cl <- as.data.frame(multcomp::cld(em, Letters = letters))
        cl$Pathogen <- "Absent"
      } else {
        cl <- data.frame(
          Treatment = unique(sub$Treatment),
          .group    = "a",
          Pathogen  = "Absent"
        )
      }
    } else {
      if (dplyr::n_distinct(sub$Treatment) > 1 &&
          dplyr::n_distinct(sub$Pathogen)  > 1) {
        m  <- lm(MPR ~ Treatment * Pathogen, data = sub)
        em <- emmeans(m, ~ Treatment * Pathogen)
        cl <- as.data.frame(multcomp::cld(em, Letters = letters))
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
    dplyr::rename(Signif = .group)
}

cld_mpr_raw <- make_cld_mpr(mpr_df)

# ======================= 5) Mean ± SE for error bars =========================
mpr_summary <- mpr_df %>%
  group_by(Timepoint, Treatment, Pathogen) %>%
  summarise(
    mean_MPR = mean(MPR, na.rm = TRUE),
    se_MPR   = sd(MPR,  na.rm = TRUE) / sqrt(dplyr::n()),
    .groups  = "drop"
  )

cld_mpr <- cld_mpr_raw %>%
  left_join(mpr_summary, by = c("Timepoint", "Treatment", "Pathogen")) %>%
  mutate(y_pos = mean_MPR + se_MPR + 5)

# ======================= 6) Plot settings (UNCHANGED mappings) ===============
fill_vals  <- c(Absent = "#FFE5B4", Present = "#F02400")
shape_vals <- c(Absent = 21,       Present = 21)

xguide_single_line <- scale_x_discrete(guide = guide_axis(n.dodge = 1))

# ======================= 7) Final MPR figure (STYLE = lesion code) ===========
make_mpr_points <- function() {
  dodge_w <- 0.80
  y_min   <- min(mpr_df$MPR, na.rm = TRUE)
  y_max   <- max(mpr_df$MPR, na.rm = TRUE) * CAP
  
  ggplot() +
    # raw jittered points (COLOURED BY PATHOGEN) — keep same logic
    geom_point(
      data = mpr_df,
      aes(x = Treatment, y = MPR,
          colour = Pathogen,
          group = interaction(Treatment, Pathogen)),
      position = position_jitterdodge(
        jitter.width = 0.10, dodge.width = dodge_w
      ),
      size = 2.0, alpha = 0.45, stroke = 0,
      show.legend = FALSE
    ) +
    # mean ± SE error bars
    geom_errorbar(
      data = mpr_summary,
      aes(x = Treatment,
          ymin = mean_MPR - se_MPR,
          ymax = mean_MPR + se_MPR,
          group = interaction(Treatment, Pathogen)),
      position = position_dodge(width = dodge_w),
      width = 0.20, linewidth = 0.85,
      colour = "black"
    ) +
    # solid mean points
    geom_point(
      data = mpr_summary,
      aes(x = Treatment, y = mean_MPR,
          fill = Pathogen,
          shape = Pathogen,
          group = interaction(Treatment, Pathogen)),
      position = position_dodge(width = dodge_w),
      size = 4.0, colour = "black", stroke = 0.9,
      show.legend = FALSE
    ) +
    # CLD letters
    geom_text(
      data = cld_mpr,
      aes(x = Treatment, y = y_pos + 10, label = Signif,
          group = interaction(Treatment, Pathogen)),
      position = position_dodge2(width = dodge_w, preserve = "single"),
      vjust = 0.1, size = 5, color = "gray30",
      fontface = "bold", family = "Times"
    ) +
    facet_wrap(
      ~ factor(Timepoint,
               levels = wanted_levels,
               labels = time_labels[wanted_levels]),
      nrow = 1
    ) +
    xguide_single_line +
    scale_colour_manual(values = fill_vals, guide = "none") +
    scale_fill_manual(
      values = fill_vals,
      breaks = c("Absent", "Present"),
      labels = c("No pathogen", "With pathogen"),
      name   = NULL
    ) +
    scale_shape_manual(
      values = shape_vals,
      breaks = c("Absent", "Present"),
      labels = c("No pathogen", "With pathogen"),
      name   = NULL
    ) +
    scale_y_continuous(
      limits = c(y_min * 1.05, y_max),
      breaks = pretty_breaks(6),
      expand = expansion(mult = c(0.05, 0.22)),
      name   = "Mycorrhizal phosphorus response (%)"
    ) +
    geom_hline(
      yintercept = 0, linetype = "dashed",
      colour = "grey40", linewidth = 0.7, alpha = 0.3
    ) +
    labs(x = NULL, title = NULL, subtitle = NULL) +
    coord_cartesian(clip = "off") +
    # ===== STYLE MATCHES LESION CODE =====
  theme_minimal(base_size = 13) +
    theme(
      legend.position = "none",
      
      axis.text.x  = element_text(angle = 45, hjust = 1, vjust = 1, family = "Times"),
      axis.text.y  = element_text(family = "Times", color = "gray22"),
      axis.title.y = element_markdown(family = "Times"),
      
      strip.background = element_rect(fill = "grey90", colour = NA),
      strip.text       = element_text(face = "bold", family = "Times"),
      
      panel.grid.major.y = element_line(colour = "#DDDDDD"),
      panel.grid.major.x = element_line(colour = "#DDDDDD"),
      panel.grid.minor   = element_blank(),
      plot.margin        = margin(t = 10, r = 10, b = 10, l = 10)
    )
}

p_mpr_points <- make_mpr_points()
print(p_mpr_points)

# Optional save:
# ggsave("MPR_points_SE_lesionStyle.png", p_mpr_points,
#        width = 12, height = 6.2, dpi = 400, bg = "white")
