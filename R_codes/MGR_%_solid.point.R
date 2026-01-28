###############################################################################
# Mycorrhizal Growth Response (MGR) — total biomass from Biomass data.xlsx
# PER-TIMEPOINT INFERENCE (post-inoculation): 1 WPI and 2 WPI separately
#
# Key change vs your previous script:
#   - Instead of one global post model (AMF*Pathogen*Timepoint),
#     we fit per-timepoint models: MGR ~ AMF * Pathogen
#   - We print Type-III ANOVA + (optionally) HC3 robust Type-III
#   - We print SIMPLE EFFECTS that reviewers expect when interaction matters:
#       * Pathogen within each AMF community (Present vs Absent)
#       * AMF within each Pathogen level (CII vs CI)
#
# Everything else: data import/cleaning, MGR calculation, CLD letters, plot theme
# kept aligned with your script.
###############################################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(car)
  library(emmeans)
  library(multcomp)
  library(ggtext)
  library(ggpubr)
  library(scales)
})

options(contrasts = c("contr.sum", "contr.poly"))

# ======================= USER SETTINGS =======================================
BIO_FILE <- "Biomass data.xlsx"   # must be in your working directory
drop_plants <- c("67","68")

# Set TRUE if you want HC3 robust Type-III inference (recommended if heteroskedastic)
USE_HC3 <- TRUE

# Plot headroom
CAP <- 1.30

# ======================= 1) READ BIOMASS DATA ================================
bio_raw <- readxl::read_excel(BIO_FILE)
names(bio_raw) <- trimws(colnames(bio_raw))
bio_raw[] <- lapply(bio_raw, function(x) if (is.character(x)) trimws(x) else x)

# ======================= 2) TIDY + MGR CALCULATION ===========================
bio <- bio_raw %>%
  rename(
    Pathogen = Macrophomina,
    Root     = `Root (g)`,
    Leaf     = `Leaf (g)`,
    Shoot    = `Shoot (g)`,
    Panicle  = `Panicle (g)`
  ) %>%
  filter(!as.character(Plant_ID) %in% drop_plants) %>%
  filter(Timepoint %in% c("Before Pathogen", "1 week after", "2 week after")) %>%
  mutate(
    Pathogen  = factor(Pathogen, levels = c("Absent", "Present")),
    AMF       = factor(
      AMF,
      levels = c("No AMF", "AM_1", "AM_2"),
      labels = c("No AM Fungi", "Community I", "Community II")
    ),
    Timepoint = factor(
      Timepoint,
      levels  = c("Before Pathogen", "1 week after", "2 week after"),
      ordered = TRUE
    ),
    total     = Root + Leaf + Shoot + Panicle
  ) %>%
  arrange(Timepoint, AMF, Pathogen) %>%
  group_by(Timepoint, Pathogen) %>%
  mutate(
    mean_total_NoAM = mean(total[AMF == "No AM Fungi"], na.rm = TRUE),
    MGR             = (total - mean_total_NoAM) / mean_total_NoAM * 100
  ) %>%
  ungroup()

cat("Head of MGR (mycorrhizal only):\n")
print(
  bio %>%
    filter(AMF != "No AM Fungi") %>%
    dplyr::select(Plant_ID, AMF, Timepoint, Pathogen, total, MGR) %>%
    head()
)

mgr_df <- bio %>% filter(AMF != "No AM Fungi")

# ======================= 3) PER-TIMEPOINT MODELS (POST ONLY) =================
run_timepoint_model <- function(tp, dat, use_hc3 = TRUE) {
  sub <- dat %>% filter(Timepoint == tp)
  
  cat("\n============================================================\n")
  cat("TIMEPOINT:", tp, "\n")
  cat("Model: MGR ~ AMF * Pathogen   (mycorrhizal plants only)\n")
  cat("============================================================\n")
  
  m <- lm(MGR ~ AMF * Pathogen, data = sub)
  
  # --- Type-III ANOVA (standard) ---
  cat("\nType-III ANOVA (standard):\n")
  print(car::Anova(m, type = 3))
  
  # --- Type-III ANOVA (HC3 robust), if available in your car version ---
  if (isTRUE(use_hc3)) {
    cat("\nType-III ANOVA (HC3 robust; if supported):\n")
    an_hc3 <- try(car::Anova(m, type = 3, white.adjust = "hc3"), silent = TRUE)
    if (inherits(an_hc3, "try-error")) {
      cat("  NOTE: car::Anova(..., white.adjust='hc3') not supported in your version.\n")
      cat("        Falling back to standard Type-III above.\n")
    } else {
      print(an_hc3)
    }
  }
  
  # --- EMMs and simple effects (what reviewers expect if interaction matters) ---
  em <- emmeans(m, ~ AMF * Pathogen)
  
  cat("\nEstimated marginal means (AMF * Pathogen):\n")
  print(em)
  
  # Pathogen effect within each AMF (Present vs Absent)
  cat("\nSimple effects: Pathogen within each AMF (Present - Absent):\n")
  print(contrast(em, method = "revpairwise", by = "AMF", adjust = "tukey"))
  
  # AMF effect within each Pathogen (Community II - Community I)
  cat("\nSimple effects: AMF within each Pathogen (Community II - Community I):\n")
  print(contrast(em, method = "revpairwise", by = "Pathogen", adjust = "tukey"))
  
  # Return model + emmeans for downstream (CLD etc.)
  list(model = m, emmeans = em, data = sub)
}

# Run for 1 and 2 WPI only
res_1w <- run_timepoint_model("1 week after", mgr_df, use_hc3 = USE_HC3)
res_2w <- run_timepoint_model("2 week after", mgr_df, use_hc3 = USE_HC3)

# Optional: before pathogen (usually no pathogen contrast available)
# If your "Before Pathogen" has only Absent, this will just test AMF.
if ("Before Pathogen" %in% levels(mgr_df$Timepoint)) {
  sub_pre <- mgr_df %>% filter(Timepoint == "Before Pathogen")
  if (nrow(sub_pre) > 0) {
    cat("\n============================================================\n")
    cat("TIMEPOINT: Before Pathogen\n")
    cat("Model: MGR ~ AMF   (Pathogen typically absent only)\n")
    cat("============================================================\n")
    m_pre <- lm(MGR ~ AMF, data = sub_pre)
    cat("\nType-III ANOVA (standard):\n")
    print(car::Anova(m_pre, type = 3))
  }
}

# ======================= 4) CLD LETTERS BY TIMEPOINT =========================
# (Same logic as your script: Before Pathogen uses AMF only; post uses AMF*Pathogen)
make_cld_mgr <- function(dat) {
  tp_levels <- levels(dat$Timepoint)
  
  purrr::map_dfr(tp_levels, function(tp) {
    sub <- dat %>% filter(Timepoint == tp)
    
    if (tp == "Before Pathogen") {
      if (dplyr::n_distinct(sub$AMF) > 1) {
        m  <- lm(MGR ~ AMF, data = sub)
        em <- emmeans(m, ~ AMF)
        cl <- as.data.frame(multcomp::cld(em, Letters = letters))
        cl$Pathogen <- "Absent"
      } else {
        cl <- data.frame(
          AMF      = unique(sub$AMF),
          .group   = "a",
          Pathogen = "Absent"
        )
      }
    } else {
      if (dplyr::n_distinct(sub$AMF) > 1 &&
          dplyr::n_distinct(sub$Pathogen) > 1) {
        m  <- lm(MGR ~ AMF * Pathogen, data = sub)
        em <- emmeans(m, ~ AMF * Pathogen)
        cl <- as.data.frame(multcomp::cld(em, Letters = letters))
      } else {
        cl <- expand.grid(
          AMF      = unique(sub$AMF),
          Pathogen = unique(sub$Pathogen),
          .group   = "a"
        )
      }
    }
    
    cl$Timepoint <- tp
    cl
  }) %>%
    dplyr::rename(Signif = .group)
}

cld_mgr_raw <- make_cld_mgr(mgr_df)

# ======================= 5) MEAN ± SE FOR ERROR BARS =========================
mgr_summary <- mgr_df %>%
  group_by(Timepoint, AMF, Pathogen) %>%
  summarise(
    mean_MGR = mean(MGR, na.rm = TRUE),
    se_MGR   = sd(MGR, na.rm = TRUE) / sqrt(dplyr::n()),
    .groups  = "drop"
  )

cld_mgr <- cld_mgr_raw %>%
  left_join(mgr_summary, by = c("Timepoint", "AMF", "Pathogen")) %>%
  mutate(y_pos = mean_MGR + se_MGR + 5)

# ======================= 6) PLOT (Shannon-like minimal style) =================
tp_labels <- c(
  "Before Pathogen" = "Before inoculation",
  "1 week after"    = "1 WPI",
  "2 week after"    = "2 WPI"
)

fill_vals  <- c(Absent = "#FFE5B4", Present = "#F02400")
shape_vals <- c(Absent = 21, Present = 21)

xguide_single_line <- scale_x_discrete(guide = guide_axis(n.dodge = 1))

make_mgr_points <- function() {
  dodge_w <- 0.80
  y_min   <- min(mgr_df$MGR, na.rm = TRUE)
  
  ggplot() +
    geom_point(
      data = mgr_df,
      aes(
        x = AMF, y = MGR,
        colour = Pathogen,
        group = interaction(AMF, Pathogen)
      ),
      position = position_jitterdodge(
        jitter.width = 0.10,
        dodge.width  = dodge_w
      ),
      size = 2, alpha = 0.45, stroke = 0,
      show.legend = FALSE
    ) +
    geom_errorbar(
      data = mgr_summary,
      aes(
        x = AMF,
        ymin = mean_MGR - se_MGR,
        ymax = mean_MGR + se_MGR,
        group = interaction(AMF, Pathogen)
      ),
      position = position_dodge(width = dodge_w),
      width = 0.20, linewidth = 0.7,
      colour = "black"
    ) +
    geom_point(
      data = mgr_summary,
      aes(
        x = AMF, y = mean_MGR,
        fill = Pathogen,
        shape = Pathogen,
        group = interaction(AMF, Pathogen)
      ),
      position = position_dodge(width = dodge_w),
      size = 3.2, colour = "black", stroke = 0.7
    ) +
    geom_text(
      data = cld_mgr,
      aes(
        x = AMF, y = y_pos + 10,
        label = Signif,
        group = interaction(AMF, Pathogen)
      ),
      position = position_dodge2(width = dodge_w, preserve = "single"),
      vjust = 0.1, size = 4.5, color = "black",
      fontface = "bold"
    ) +
    facet_wrap(
      ~ factor(Timepoint,
               levels = levels(bio$Timepoint),
               labels = tp_labels[levels(bio$Timepoint)]),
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
      limits = c(y_min * 1.05, 100),
      expand = expansion(mult = c(0.02, 0.18)),
      breaks = pretty_breaks(6)
    ) +
    geom_hline(
      yintercept = 0, linetype = "dashed",
      colour = "grey40", linewidth = 0.7, alpha = 0.3
    ) +
    labs(
      x = NULL,
      y = "Mycorrhizal growth response (%)"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      legend.position  = "none",
      axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1),
      strip.background = element_rect(fill = "grey90", colour = NA),
      strip.text       = element_text(face = "bold"),
      panel.grid.minor = element_blank(),
      plot.margin      = margin(t = 10, r = 10, b = 10, l = 10)
    ) +
    coord_cartesian(clip = "off")
}

p_mgr_points <- make_mgr_points()
print(p_mgr_points)

# ggsave("MGR_points_SE_per_timepoint_models.png", p_mgr_points,
#        width = 12, height = 6.2, dpi = 400, bg = "white")
