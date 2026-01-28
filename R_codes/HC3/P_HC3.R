# =============================================================================
# Foliar Phosphorus (ppm) — SAME stats/calculations as your script
# ONLY change: add HC3-robust vcov for POST-inoculation timepoints (1 & 2 WPI)
# Everything else unchanged.
# =============================================================================

rm(list = ls())
suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(ggplot2)
  library(ggpubr)
  library(scales)
  library(emmeans)
  library(multcomp)
  library(car)
  
  # >>> NEW: HC3 robust covariance
  if (!requireNamespace("sandwich", quietly = TRUE)) {
    stop("Package 'sandwich' is required for HC3. Install it with install.packages('sandwich').")
  }
})
options(contrasts = c("contr.sum","contr.poly"))

# ------------------------ 0) USER SETTINGS -----------------------------------
XRF_FILE <- "XRF_data.xlsx"   # or "XRF_data.csv"
SHEET    <- 1                 # used only if Excel

wanted_levels <- c("Before Pathogen","1 week after","2 week after")
time_labels   <- c("Before Pathogen" = "Before inoculation",
                   "1 week after"    = "1 WPI",
                   "2 week after"    = "2 WPI")

DODGE_W <- 0.80

# Colours by Pathogen (unchanged)
fill_vals  <- c(Absent = "ivory2", Present = "violetred1")

BASE_FAMILY <- "Times"  # change to "serif" if Windows font warnings

# ------------------------ helper: robust column detection ---------------------
pick_first <- function(nms, candidates) {
  hit <- candidates[candidates %in% nms]
  if (length(hit) == 0) NA_character_ else hit[1]
}

find_p_col <- function(nms) {
  hit <- nms[
    grepl("^P\\s*\\(ppm\\)$", nms) |
      grepl("^P\\s{1,}\\(ppm\\)$", nms) |
      (grepl("^P\\b", nms) & grepl("ppm", nms, ignore.case = TRUE))
  ]
  if (length(hit) == 0) NA_character_ else hit[1]
}

standardize_timepoint <- function(tp) {
  tp <- trimws(tp)
  dplyr::recode(tp,
                "Before pathogen" = "Before Pathogen",
                "Before Pathogen inoculation" = "Before Pathogen",
                "1 week" = "1 week after",
                "1 week post" = "1 week after",
                "1 week post-inoculation" = "1 week after",
                "1 weeks after" = "1 week after",
                "2 week" = "2 week after",
                "2 weeks after" = "2 week after",
                "2 week post" = "2 week after",
                "2 weeks post-inoculation" = "2 week after",
                .default = tp
  )
}

# ------------------------ 1) READ + TIDY -------------------------------------
stopifnot(file.exists(XRF_FILE))

xrf_raw <- if (grepl("\\.csv$", XRF_FILE, ignore.case = TRUE)) {
  readr::read_csv(XRF_FILE, show_col_types = FALSE)
} else {
  readxl::read_excel(XRF_FILE, sheet = SHEET)
}

names(xrf_raw) <- trimws(names(xrf_raw))
xrf_raw[] <- lapply(xrf_raw, function(x) if (is.character(x)) trimws(x) else x)

nms <- names(xrf_raw)

col_amf  <- pick_first(nms, c("AMF","AMF_treatment","Mycorrhiza","Mycorrhizal"))
col_tp   <- pick_first(nms, c("Timepoint","Time_point","Time"))
col_path <- pick_first(nms, c("Macrophomina","Pathogen","Inoculation","Disease"))
col_pid  <- pick_first(nms, c("Plant_ID","PlantID","ID","Plant"))
col_p    <- find_p_col(nms)

if (is.na(col_amf) || is.na(col_tp) || is.na(col_path) || is.na(col_p)) {
  stop(
    "Could not detect required columns.\n",
    "Detected:\n",
    "  AMF        = ", col_amf, "\n",
    "  Timepoint  = ", col_tp, "\n",
    "  Pathogen   = ", col_path, "\n",
    "  P column   = ", col_p, "\n\n",
    "Your file must have AMF, Timepoint, Macrophomina/Pathogen, and P(ppm)."
  )
}

df <- xrf_raw %>%
  transmute(
    Plant_ID = if (!is.na(col_pid)) .data[[col_pid]] else row_number(),
    AMF_raw  = .data[[col_amf]],
    Time_raw = .data[[col_tp]],
    Path_raw = .data[[col_path]],
    P_ppm    = as.numeric(.data[[col_p]])
  ) %>%
  filter(!as.character(Plant_ID) %in% c("67","68")) %>%   # drop 67 & 68
  mutate(
    Timepoint = standardize_timepoint(as.character(Time_raw)),
    Treatment = dplyr::recode(
      as.character(AMF_raw),
      "No AMF"      = "No AM Fungi",
      "No AM Fungi" = "No AM Fungi",
      "AM_1"        = "Community I",
      "AM_2"        = "Community II",
      "Community I" = "Community I",
      "Community II"= "Community II",
      .default      = as.character(AMF_raw)
    ),
    Pathogen = dplyr::recode(
      as.character(Path_raw),
      "Absent"  = "Absent",
      "Present" = "Present",
      .default  = as.character(Path_raw)
    )
  ) %>%
  filter(Timepoint %in% wanted_levels) %>%
  mutate(
    Treatment = factor(Treatment, levels = c("No AM Fungi","Community I","Community II")),
    Pathogen  = factor(Pathogen, levels = c("Absent","Present")),
    Timepoint = factor(Timepoint, levels = wanted_levels)
  ) %>%
  rename(Y = P_ppm) %>%
  filter(is.finite(Y))

# ------------------------ 2) Type III ANOVA + CLDs ----------------------------
# ONLY CHANGE INSIDE: add HC3 for post-inoculation models
run_type3_and_cld <- function(formula, data, specs, labels, use_hc3 = FALSE) {
  m  <- lm(formula, data = data)
  
  # Type III ANOVA print (unchanged)
  print(car::Anova(m, type = 3))
  
  # EMMs + CLD (HC3 only when use_hc3 = TRUE)
  if (use_hc3) {
    V  <- sandwich::vcovHC(m, type = "HC3")
    em <- emmeans::emmeans(m, specs, vcov. = V)
  } else {
    em <- emmeans::emmeans(m, specs)
  }
  
  cl <- multcomp::cld(
    em,
    adjust  = "tukey",
    Letters = letters
  )
  
  as.data.frame(cl) %>%
    dplyr::rename(Signif = .group) %>%
    dplyr::mutate(!!!labels)
}

# Before Pathogen (only Absent) — keep standard (no HC3)
base_df <- df %>% filter(Timepoint == "Before Pathogen")
cld0 <- run_type3_and_cld(
  Y ~ Treatment, base_df,
  specs  = ~ Treatment,
  labels = list(Pathogen = "Absent", Timepoint = "Before Pathogen"),
  use_hc3 = FALSE
)

# Post timepoints: Treatment * Pathogen — HC3 ON
post_levels <- setdiff(levels(df$Timepoint), "Before Pathogen")
cld_post <- purrr::map_dfr(post_levels, function(tp) {
  dd <- df %>% filter(Timepoint == tp)
  run_type3_and_cld(
    Y ~ Treatment * Pathogen, dd,
    specs  = ~ Treatment * Pathogen,
    labels = list(Timepoint = tp),
    use_hc3 = TRUE
  )
})

cld_all <- dplyr::bind_rows(cld0, cld_post)

# ------------------------ 3) Mean ± SE (for plot only) ------------------------
sum_df <- df %>%
  group_by(Timepoint, Treatment, Pathogen) %>%
  summarise(
    n      = dplyr::n(),
    mean_Y = mean(Y, na.rm = TRUE),
    se_Y   = ifelse(n > 1, sd(Y, na.rm = TRUE) / sqrt(n), 0),
    .groups = "drop"
  )

tp_offset <- df %>%
  group_by(Timepoint) %>%
  summarise(rng = max(Y, na.rm = TRUE) - min(Y, na.rm = TRUE), .groups = "drop") %>%
  mutate(offset = pmax(25, 0.06 * rng))

cld_plot_df <- cld_all %>%
  mutate(Signif = gsub("\\s+", "", Signif)) %>%
  left_join(sum_df, by = c("Timepoint","Treatment","Pathogen")) %>%
  left_join(tp_offset, by = "Timepoint") %>%
  mutate(y_pos = mean_Y + se_Y + offset)

y_lo <- 0
y_hi <- max(df$Y, na.rm = TRUE) + max(tp_offset$offset, na.rm = TRUE) * 2

# ------------------------ 4) Plot style settings ------------------------------
xguide_single_line <- scale_x_discrete(guide = guide_axis(n.dodge = 1))

# ------------------------ 5) PLOT (same data/layers; SHANNON-like styling) ---
set.seed(1)
p <- ggplot(df, aes(x = Treatment, y = Y)) +
  
  geom_point(
    aes(fill = Pathogen, group = interaction(Treatment, Pathogen)),
    position = position_jitterdodge(jitter.width = 0.10, dodge.width = DODGE_W),
    shape = 21, size = 2, alpha = 0.45,
    colour = "black", stroke = 0.00,
    show.legend = FALSE
  ) +
  
  geom_errorbar(
    data = sum_df,
    inherit.aes = FALSE,
    aes(
      x = Treatment,
      ymin = mean_Y - se_Y,
      ymax = mean_Y + se_Y,
      group = interaction(Treatment, Pathogen)
    ),
    position = position_dodge(width = DODGE_W),
    width = 0.20, linewidth = 0.7,
    colour = "black"
  ) +
  
  geom_point(
    data = sum_df,
    inherit.aes = FALSE,
    aes(
      x = Treatment, y = mean_Y,
      fill = Pathogen,
      group = interaction(Treatment, Pathogen)
    ),
    position = position_dodge(width = DODGE_W),
    shape = 21,
    size = 3.2, colour = "black", stroke = 0.7
  ) +
  
  geom_text(
    data = cld_plot_df,
    inherit.aes = FALSE,
    aes(
      x = Treatment, y = y_pos + 10, label = Signif,
      group = interaction(Treatment, Pathogen)
    ),
    position = position_dodge2(width = DODGE_W, preserve = "single"),
    vjust = 0.1, size = 4.5, color = "gray22",
    fontface = "bold", family = BASE_FAMILY
  ) +
  
  facet_wrap(
    ~ factor(Timepoint,
             levels = wanted_levels,
             labels = time_labels[wanted_levels]),
    nrow = 1, scales = "fixed"
  ) +
  xguide_single_line +
  
  scale_fill_manual(
    values = fill_vals,
    breaks = c("Absent","Present"),
    labels = c("No pathogen", "With pathogen"),
    name   = NULL
  ) +
  
  coord_cartesian(ylim = c(y_lo, y_hi)) +
  scale_y_continuous(
    breaks = pretty_breaks(6),
    expand = expansion(mult = c(0.05, 0.22))
  ) +
  
  labs(x = NULL, y = expression(Phosphorus~"(ppm)")) +
  
  theme_minimal(base_size = 13, base_family = BASE_FAMILY) +
  theme(
    legend.position  = "none",
    legend.direction = "horizontal",
    legend.title     = element_blank(),
    legend.text      = element_text(size = 15, family = BASE_FAMILY),
    
    axis.text.x      = element_text(angle = 40, hjust = 1, vjust = 1,
                                    size = 14, family = BASE_FAMILY),
    axis.text.y      = element_text(size = 14, family = BASE_FAMILY, color = "gray22"),
    axis.title.y     = element_text(size = 15, family = BASE_FAMILY,
                                    margin = margin(r = 8)),
    
    strip.background = element_rect(fill = "grey90", colour = NA),
    strip.text       = element_text(size = 14, family = BASE_FAMILY, face = "bold"),
    
    panel.grid.major.y = element_line(colour = "#DDDDDD", linetype = "solid"),
    panel.grid.major.x = element_line(colour = "#DDDDDD", linetype = "solid"),
    panel.grid.minor   = element_blank(),
    
    panel.spacing.x  = unit(0.9, "lines"),
    plot.margin      = margin(t = 8, r = 14, b = 6, l = 6)
  )

print(p)

# ggsave("Foliar_P_ppm_points_SE_ShannonStyle.png", p,
#        width = 12, height = 6.2, dpi = 400, bg = "white")
