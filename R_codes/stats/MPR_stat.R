###############################################################################
# Mycorrhizal Phosphorus Response (MPR) — foliar P from XRF_data
# - MPR (%) = ((P_AMF − mean P_No AM Fungi) / mean P_No AM Fungi) × 100
#   calculated within each Timepoint × Pathogen combination.
# - Plot: raw points + mean ± SE error bars + solid mean points + CLD letters.
# - Added (like your MGR logic):
#     (A) Global POST-ONLY model: Pathogen + Time + Pathogen×Time (prints + label box)
#     (B) Yellow label box shows: Pathogen / Time / Pathogen×Time with stars OR ns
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
  "Before Pathogen" = "Before pathogen inoculation",
  "1 week after"    = "1 week post-inoculation",
  "2 week after"    = "2 weeks post-inoculation"
)

drop_plants <- c("67","68")

# ======================= helpers: stars + ns =================================
p_to_stars_ns <- function(p) {
  if (is.na(p)) return("ns")
  if (p < 0.001) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
}

get_p <- function(anova_obj, term) {
  tab <- as.data.frame(anova_obj)
  rn  <- rownames(tab)
  if (!term %in% rn) return(NA_real_)
  tab[term, "Pr(>F)"]
}

make_sig_label_ns <- function(named_pvals) {
  paste0(
    names(named_pvals), " ", vapply(named_pvals, p_to_stars_ns, character(1)),
    collapse = "\n"
  )
}

# ======================= 1) READ & TIDY XRF DATA =============================
xrf_raw <- readxl::read_excel(XRF_FILE)

names(xrf_raw) <- trimws(names(xrf_raw))
xrf_raw[] <- lapply(xrf_raw, function(x) if (is.character(x)) trimws(x) else x)

mpr_df_all <- xrf_raw %>%
  rename(
    Pathogen = Macrophomina,
    P_ppm    = `P   (ppm)`   # note: spaces in your header
  ) %>%
  filter(!as.character(Plant_ID) %in% drop_plants) %>%
  filter(Timepoint %in% wanted_levels) %>%
  mutate(
    Treatment = dplyr::recode(
      AMF,
      "No AMF"      = "No AM Fungi",
      "AM_1"        = "Community I",
      "AM_2"        = "Community II",
      "No AM Fungi" = "No AM Fungi",
      "Community I" = "Community I",
      "Community II"= "Community II",
      .default      = AMF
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

# IMPORTANT: Plot + stats use ONLY mycorrhizal plants (No AMF used only for baseline)
mpr_df <- df_mpr %>% filter(Treatment != "No AM Fungi") %>% droplevels()

# ======================= 3) GLOBAL Pathogen/Time tests (POST ONLY) ===========
# This answers: "is pathogen effect different at 1w vs 2w?"
mpr_post <- mpr_df %>% filter(Timepoint != "Before Pathogen") %>% droplevels()

# Model includes Treatment as an adjustment (so pathogen/time effects are averaged across communities)
mod_time <- lm(MPR ~ Treatment + Pathogen * Timepoint, data = mpr_post)

cat("\n==================== GLOBAL POST-ONLY MODEL (Pathogen, Time, Pathogen×Time) ====================\n")
anova_time <- car::Anova(mod_time, type = 3)
print(anova_time)

global_label <- make_sig_label_ns(c(
  "Pathogen"             = get_p(anova_time, "Pathogen"),
  "Time"                 = get_p(anova_time, "Timepoint"),
  "Pathogen × Time"      = get_p(anova_time, "Pathogen:Timepoint")
))

cat("\nGlobal (post-only) summary:\n", global_label, "\n", sep = "")

# Put this same global label into BOTH post panels (1w and 2w), not the before panel
sig_labels_df <- tibble(
  Timepoint  = factor(c("1 week after","2 week after"), levels = levels(mpr_df$Timepoint)),
  Treatment  = "Community I",     # anchor on left-most x group in each panel
  label      = global_label
)

# ======================= 4) CLD letters by Timepoint (UNCHANGED) =============
make_cld_mpr <- function(dat) {
  tp_levels <- levels(dat$Timepoint)
  
  purrr::map_dfr(tp_levels, function(tp) {
    sub <- dat %>% filter(Timepoint == tp)
    
    if (tp == "Before Pathogen") {
      # Pathogen constant here in your design
      if (dplyr::n_distinct(sub$Treatment) > 1) {
        m  <- lm(MPR ~ Treatment, data = sub)
        em <- emmeans(m, ~ Treatment)
        cl <- as.data.frame(multcomp::cld(em, Letters = letters))
        cl$Pathogen <- "Absent"
      } else {
        cl <- data.frame(Treatment = unique(sub$Treatment), .group = "a", Pathogen = "Absent")
      }
    } else {
      if (dplyr::n_distinct(sub$Treatment) > 1 &&
          dplyr::n_distinct(sub$Pathogen)  > 1) {
        m  <- lm(MPR ~ Treatment * Pathogen, data = sub)
        em <- emmeans(m, ~ Treatment * Pathogen)
        cl <- as.data.frame(multcomp::cld(em, Letters = letters))
      } else {
        cl <- expand.grid(Treatment = unique(sub$Treatment),
                          Pathogen  = unique(sub$Pathogen),
                          .group    = "a")
      }
    }
    
    cl$Timepoint <- tp
    cl
  }) %>%
    dplyr::rename(Signif = .group) %>%
    mutate(Signif = gsub("\\s+","", Signif))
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

# y position for the yellow box (near top of each facet)
y_min_all <- min(mpr_df$MPR, na.rm = TRUE)
y_max_all <- max(mpr_df$MPR, na.rm = TRUE) * CAP
sig_labels_df <- sig_labels_df %>%
  mutate(y_sig = y_max_all - 0.02 * (y_max_all - y_min_all))

# ======================= 6) Plot settings ====================================
fill_vals  <- c(Absent = "gray30", Present = "orange")
shape_vals <- c(Absent = 21,       Present = 21)

theme_set(theme_minimal(base_size = 14 * 1.61, base_family = "Arial"))
theme_update(
  panel.grid.major.x = element_blank(),
  panel.grid.minor   = element_blank(),
  panel.grid.major.y = element_line(color = "#DDDDDD", linewidth = 0.4),
  axis.title         = element_text(face = "bold"),
  axis.title.y       = element_markdown(face = "bold", size = 22,
                                        angle = 90, vjust = 0.5),
  strip.text         = element_text(face = "bold", size = 20),
  plot.title         = element_markdown(face = "bold", size = 0),
  legend.position    = "bottom",
  legend.title       = element_text(face = "bold", size = 24),
  legend.text        = element_text(size = 22),
  axis.text.y        = element_text(size = 20, margin = margin(t = 4),
                                    color = "black"),
  axis.text.x        = element_text(size = 20, margin = margin(t = 4),
                                    color = "black")
)

xguide_single_line <- scale_x_discrete(guide = guide_axis(n.dodge = 1))

# ======================= 7) Final MPR figure (points + SE + global box) ======
make_mpr_points <- function() {
  dodge_w <- 0.80
  
  ggplot() +
    # raw jittered points (COLOURED BY PATHOGEN)
    geom_point(
      data = mpr_df,
      aes(x = Treatment, y = MPR,
          colour = Pathogen,
          group = interaction(Treatment, Pathogen)),
      position = position_jitterdodge(jitter.width = 0.10, dodge.width = dodge_w),
      size = 2, alpha = 0.45, stroke = 0,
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
      width = 0.20, linewidth = 0.7,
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
      size = 3.2, colour = "black", stroke = 0.7
    ) +
    
    # GLOBAL Pathogen/Time label box (post panels only)
    geom_label(
      data = sig_labels_df,
      inherit.aes = FALSE,
      aes(x = Treatment, y = y_sig, label = label),
      # more negative = further LEFT; adjust if needed
      position   = position_nudge(x = -0.45, y = 0),
      hjust      = 0,
      vjust      = 0.35,
      size       = 4.2,
      color      = "black",
      fontface   = "plain",
      family     = "Times",
      lineheight = 0.95,
      label.size = 0,
      fill       = scales::alpha("yellow", 0.15)
    ) +
    
    # CLD letters
    geom_text(
      data = cld_mpr,
      aes(x = Treatment, y = y_pos + 10, label = Signif,
          group = interaction(Treatment, Pathogen)),
      position = position_dodge2(width = dodge_w, preserve = "single"),
      vjust = 0.1, size = 4.5, color = "gray22",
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
      limits = c(y_min_all * 1.05, y_max_all),
      expand = expansion(mult = c(0.05, 0.22)),
      breaks = pretty_breaks(6)
    ) +
    geom_hline(yintercept = 0, linetype = "dashed",
               colour = "grey40", linewidth = 0.7, alpha = 0.3) +
    labs(
      x       = "",
      y       = "Mycorrhizal phosphorus response (%)",
      title   = "",
      caption = NULL
    ) +
    theme_pubr(base_size = 13, base_family = "Times", border = TRUE) +
    theme(
      axis.text.x        = element_text(angle = 0, hjust = 0.5,
                                        size = 14, family = "Times"),
      axis.text.y        = element_text(size = 14, family = "Times",
                                        color = "gray22"),
      axis.title         = element_text(size = 15, family = "Times",
                                        margin = margin(r = 8)),
      strip.text         = element_text(size = 14, family = "Times"),
      strip.background   = element_rect(
        colour   = scales::alpha("grey40", 0.35),
        fill     = NA,
        linewidth = 0.7
      ),
      panel.border       = element_rect(
        colour   = scales::alpha("grey40", 0.35),
        fill     = NA,
        linewidth = 0.7
      ),
      legend.position    = "bottom",
      legend.title       = element_blank(),
      legend.text        = element_text(size = 15, family = "Times"),
      legend.spacing.x   = unit(8, "pt"),
      panel.grid.major.y = element_line(colour = "#DDDDDD",
                                        linetype = "dotted"),
      panel.grid.major.x = element_blank(),
      panel.spacing.x    = unit(0.9, "lines"),
      plot.margin        = margin(t = 8, r = 14, b = 6, l = 6)
    )
}

p_mpr_points <- make_mpr_points()
print(p_mpr_points)

# ggsave("MPR_points_SE_pubready_with_PathTimeBox.png", p_mpr_points,
#        width = 12, height = 6.2, dpi = 400, bg = "white")
