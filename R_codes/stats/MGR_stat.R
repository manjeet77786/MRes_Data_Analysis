# =============================================================================
# Mycorrhizal Growth Response (MGR) — total biomass from Biomass data.xlsx
# Requests implemented (THIS VERSION):#In simple words

#Within each week: you test Pathogen (week-specific effect).

#Across weeks together: you test Time, and especially Pathogen × Time (whether pathogen effect changes from 1w to 2w).
#   1) MGR baseline uses No AM Fungi within each Timepoint × Pathogen  (KEEP No AMF for calc)
#   2) Plot shows ONLY mycorrhizal plants (Community I & II) — No AM Fungi NOT shown on x-axis
#   3) Add "Pathogen / Time / Pathogen×Time" significance label (with ns) in each panel
#      - Panel labels are taken from the global post-inoculation model:
#           MGR ~ AMF * Pathogen * Timepoint   (mycorrhizal plants, post only)
#      - Same label shown in each post panel; pre-pathogen shows "Pathogen ns; Time ns; Pathogen×Time ns"
#   4) CLD letters remain (AMF×Pathogen within each Timepoint)
#   5) Keep your plot styling (Times font, etc.)
# =============================================================================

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

options(contrasts = c("contr.sum", "contr.poly"))
CAP <- 1.30  # headroom for y-axis

drop_plants <- c("67","68")

# ======================= 1) READ BIOMASS DATA ================================
BIO_FILE <- "Biomass data.xlsx"   # must be in your working directory
if (!file.exists(BIO_FILE)) stop("File not found: ", BIO_FILE)

bio_raw <- readxl::read_excel(BIO_FILE)
names(bio_raw) <- trimws(colnames(bio_raw))
bio_raw[] <- lapply(bio_raw, function(x) if (is.character(x)) trimws(x) else x)

# ----------------------- 2) Tidy + TOTAL + MGR calculation -------------------
bio <- bio_raw %>%
  rename(
    Pathogen  = Macrophomina,
    Root      = `Root (g)`,
    Leaf      = `Leaf (g)`,
    Shoot     = `Shoot (g)`,
    Panicle   = `Panicle (g)`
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

# ---- Plot/testing data (mycorrhizal only): remove No AMF from x-axis dataset ---
mgr_df <- bio %>%
  filter(AMF != "No AM Fungi") %>%
  droplevels() %>%
  mutate(AMF = factor(AMF, levels = c("Community I", "Community II")))

cat("Head of MGR (mycorrhizal only):\n")
print(
  mgr_df %>%
    dplyr::select(Plant_ID, AMF, Timepoint, Pathogen, total, MGR) %>%
    head()
)

# ======================= 3) Type-III ANOVA (post only, mycorrhizal) ===========
mgr_post <- mgr_df %>% filter(Timepoint != "Before Pathogen")
mod_mgr  <- lm(MGR ~ AMF * Pathogen * Timepoint, data = mgr_post)

cat("\nType-III ANOVA for MGR (post-inoculation, mycorrhizal plants):\n")
a_mgr <- car::Anova(mod_mgr, type = 3)
print(a_mgr)

# ----------------------- 3b) helper: stars incl ns ---------------------------
p_to_star_or_ns <- function(p) {
  if (is.na(p)) return("ns")
  if (p < 0.001) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
}

get_p <- function(anova_obj, term) {
  tab <- as.data.frame(anova_obj)
  rn  <- rownames(tab)
  if (!term %in% rn) return(NA_real_)
  tab[term, "Pr(>F)"]
}

# We want: Pathogen, Time, Pathogen×Time (from post-only model)
lab_post <- paste0(
  "Pathogen ", p_to_star_or_ns(get_p(a_mgr, "Pathogen")), "\n",
  "Time ",     p_to_star_or_ns(get_p(a_mgr, "Timepoint")), "\n",
  "Pathogen × Time ", p_to_star_or_ns(get_p(a_mgr, "Pathogen:Timepoint"))
)

# Before pathogen: Pathogen is constant (Absent) and Time is constant within panel
# We still show ns as you requested:
lab_pre <- paste0("Pathogen ns\nTime ns\nPathogen × Time ns")

sig_labels_df <- tibble(
  Timepoint = factor(levels(mgr_df$Timepoint), levels = levels(mgr_df$Timepoint), ordered = TRUE),
  label     = ifelse(Timepoint == "Before Pathogen", lab_pre, lab_post),
  AMF       = "Community I"   # anchor at left group (then nudge)
)

# ======================= 4) CLD letters by Timepoint =========================
make_cld_mgr <- function(dat) {
  tp_levels <- levels(dat$Timepoint)
  
  purrr::map_dfr(tp_levels, function(tp) {
    sub <- dat %>% filter(Timepoint == tp)
    
    # Before pathogen: only Absent pathogen exists; compare AMF only
    if (tp == "Before Pathogen") {
      if (dplyr::n_distinct(sub$AMF) > 1) {
        m  <- lm(MGR ~ AMF, data = sub)
        em <- emmeans(m, ~ AMF)
        cl <- as.data.frame(multcomp::cld(em, Letters = letters))
        cl$Pathogen <- "Absent"
      } else {
        cl <- data.frame(AMF = unique(sub$AMF), .group = "a", Pathogen = "Absent")
      }
    } else {
      # Post: AMF × Pathogen within timepoint
      if (dplyr::n_distinct(sub$AMF) > 1 && dplyr::n_distinct(sub$Pathogen) > 1) {
        m  <- lm(MGR ~ AMF * Pathogen, data = sub)
        em <- emmeans(m, ~ AMF * Pathogen)
        cl <- as.data.frame(multcomp::cld(em, Letters = letters))
      } else {
        cl <- expand.grid(AMF = unique(sub$AMF), Pathogen = unique(sub$Pathogen), .group = "a")
      }
    }
    
    cl$Timepoint <- tp
    cl
  }) %>%
    dplyr::rename(Signif = .group) %>%
    mutate(
      Signif   = gsub("\\s+", "", Signif),
      Timepoint = factor(Timepoint, levels = tp_levels, ordered = TRUE),
      AMF      = factor(AMF, levels = c("Community I","Community II")),
      Pathogen = factor(Pathogen, levels = c("Absent","Present"))
    )
}

cld_mgr_raw <- make_cld_mgr(mgr_df)

# ======================= 5) Mean ± SE for error bars =========================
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

# ======================= 6) Plot settings ====================================
tp_labels <- c(
  "Before Pathogen" = "Before pathogen inoculation",
  "1 week after"    = "1 week post-inoculation",
  "2 week after"    = "2 weeks post-inoculation"
)

fill_vals  <- c(Absent = "#FFE5B4", Present = "#F02400")
shape_vals <- c(Absent = 21,       Present = 21)

# ======================= 7) Final MGR figure (points + SE) ===================
make_mgr_points <- function() {
  dodge_w <- 0.80
  y_min   <- min(mgr_df$MGR, na.rm = TRUE)
  y_max   <- max(mgr_df$MGR, na.rm = TRUE) * CAP
  
  # y position for the panel label
  y_sig <- y_max - 0.02 * (y_max - y_min)
  
  ggplot() +
    # raw jittered points (colour by Pathogen, no legend here)
    geom_point(
      data = mgr_df,
      aes(x = AMF, y = MGR,
          colour = Pathogen,
          group  = interaction(AMF, Pathogen)),
      position = position_jitterdodge(jitter.width = 0.10, dodge.width = dodge_w),
      size = 2, alpha = 0.45, stroke = 0,
      show.legend = FALSE
    ) +
    
    # mean ± SE error bars
    geom_errorbar(
      data = mgr_summary,
      aes(x = AMF,
          ymin = mean_MGR - se_MGR,
          ymax = mean_MGR + se_MGR,
          group = interaction(AMF, Pathogen)),
      position = position_dodge(width = dodge_w),
      width = 0.20, linewidth = 0.7,
      colour = "black"
    ) +
    
    # solid mean points
    geom_point(
      data = mgr_summary,
      aes(x = AMF, y = mean_MGR,
          fill = Pathogen, shape = Pathogen,
          group = interaction(AMF, Pathogen)),
      position = position_dodge(width = dodge_w),
      size = 3.2, colour = "black", stroke = 0.7
    ) +
    
    # CLD letters
    geom_text(
      data = cld_mgr,
      aes(x = AMF, y = y_pos + 10, label = Signif,
          group = interaction(AMF, Pathogen)),
      position = position_dodge2(width = dodge_w, preserve = "single"),
      vjust = 0.1, size = 4.5, color = "gray22",
      fontface = "bold", family = "Times"
    ) +
    
    # significance label box (Pathogen/Time/Pathogen×Time) with ns included
    geom_label(
      data = sig_labels_df,
      aes(x = AMF, y = y_sig, label = label),
      inherit.aes = FALSE,
      position   = position_nudge(x = -0.45, y = 0),
      hjust      = 0,
      vjust      = 1,
      size       = 4.2,
      color      = "black",
      fontface   = "plain",
      family     = "Times",
      lineheight = 0.95,
      label.size = 0,
      fill       = scales::alpha("yellow", 0.15)
    ) +
    
    facet_wrap(
      ~ factor(Timepoint,
               levels = levels(mgr_df$Timepoint),
               labels = tp_labels[levels(mgr_df$Timepoint)]),
      nrow = 1
    ) +
    
    # FORCE x-axis to only Community I & II (no No AMF tick can appear)
    scale_x_discrete(
      limits = c("Community I", "Community II"),
      guide  = guide_axis(n.dodge = 1)
    ) +
    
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
      expand = expansion(mult = c(0.05, 0.22)),
      breaks = pretty_breaks(6)
    ) +
    geom_hline(yintercept = 0, linetype = "dashed",
               colour = "grey40", linewidth = 0.7, alpha = 0.3) +
    labs(
      x       = "",
      y       = "Mycorrhizal growth response (%)",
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
      panel.grid.major.y = element_line(colour = "#DDDDDD", linetype = "dotted"),
      panel.grid.major.x = element_blank(),
      panel.spacing.x    = unit(0.9, "lines"),
      plot.margin        = margin(t = 8, r = 14, b = 6, l = 6)
    )
}

p_mgr_points <- make_mgr_points()
print(p_mgr_points)

# ggsave("MGR_points_SE_pubready.png", p_mgr_points,
#        width = 12, height = 6.2, dpi = 400, bg = "white")
