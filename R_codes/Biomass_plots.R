###############################################################################
# Biomass —  (raw points + mean±SE + mean points + CLD letters)
# ONLY change: plot STYLE to match your lesion code (theme_minimal, grey strip bg,
#              bold strip text, NO legend, x text angle 45, minimal borders)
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
  if (!requireNamespace("ragg", quietly = TRUE)) {
    message("Tip: install.packages('ragg') for the crispest PNG exports.")
  }
})

options(contrasts = c("contr.sum", "contr.poly"))

# ======================= USER SETTINGS =======================================
BIO_FILE <- "Biomass data.xlsx"  # must be in working directory

wanted_levels <- c("Before Pathogen", "1 week after", "2 week after")
tp_labels <- c(
  "Before Pathogen" = "Before inoculation",
  "1 week after"    = "1 WPI",
  "2 week after"    = "2 WPI"
)

CAP <- 1.30   # y headroom
dodge_w <- 0.80

# palette
fill_vals  <- c(Absent = "ivory2", Present = "deeppink2")
shape_vals <- c(Absent = 21,       Present = 21)

# >>> ONLY NEW LINE: drop these Plant_IDs everywhere <<<
drop_plants <- c("67", "68")

# ======================= 1) READ & TIDY =====================================
if (!file.exists(BIO_FILE)) stop("File not found: ", BIO_FILE)

bio_raw <- readxl::read_excel(BIO_FILE)
names(bio_raw) <- trimws(names(bio_raw))
bio_raw[] <- lapply(bio_raw, function(x) if (is.character(x)) trimws(x) else x)

bio <- bio_raw %>%
  rename(
    Pathogen  = Macrophomina,
    Root      = `Root (g)`,
    Leaf      = `Leaf (g)`,
    Shoot     = `Shoot (g)`,
    Panicle   = `Panicle (g)`
  ) %>%
  filter(!as.character(Plant_ID) %in% drop_plants) %>%
  filter(Timepoint %in% wanted_levels) %>%
  mutate(
    Pathogen  = factor(Pathogen, levels = c("Absent", "Present")),
    AMF       = factor(
      AMF,
      levels = c("No AMF", "AM_1", "AM_2"),
      labels = c("No AM Fungi", "Community I", "Community II")
    ),
    Timepoint = factor(Timepoint, levels = wanted_levels, ordered = TRUE),
    total     = Root + Leaf + Shoot + Panicle,
    R_S       = Root / Shoot
  ) %>%
  arrange(Timepoint, AMF, Pathogen) %>%
  droplevels()

# ======================= 2) ANOVA  ============================
bio_post <- bio %>% filter(Timepoint != "Before Pathogen")
mod_post <- lm(total ~ AMF * Pathogen * Timepoint, data = bio_post)
cat("Type-III ANOVA for Post-Inoculation timepoints:\n")
print(car::Anova(mod_post, type = 3))

bio_before <- bio %>% filter(Timepoint == "Before Pathogen")
mod_before <- lm(total ~ AMF, data = bio_before)
cat("\nType-III ANOVA for Before Pathogen timepoint:\n")
print(car::Anova(mod_before, type = 3))

# ======================= 3) CLD helper  ==========================
make_cld_by_time <- function(dat, response) {
  tp_levels <- levels(dat$Timepoint)
  
  purrr::map_dfr(tp_levels, function(tp) {
    sub <- dat %>% filter(Timepoint == tp)
    
    if (tp == "Before Pathogen") {
      if (dplyr::n_distinct(sub$AMF) > 1) {
        m  <- lm(reformulate("AMF", response = response), data = sub)
        em <- emmeans(m, ~ AMF)
        cl <- as.data.frame(multcomp::cld(em, Letters = letters))
        cl$Pathogen <- "Absent"
      } else {
        cl <- data.frame(AMF = unique(sub$AMF), .group = "a", Pathogen = "Absent")
      }
    } else {
      if (dplyr::n_distinct(sub$AMF) > 1 && dplyr::n_distinct(sub$Pathogen) > 1) {
        m  <- lm(reformulate(c("AMF", "Pathogen", "AMF:Pathogen"), response = response), data = sub)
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
      Signif = gsub("\\s+", "", Signif),
      Timepoint = factor(Timepoint, levels = tp_levels, ordered = TRUE),
      Pathogen  = factor(Pathogen, levels = levels(dat$Pathogen))
    )
}

# ======================= 4)  plot  ===================
plot_mgr_style <- function(raw_df, yvar, ylab) {
  y_sym <- rlang::sym(yvar)
  
  summ <- raw_df %>%
    group_by(Timepoint, AMF, Pathogen) %>%
    summarise(
      mean_y = mean(!!y_sym, na.rm = TRUE),
      se_y   = sd(!!y_sym, na.rm = TRUE) / sqrt(dplyr::n()),
      .groups = "drop"
    )
  
  cld <- make_cld_by_time(raw_df, response = yvar) %>%
    left_join(summ, by = c("Timepoint", "AMF", "Pathogen")) %>%
    mutate(
      y_pos = mean_y + se_y + 0.05 * max(raw_df[[yvar]], na.rm = TRUE)
    )
  
  y_max <- max(raw_df[[yvar]], na.rm = TRUE) * CAP
  y_min <- min(raw_df[[yvar]], na.rm = TRUE)
  
  ggplot() +
    # raw jittered points
    geom_point(
      data = raw_df,
      aes(x = AMF, y = !!y_sym,
          colour = Pathogen,
          group  = interaction(AMF, Pathogen)),
      position = position_jitterdodge(jitter.width = 0.10, dodge.width = dodge_w),
      size = 2, alpha = 0.45, stroke = 0,
      show.legend = FALSE
    ) +
    # mean ± SE error bars
    geom_errorbar(
      data = summ,
      aes(x = AMF,
          ymin = mean_y - se_y,
          ymax = mean_y + se_y,
          group = interaction(AMF, Pathogen)),
      position = position_dodge(width = dodge_w),
      width = 0.20, linewidth = 0.7, colour = "black"
    ) +
    # solid mean points
    geom_point(
      data = summ,
      aes(x = AMF, y = mean_y,
          fill = Pathogen, shape = Pathogen,
          group = interaction(AMF, Pathogen)),
      position = position_dodge(width = dodge_w),
      size = 3.2, colour = "black", stroke = 0.7
    ) +
    # CLD letters
    geom_text(
      data = cld,
      aes(x = AMF, y = y_pos, label = Signif,
          group = interaction(AMF, Pathogen)),
      position = position_dodge2(width = dodge_w, preserve = "single"),
      vjust = 0.1, size = 4.5, color = "gray22",
      fontface = "bold", family = "Times"
    ) +
    facet_wrap(
      ~ factor(Timepoint,
               levels = levels(raw_df$Timepoint),
               labels = tp_labels[levels(raw_df$Timepoint)]),
      nrow = 1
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
      name   = ylab,
      limits = c(min(0, y_min * 1.05), y_max),
      expand = expansion(mult = c(0.05, 0.22)),
      breaks = pretty_breaks(6)
    ) +
    labs(x = NULL, title = NULL, subtitle = NULL) +
    coord_cartesian(clip = "off") +
    # ===== STYLE CHANGED ONLY (to match lesion plot) =====
  theme_minimal(base_size = 13) +
    theme(
      legend.position = "top",
      
      axis.text.x  = element_text(angle = 45, hjust = 1, vjust = 1, family = "Times"),
      axis.text.y  = element_text(family = "Times", color = "gray22"),
      axis.title.y = element_text(family = "Times"),
      
      strip.background = element_rect(fill = "grey90", colour = NA),
      strip.text       = element_text(face = "bold", family = "Times"),
      
      panel.grid.major.y = element_line(colour = "#DDDDDD"),
      panel.grid.major.x = element_line(colour = "#DDDDDD"),
      panel.grid.minor   = element_blank(),
      
      plot.margin     = margin(t = 10, r = 10, b = 10, l = 10),
      panel.spacing.x = unit(0.9, "lines")
    )
}

# ======================= 5) Build plots =====================================
# Total biomass
p_total <- plot_mgr_style(bio, "total", "Total Biomass (g)")

# Panicle biomass
bio_long <- bio %>%
  pivot_longer(c(Root, Leaf, Shoot, Panicle), names_to = "Organ", values_to = "Biomass")

p_panicle <- plot_mgr_style(
  bio_long %>% filter(Organ == "Panicle"),
  "Biomass",
  "Panicle Biomass (g)"
)

# Root:Shoot ratio (finite only)
p_rs <- plot_mgr_style(
  bio %>% filter(is.finite(R_S)),
  "R_S",
  "Root:Shoot ratio"
)

print(p_total)
print(p_panicle)
print(p_rs)

# Example exports:
# save_hd(p_total,   "Biomass_total_points.png")
# save_hd(p_panicle, "Biomass_panicle_points.png")
# save_hd(p_rs,      "Biomass_rootshoot_points.png")
