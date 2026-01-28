###############################################################################
# GCMS hormones (SA, ABA) — SAME stats/calculations as your script
# ONLY change requested now:
#   - Plot STYLE like phosphorus plot
#   - REMOVE violin + boxplot
#   - Keep raw points + mean ± SE + CLD letters
#   - ONE single point shape (no shape by Pathogen)
###############################################################################

library(readxl)

library(tibble)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggtext)
library(ggpubr)
library(scales)
library(emmeans)
library(multcomp)
library(car)
library(purrr)

options(contrasts = c("contr.sum","contr.poly"))

#-------------------- READ FROM EXCEL (Project file) --------------------
GCMS_raw <- read_excel("GCMS data.xlsx")

# clean column names + character whitespace (your file has trailing spaces sometimes)
names(GCMS_raw) <- trimws(names(GCMS_raw))
GCMS_raw[] <- lapply(GCMS_raw, function(x) if (is.character(x)) trimws(x) else x)

# robust hormone column pick (keeps everything same; just avoids name mismatch)
pick_first <- function(nms, candidates) {
  hit <- candidates[candidates %in% nms]
  if (length(hit) == 0) NA_character_ else hit[1]
}

nms <- names(GCMS_raw)
col_sa  <- pick_first(nms, c("SA Final Conc.", "SA-Methyl Final Conc.", "SA Final Conc", "SA-Methyl Final Conc"))
col_aba <- pick_first(nms, c("ABA Final Conc.", "ABA Final Conc", "ABA"))

required_cols <- c("Plant_ID","AMF","Timepoint","Macrophomina")
missing_cols  <- setdiff(required_cols, nms)

if (length(missing_cols) > 0 || is.na(col_sa) || is.na(col_aba)) {
  stop(
    "Could not detect required columns in Excel.\n",
    "Missing: ", paste(missing_cols, collapse = ", "), "\n",
    "Detected SA column: ", col_sa, "\n",
    "Detected ABA column: ", col_aba, "\n\n",
    "Available columns are:\n",
    paste(nms, collapse = ", ")
  )
}

# Map -> SAME column names your script expects
gcms_dat <- GCMS_raw %>%
  transmute(
    Plant_ID  = as.integer(Plant_ID),
    Treatment = as.character(AMF),
    Timepoint = as.character(Timepoint),
    Pathogen  = as.character(Macrophomina),
    SA        = as.numeric(.data[[col_sa]]),
    ABA       = as.numeric(.data[[col_aba]])
  ) %>%
  mutate(
    Treatment = case_when(
      Treatment %in% c("No AMF","No AM","No AM fungi","No AM Fungi") ~ "No AM Fungi",
      Treatment %in% c("AM_1","AM1") ~ "Community I",
      Treatment %in% c("AM_2","AM2") ~ "Community II",
      TRUE ~ Treatment
    ),
    Pathogen  = trimws(Pathogen),
    Timepoint = trimws(Timepoint)
  ) %>%
  # DROP these from EVERYTHING (stats + plots)
  filter(!Plant_ID %in% c(67, 68))

gcms_dat <- gcms_dat %>%
  mutate(
    Treatment = factor(Treatment, levels = c("No AM Fungi","Community I","Community II")),
    Pathogen  = factor(Pathogen,  levels = c("Absent","Present")),
    Timepoint = factor(Timepoint, levels = c("Before Pathogen","1 week after","2 week after"))
  )

long_gcms <- gcms_dat %>%
  pivot_longer(cols = c(SA, ABA), names_to = "Hormone", values_to = "Concentration") %>%
  mutate(
    Hormone   = factor(Hormone, levels = c("SA","ABA"),
                       labels = c("Salicylic Acid","Abscisic Acid")),
    FillGroup = ifelse(Timepoint == "Before Pathogen", "Baseline", as.character(Pathogen))
  ) %>%
  filter(is.finite(Concentration))

#-------------------- CLD letters helper (UNCHANGED) -------------------
get_cld_letters <- function(dat, timepoint, hormone) {
  sub <- dat %>% filter(Hormone == hormone, Timepoint == timepoint)
  if (n_distinct(sub$Treatment) > 1 & n_distinct(sub$Pathogen) > 1) {
    m  <- lm(Concentration ~ Treatment * Pathogen, data = sub)
    em <- emmeans(m, ~ Treatment * Pathogen)
    cl <- as.data.frame(cld(em, Letters = letters, type = "response"))
    cl$Timepoint <- timepoint
    cl$Hormone   <- hormone
    cl
  } else {
    expand.grid(
      Treatment = unique(sub$Treatment),
      Pathogen  = unique(sub$Pathogen),
      .group    = "a"
    ) %>% mutate(Timepoint = timepoint, Hormone = hormone)
  }
}

combos <- expand.grid(
  timepoint = levels(long_gcms$Timepoint),
  hormone   = levels(long_gcms$Hormone)
)

cld_all <- purrr::map_dfr(
  seq_len(nrow(combos)),
  ~get_cld_letters(long_gcms, combos[.x, "timepoint"], combos[.x, "hormone"])
) %>% rename(Signif = .group)

# keep your same y_pos logic (max * 1.17)
cld_all <- cld_all %>%
  left_join(
    long_gcms %>%
      group_by(Treatment, Pathogen, Timepoint, Hormone) %>%
      summarise(y_pos = max(Concentration, na.rm = TRUE) * 1.17, .groups = "drop"),
    by = c("Treatment","Pathogen","Timepoint","Hormone")
  )

#-------------------- STYLE SETTINGS (match phosphorus code look) --------------------
DODGE_W     <- 0.80
BASE_FAMILY <- "Times"  # change to "serif" if Windows font warnings

# like phosphorus: two colours (Absent/Baseline same), Present different
fill_vals <- c(Baseline = "ivory2", Absent = "ivory2", Present = "violetred1")

time_labels <- c(
  "Before Pathogen" = "Before pathogen",
  "1 week after"    = "1 WPI",
  "2 week after"    = "2 WPI"
)

xguide_single_line <- scale_x_discrete(guide = guide_axis(n.dodge = 1))

#-------------------- Updated plotting function (REMOVE violin + boxplot) --------------------
plot_gcms <- function(data, hormone, title, ylab) {
  d      <- data %>% filter(Hormone == hormone)
  cld_df <- cld_all %>% filter(Hormone == hormone)
  
  # mean ± SE (plot only) — like phosphorus
  sum_df <- d %>%
    group_by(Timepoint, Treatment, Pathogen, FillGroup) %>%
    summarise(
      n      = dplyr::n(),
      mean_Y = mean(Concentration, na.rm = TRUE),
      se_Y   = ifelse(n > 1, sd(Concentration, na.rm = TRUE) / sqrt(n), 0),
      .groups = "drop"
    )
  
  set.seed(1)
  
  p <- ggplot(d, aes(x = Treatment, y = Concentration)) +
    
    # raw points (ONE shape, like phosphorus)
    geom_point(
      aes(fill = FillGroup, group = interaction(Treatment, Pathogen)),
      position = position_jitterdodge(jitter.width = 0.10, dodge.width = DODGE_W),
      shape = 21, size = 2, alpha = 0.45,
      colour = "black", stroke = 0.00,
      show.legend = FALSE
    ) +
    
    # mean ± SE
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
    
    # mean points (ONE shape)
    geom_point(
      data = sum_df,
      inherit.aes = FALSE,
      aes(
        x = Treatment, y = mean_Y,
        fill = FillGroup,
        group = interaction(Treatment, Pathogen)
      ),
      position = position_dodge(width = DODGE_W),
      shape = 21,
      size = 3.2, colour = "black", stroke = 0.7,
      show.legend = FALSE
    ) +
    
    # CLD letters (same)
    geom_text(
      data = cld_df,
      inherit.aes = FALSE,
      aes(x = Treatment, y = y_pos, label = Signif, group = Pathogen),
      position = position_dodge(width = DODGE_W),
      family = BASE_FAMILY, fontface = "bold", size = 4.5,
      color = "gray22", vjust = 0.15
    ) +
    
    facet_wrap(
      ~factor(Timepoint, levels = levels(d$Timepoint), labels = time_labels),
      nrow = 1
    ) +
    xguide_single_line +
    
    scale_fill_manual(
      values = fill_vals,
      breaks = c("Absent","Present"),
      labels = c("No pathogen", "With pathogen"),
      name = NULL
    ) +
    
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.22))) +
    labs(title = title, x = NULL, y = ylab, caption = "") +
    
    # STYLE like phosphorus
    theme_minimal(base_size = 13, base_family = BASE_FAMILY) +
    theme(
      legend.position  = "none",
      
      axis.text.x      = element_text(angle = 40, hjust = 1, vjust = 1,
                                      size = 14, family = BASE_FAMILY),
      axis.text.y      = element_text(size = 14, family = BASE_FAMILY, color = "gray22"),
      axis.title.y     = element_text(size = 15, family = BASE_FAMILY,
                                      margin = margin(r = 8)),
      
      strip.background = element_rect(fill = "grey90", colour = NA),
      strip.text       = element_text(size = 14, family = BASE_FAMILY),
      
      panel.grid.major.y = element_line(colour = "#DDDDDD", linetype = "solid"),
      panel.grid.major.x = element_line(colour = "#DDDDDD", linetype = "solid"),
      panel.grid.minor   = element_blank(),
      
      panel.spacing.x  = unit(0.9, "lines"),
      plot.margin      = margin(t = 8, r = 14, b = 6, l = 6)
    )
  
  return(p)
}

p_SA  <- plot_gcms(long_gcms, "Salicylic Acid", "", "Salicylic Acid (mg/L)")
p_ABA <- plot_gcms(long_gcms, "Abscisic Acid",  "", "Abscisic Acid (mg/L)")


print(p_SA)
print(p_ABA)
