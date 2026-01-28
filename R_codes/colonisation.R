###############################################################################
# AMF colonisation — SAME stats/calculations as your script
# (ONLY CHANGE NOW):
#   1) Total plot y-axis label -> "Total colonisation (%)"
#   2) Structure plot y-axis labels:
#        Arbuscules -> Arbuscular
#        Vesicles   -> Vesicular
#   3) Three separate structure plots (NOT one grid)
# Everything else kept EXACTLY the same.
###############################################################################

## Libraries
suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggtext)
  library(ggpubr)
  library(scales)
  library(multcomp)
  library(car)
  library(emmeans)
  library(broom)
  library(extrafont)
  library(tibble)
  library(stringr)
  library(rlang)
  library(purrr)
})

try(extrafont::loadfonts(device = "win", quiet = TRUE), silent = TRUE)
options(contrasts = c("contr.sum", "contr.poly"))

## 1) Import & Tidy Data - CORRECTED (UNCHANGED)
infile_opts <- c("AMF colonisation.xlsx")
infile <- infile_opts[file.exists(infile_opts)][1]
if (is.na(infile)) stop("Could not find 'AMF colonisation.xlsx'. Update 'infile_opts'.")

col <- read_excel(infile) %>%
  filter(AMF %in% c("AM_1","AM_2")) %>%
  rename(
    JustHypae    = `Just Hypae`,
    Vesicle      = Vesicle,
    Arbuscule    = Arbuscule,
    ArbusculeVes = `Arbuscule & Vesicle`,
    AMFAbsent    = `AMF Absent`
  ) %>%
  mutate(
    AMF       = factor(AMF, levels = c("AM_1", "AM_2"),
                       labels = c("community I", "community II")),
    Pathogen  = factor(Macrophomina, levels = c("Absent", "Present")),
    Timepoint = factor(Timepoint, levels = c("Before Pathogen", "1 week after", "2 week after")),
    total_intersections = JustHypae + Arbuscule + Vesicle + ArbusculeVes + AMFAbsent,
    pct_hyphae    = (JustHypae + Arbuscule + Vesicle + ArbusculeVes) / total_intersections * 100,
    pct_arbuscule = (Arbuscule + ArbusculeVes) / total_intersections * 100,
    pct_vesicle   = (Vesicle + ArbusculeVes) / total_intersections * 100,
    pct_total_amf = (JustHypae + Arbuscule + Vesicle + ArbusculeVes) / total_intersections * 100
  )

## 2) Diagnostics (UNCHANGED)
mod_global <- lm(pct_total_amf ~ AMF * Pathogen * Timepoint, data = col)
par(mfrow = c(2, 2)); plot(mod_global, which = c(1, 2, 3, 5), id.n = 0); par(mfrow = c(1, 1))
cat("\n=== Shapiro-Wilk (residuals of global model) ===\n"); print(shapiro.test(residuals(mod_global)))
cat("\n=== Levene's test (pct_total_amf by AMF * Pathogen * Timepoint) ===\n")
print(leveneTest(pct_total_amf ~ AMF * Pathogen * Timepoint, data = col))

## 3) Type III ANOVA (post-inoculation only) (UNCHANGED)
col_post <- filter(col, Timepoint != "Before Pathogen")
anova3 <- Anova(lm(pct_total_amf ~ AMF * Pathogen * Timepoint, data = col_post), type = "III")
cat("\n=== Type III ANOVA (post-inoculation only) ===\n"); print(anova3)

## 4) Comprehensive Tukey HSD Analysis (UNCHANGED)
cat("\n", strrep("=", 80), "\n")
cat("COMPREHENSIVE TUKEY HSD ANALYSIS\n")
cat(strrep("=", 80), "\n")

cat("\n=== Tukey HSD for Week 1 (AMF × Pathogen interaction) ===\n")
mod_wk1 <- lm(pct_total_amf ~ AMF * Pathogen, data = filter(col_post, Timepoint == "1 week after"))
tukey_wk1 <- emmeans(mod_wk1, ~ AMF | Pathogen) %>% pairs(adjust = "tukey")
print(tukey_wk1)

tukey_wk1_interaction <- emmeans(mod_wk1, ~ AMF * Pathogen) %>% pairs(adjust = "tukey")
cat("\n=== Week 1: All pairwise comparisons (AMF × Pathogen) ===\n")
print(tukey_wk1_interaction)

cat("\n=== Tukey HSD for Week 2 (AMF × Pathogen interaction) ===\n")
mod_wk2 <- lm(pct_total_amf ~ AMF * Pathogen, data = filter(col_post, Timepoint == "2 week after"))
tukey_wk2 <- emmeans(mod_wk2, ~ AMF | Pathogen) %>% pairs(adjust = "tukey")
print(tukey_wk2)

tukey_wk2_interaction <- emmeans(mod_wk2, ~ AMF * Pathogen) %>% pairs(adjust = "tukey")
cat("\n=== Week 2: All pairwise comparisons (AMF × Pathogen) ===\n")
print(tukey_wk2_interaction)

cat("\n=== Tukey HSD Before Pathogen (AMF comparison) ===\n")
mod_before <- lm(pct_total_amf ~ AMF, data = filter(col, Timepoint == "Before Pathogen"))
tukey_before <- emmeans(mod_before, ~ AMF) %>% pairs(adjust = "tukey")
print(tukey_before)

## 5) CLD LETTERS GENERATION (UNCHANGED)
cat("\n=== TUKEY CLD LETTERS GENERATION ===\n")

get_cld_letters <- function(dat, timepoint) {
  sub <- dat %>% filter(Timepoint == timepoint)
  
  if (timepoint == "Before Pathogen") {
    if (n_distinct(sub$AMF) > 1) {
      m <- lm(pct_total_amf ~ AMF, data = sub)
      em <- emmeans(m, ~ AMF)
      cl <- as.data.frame(cld(em, Letters = letters, type = "response"))
      cl_expanded <- expand.grid(
        AMF = cl$AMF,
        Pathogen = c("Absent", "Present")
      ) %>%
        left_join(cl %>% dplyr::select(AMF, .group), by = "AMF") %>%
        mutate(Timepoint = timepoint)
      cl_expanded
    } else {
      expand.grid(
        AMF = unique(sub$AMF),
        Pathogen = c("Absent", "Present"),
        .group = "a"
      ) %>% mutate(Timepoint = timepoint)
    }
  } else {
    if (n_distinct(sub$AMF) > 1 & n_distinct(sub$Pathogen) > 1) {
      m <- lm(pct_total_amf ~ AMF * Pathogen, data = sub)
      em <- emmeans(m, ~ AMF * Pathogen)
      cl <- as.data.frame(cld(em, Letters = letters, type = "response"))
      cl$Timepoint <- timepoint
      cl
    } else {
      expand.grid(
        AMF = unique(sub$AMF),
        Pathogen = unique(sub$Pathogen),
        .group = "a"
      ) %>% mutate(Timepoint = timepoint)
    }
  }
}

combos <- levels(col$Timepoint)

cld_all <- purrr::map_dfr(combos, ~ get_cld_letters(col, .x)) %>%
  rename(Signif = .group) %>%
  mutate(Signif = stringr::str_trim(Signif))

cld_all <- cld_all %>%
  left_join(
    col %>%
      group_by(AMF, Pathogen, Timepoint) %>%
      summarise(y_pos = max(pct_total_amf, na.rm = TRUE) * 1.15, .groups = "drop"),
    by = c("AMF", "Pathogen", "Timepoint")
  )

## 6) Week Summaries (Tables) (UNCHANGED)
wk_summary <- function(df){
  df %>%
    group_by(AMF, Pathogen) %>%
    summarise(mean_pct = mean(pct_total_amf, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = Pathogen, values_from = mean_pct, names_prefix = "mean_") %>%
    rename(pathogen_free = mean_Absent, pathogen_inoculated = mean_Present) %>%
    mutate(percent_change = round((pathogen_free - pathogen_inoculated)/pathogen_free*100, 1))
}

cat("\n=== Week 1 Summary Table ===\n"); print(wk_summary(filter(col_post, Timepoint == "1 week after")))
cat("\n=== Week 2 Summary Table ===\n"); print(wk_summary(filter(col_post, Timepoint == "2 week after")))

## 7) Structure Table (UNCHANGED)
structure_table <- col %>%
  pivot_longer(cols = c(pct_hyphae, pct_arbuscule, pct_vesicle),
               names_to = "Structure", values_to = "Percent") %>%
  mutate(Structure = dplyr::recode(Structure,
                                   "pct_hyphae"    = "Hyphae",
                                   "pct_arbuscule" = "Arbuscules",
                                   "pct_vesicle"   = "Vesicles",
                                   .default = Structure)) %>%
  group_by(Timepoint, Structure, AMF) %>%
  summarise(mean = round(mean(Percent, na.rm = TRUE), 1), .groups = "drop")

cat("\n=== Structure × Timepoint × AMF Table ===\n"); print(structure_table)

## 8) Long data for structures (UNCHANGED)
col_long <- col %>%
  pivot_longer(cols = c(pct_hyphae, pct_arbuscule, pct_vesicle),
               names_to = "Structure", values_to = "Percent") %>%
  mutate(
    Structure = dplyr::recode(Structure,
                              "pct_hyphae"    = "Hyphae",
                              "pct_arbuscule" = "Arbuscules",
                              "pct_vesicle"   = "Vesicles",
                              .default = Structure),
    Structure = factor(Structure, levels = c("Arbuscules", "Hyphae", "Vesicles"))
  )

## 9) CLD Letters for Structures (UNCHANGED)
get_cld_letters_struct <- function(dat, timepoint, structure) {
  sub <- dat %>% filter(Timepoint == timepoint, Structure == structure)
  
  if (timepoint == "Before Pathogen") {
    if (n_distinct(sub$AMF) > 1) {
      m <- lm(Percent ~ AMF, data = sub)
      em <- emmeans(m, ~ AMF)
      cl <- as.data.frame(cld(em, Letters = letters, type = "response"))
      cl_expanded <- expand.grid(
        AMF = cl$AMF,
        Pathogen = c("Absent", "Present")
      ) %>%
        left_join(cl %>% dplyr::select(AMF, .group), by = "AMF") %>%
        mutate(Timepoint = timepoint, Structure = structure)
      cl_expanded
    } else {
      expand.grid(
        AMF = unique(sub$AMF),
        Pathogen = c("Absent", "Present"),
        .group = "a"
      ) %>% mutate(Timepoint = timepoint, Structure = structure)
    }
  } else {
    if (n_distinct(sub$AMF) > 1 & n_distinct(sub$Pathogen) > 1) {
      m <- lm(Percent ~ AMF * Pathogen, data = sub)
      em <- emmeans(m, ~ AMF * Pathogen)
      cl <- as.data.frame(cld(em, Letters = letters, type = "response"))
      cl$Timepoint <- timepoint
      cl$Structure <- structure
      cl
    } else {
      expand.grid(
        AMF = unique(sub$AMF),
        Pathogen = unique(sub$Pathogen),
        .group = "a"
      ) %>% mutate(Timepoint = timepoint, Structure = structure)
    }
  }
}

struct_combos <- expand.grid(
  timepoint = levels(col_long$Timepoint),
  structure = levels(col_long$Structure)
)

cld_structures <- purrr::map2_dfr(
  struct_combos$timepoint,
  struct_combos$structure,
  ~ get_cld_letters_struct(col_long, .x, .y)
) %>%
  rename(Signif = .group) %>%
  mutate(Signif = stringr::str_trim(Signif))

cld_structures <- cld_structures %>%
  left_join(
    col_long %>%
      group_by(AMF, Pathogen, Timepoint, Structure) %>%
      summarise(y_pos = max(Percent, na.rm = TRUE) * 1.15, .groups = "drop"),
    by = c("AMF", "Pathogen", "Timepoint", "Structure")
  )

## 10) Palette and labels (UNCHANGED)
pal_path <- c("Absent" = "ivory3", "Present" = "deeppink2")

time_labels <- c(
  "Before Pathogen" = "Before inoculation",
  "1 week after"    = "1 WPI",
  "2 week after"    = "2 WPI"
)

DODGE_W <- 0.80

# =============================================================================
# 11) Main TOTAL AMF Plotting Function — STYLE = lesion style (unchanged)
#     ONLY label text change happens via ylab passed in section 13
# =============================================================================
plot_amf_lesion_style <- function(data, title = NULL, ylab = "Total colonisation (%)") {
  
  plot_sum <- data %>%
    group_by(Timepoint, AMF, Pathogen) %>%
    summarise(
      mean_y = mean(pct_total_amf, na.rm = TRUE),
      se_y   = sd(pct_total_amf,  na.rm = TRUE) / sqrt(dplyr::n()),
      .groups = "drop"
    )
  
  cld_plot <- cld_all %>%
    filter(Timepoint %in% unique(data$Timepoint)) %>%
    filter(!(Timepoint == "Before Pathogen" & Pathogen == "Present")) %>%
    mutate(Signif = stringr::str_trim(Signif))
  
  ggplot() +
    geom_point(
      data = data,
      aes(x = AMF, y = pct_total_amf,
          fill = Pathogen,
          group = interaction(AMF, Pathogen)),
      position = position_jitterdodge(jitter.width = 0.09, dodge.width = DODGE_W, seed = 1),
      shape = 21, colour = "black",
      size = 2.4, alpha = 0.50, stroke = 0.35,
      show.legend = FALSE
    ) +
    geom_errorbar(
      data = plot_sum,
      aes(x = AMF,
          ymin = mean_y - se_y,
          ymax = mean_y + se_y,
          group = interaction(AMF, Pathogen)),
      position = position_dodge(width = DODGE_W),
      width = 0.20, linewidth = 0.85, colour = "black"
    ) +
    geom_point(
      data = plot_sum,
      aes(x = AMF, y = mean_y,
          fill = Pathogen,
          group = interaction(AMF, Pathogen)),
      position = position_dodge(width = DODGE_W),
      shape = 21, size = 3.8, colour = "black", stroke = 0.9,
      show.legend = FALSE
    ) +
    geom_text(
      data = cld_plot,
      aes(x = AMF, y = y_pos, label = Signif,
          group = interaction(AMF, Pathogen)),
      position = position_dodge2(width = DODGE_W, preserve = "single"),
      size = 5, fontface = "bold", colour = "gray30", family = "Times"
    ) +
    facet_wrap(
      ~ Timepoint, nrow = 1,
      labeller = labeller(Timepoint = time_labels)
    ) +
    scale_fill_manual(
      values = pal_path,
      breaks = c("Absent", "Present"),
      labels = c("No pathogen", "With pathogen"),
      name   = NULL
    ) +
    scale_y_continuous(
      name = ylab,
      breaks = pretty_breaks(6),
      expand = expansion(mult = c(0.06, 0.20))
    ) +
    labs(x = NULL, title = NULL, subtitle = NULL) +
    coord_cartesian(clip = "off") +
    theme_minimal(base_size = 13) +
    theme(
      legend.position  = "none",
      axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1, family = "Times"),
      axis.text.y      = element_text(family = "Times", colour = "gray22"),
      axis.title.y     = element_text(family = "Times"),
      
      strip.background = element_rect(fill = "grey90", colour = NA),
      strip.text       = element_text(face = "bold", family = "Times"),
      
      panel.grid.major.y = element_line(colour = "#DDDDDD"),
      panel.grid.major.x = element_line(colour = "#DDDDDD"),
      panel.grid.minor   = element_blank(),
      plot.margin        = margin(t = 10, r = 10, b = 10, l = 10)
    )
}

# =============================================================================
# 12) Three separate structure plots — SAME style, NOT a grid
#     ONLY label text change: Arbuscules->Arbuscular, Vesicles->Vesicular
# =============================================================================
plot_one_structure_lesion_style <- function(data_long, structure_name) {
  
  dat <- data_long %>% dplyr::filter(Structure == structure_name)
  
  plot_sum <- dat %>%
    group_by(Timepoint, AMF, Pathogen) %>%
    summarise(
      mean_y = mean(Percent, na.rm = TRUE),
      se_y   = sd(Percent,  na.rm = TRUE) / sqrt(dplyr::n()),
      .groups = "drop"
    )
  
  cld_plot <- cld_structures %>%
    filter(Structure == structure_name) %>%
    filter(!(Timepoint == "Before Pathogen" & Pathogen == "Present")) %>%
    mutate(Signif = stringr::str_trim(Signif))
  
  ggplot() +
    geom_point(
      data = dat,
      aes(x = AMF, y = Percent,
          fill = Pathogen,
          group = interaction(AMF, Pathogen)),
      position = position_jitterdodge(jitter.width = 0.09, dodge.width = DODGE_W, seed = 1),
      shape = 21, colour = "black",
      size = 2.2, alpha = 0.50, stroke = 0.35,
      show.legend = FALSE
    ) +
    geom_errorbar(
      data = plot_sum,
      aes(x = AMF,
          ymin = mean_y - se_y,
          ymax = mean_y + se_y,
          group = interaction(AMF, Pathogen)),
      position = position_dodge(width = DODGE_W),
      width = 0.20, linewidth = 0.85, colour = "black"
    ) +
    geom_point(
      data = plot_sum,
      aes(x = AMF, y = mean_y,
          fill = Pathogen,
          group = interaction(AMF, Pathogen)),
      position = position_dodge(width = DODGE_W),
      shape = 21, size = 3.6, colour = "black", stroke = 0.9,
      show.legend = FALSE
    ) +
    geom_text(
      data = cld_plot,
      aes(x = AMF, y = y_pos, label = Signif,
          group = interaction(AMF, Pathogen)),
      position = position_dodge2(width = DODGE_W, preserve = "single"),
      size = 5, fontface = "bold", colour = "gray30", family = "Times"
    ) +
    facet_wrap(
      ~ Timepoint, nrow = 1,
      labeller = labeller(Timepoint = time_labels)
    ) +
    scale_fill_manual(
      values = pal_path,
      breaks = c("Absent", "Present"),
      labels = c("No pathogen", "With pathogen"),
      name   = NULL
    ) +
    scale_y_continuous(
      name = paste0(dplyr::case_when(
        structure_name == "Arbuscules" ~ "Arbuscular",
        structure_name == "Vesicles"   ~ "Vesicular",
        TRUE                           ~ structure_name
      ), " colonisation (%)"),
      breaks = pretty_breaks(6),
      expand = expansion(mult = c(0.06, 0.20))
    ) +
    labs(x = NULL, title = NULL) +
    coord_cartesian(clip = "off") +
    theme_minimal(base_size = 13) +
    theme(
      legend.position = "none",
      
      axis.text.x  = element_text(angle = 45, hjust = 1, vjust = 1, family = "Times"),
      axis.text.y  = element_text(family = "Times", colour = "gray22"),
      axis.title.y = element_text(family = "Times"),
      
      strip.background = element_rect(fill = "grey90", colour = NA),
      strip.text       = element_text(face = "bold", family = "Times"),
      
      panel.grid.major.y = element_line(colour = "#DDDDDD"),
      panel.grid.major.x = element_line(colour = "#DDDDDD"),
      panel.grid.minor   = element_blank(),
      plot.margin        = margin(t = 10, r = 10, b = 10, l = 10)
    )
}

# =============================================================================
# 13) Generate Plots
# =============================================================================
p_amf_all  <- plot_amf_lesion_style(col,      "", "Total colonisation (%)")
p_amf_post <- plot_amf_lesion_style(col_post, "", "Total colonisation (%)")

p_struct_arbuscules <- plot_one_structure_lesion_style(col_long, "Arbuscules")
p_struct_hyphae     <- plot_one_structure_lesion_style(col_long, "Hyphae")
p_struct_vesicles   <- plot_one_structure_lesion_style(col_long, "Vesicles")

# =============================================================================
# 14) Display
# =============================================================================
print(p_amf_all)
print(p_amf_post)

print(p_struct_arbuscules)
print(p_struct_hyphae)
print(p_struct_vesicles)

# =============================================================================
# 15) Original cross-checks maintained (UNCHANGED)
# =============================================================================
emm_total_by_tp <- col %>%
  group_by(Timepoint) %>%
  group_modify(~{
    df <- droplevels(.x)
    form <- if (nlevels(df$Pathogen) >= 2) pct_total_amf ~ AMF + Pathogen else pct_total_amf ~ AMF
    m <- lm(form, data = df)
    em <- as_tibble(emmeans(m, ~ AMF))
    ct <- as_tibble(summary(pairs(emmeans(m, ~ AMF), adjust = "tukey")))
    pval <- ct$p.value[1]
    tp <- unique(df$Timepoint)
    em %>% transmute(Timepoint = .env$tp, AMF, emmean, lower.CL, upper.CL, p_contrast = .env$pval)
  }) %>% ungroup()

cat("\n=== EMMs of total AMF by AMF within each Timepoint (with AMF contrast p) ===\n")
print(emm_total_by_tp %>%
        mutate(emmean = round(emmean, 1),
               lower.CL = round(lower.CL, 1),
               upper.CL = round(upper.CL, 1)),
      n = 30, digits = 4)

# =============================================================================
# 16) Save high-resolution plots (optional)
# =============================================================================
# ggsave("AMF_Total_LesionStyle_All.png",  p_amf_all,  width = 12, height = 6.2, dpi = 400, bg = "white")
# ggsave("AMF_Total_LesionStyle_Post.png", p_amf_post, width = 12, height = 6.2, dpi = 400, bg = "white")
# ggsave("AMF_Struct_Arbuscular_LesionStyle.png", p_struct_arbuscules, width = 12, height = 6.2, dpi = 400, bg = "white")
# ggsave("AMF_Struct_Hyphae_LesionStyle.png",     p_struct_hyphae,     width = 12, height = 6.2, dpi = 400, bg = "white")
# ggsave("AMF_Struct_Vesicular_LesionStyle.png",  p_struct_vesicles,   width = 12, height = 6.2, dpi = 400, bg = "white")

###############################################################################
# End
###############################################################################
