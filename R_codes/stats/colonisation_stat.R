###############################################################################
# AMF colonisation — SAME stats/calculations as your script
# FIXED + NEW (console, paper-style):
#   1) Before pathogen: Community I vs Community II (who has more colonisation; % diff)
#   2) Week 1 & Week 2: within each Pathogen level, Community I vs Community II
#      (who has more colonisation; % diff; Tukey-adjusted)
#   3) Pathogen effect within each AMF community at Week 1 and Week 2:
#      Present vs Absent (% change relative to Absent; Holm-adjusted)
#
# IMPORTANT FIX:
#   - Your error came from comparing ordered factor Timepoint to factor timepoint
#     inside get_cld_letters_struct(). This code compares as.character() so it works.
###############################################################################

rm(list = ls())

## 0) Libraries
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

# ----------------------- helpers for paper-style printing ---------------------
fmt_p <- function(p) {
  if (is.na(p)) return("p = NA")
  if (p < 0.001) return("p < 0.001")
  paste0("p = ", formatC(p, format = "f", digits = 3))
}
fmt_num <- function(x, d = 1) formatC(x, format = "f", digits = d)
dir_words <- function(pct) ifelse(pct >= 0, "higher", "lower")
dir_verb  <- function(pct) ifelse(pct >= 0, "increased", "decreased")

# =============================================================================
# 1) Import & Tidy Data - CORRECTED (UNCHANGED)
# =============================================================================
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
                       labels = c("Community I", "Community II")),
    Pathogen  = factor(Macrophomina, levels = c("Absent", "Present")),
    Timepoint = factor(Timepoint, levels = c("Before Pathogen", "1 week after", "2 week after"),
                       ordered = TRUE),
    total_intersections = JustHypae + Arbuscule + Vesicle + ArbusculeVes + AMFAbsent,
    pct_hyphae    = (JustHypae + Arbuscule + Vesicle + ArbusculeVes) / total_intersections * 100,
    pct_arbuscule = (Arbuscule + ArbusculeVes) / total_intersections * 100,
    pct_vesicle   = (Vesicle + ArbusculeVes) / total_intersections * 100,
    pct_total_amf = (JustHypae + Arbuscule + Vesicle + ArbusculeVes) / total_intersections * 100
  )

# =============================================================================
# 2) Diagnostics (UNCHANGED)
# =============================================================================
mod_global <- lm(pct_total_amf ~ AMF * Pathogen * Timepoint, data = col)
par(mfrow = c(2, 2)); plot(mod_global, which = c(1, 2, 3, 5), id.n = 0); par(mfrow = c(1, 1))
cat("\n=== Shapiro-Wilk (residuals of global model) ===\n"); print(shapiro.test(residuals(mod_global)))
cat("\n=== Levene's test (pct_total_amf by AMF * Pathogen * Timepoint) ===\n")
print(leveneTest(pct_total_amf ~ AMF * Pathogen * Timepoint, data = col))

# =============================================================================
# 3) Type III ANOVA (post-inoculation only) (UNCHANGED)
# =============================================================================
col_post <- filter(col, Timepoint != "Before Pathogen")
anova3 <- Anova(lm(pct_total_amf ~ AMF * Pathogen * Timepoint, data = col_post), type = "III")
cat("\n=== Type III ANOVA (post-inoculation only) ===\n"); print(anova3)

# =============================================================================
# 3b) NEW: Paper-style comparisons
# =============================================================================
cat("\n",
    "============================================================================\n",
    "PAPER-STYLE EFFECT SIZES (pct_total_amf)\n",
    "Only AMF communities included (Community I vs Community II)\n",
    "============================================================================\n", sep = "")

# --- 3b-i) Before pathogen: Community I vs Community II ---
col_before <- col %>% filter(Timepoint == "Before Pathogen")
mod_before <- lm(pct_total_amf ~ AMF, data = col_before)
em_b <- emmeans(mod_before, ~ AMF)
em_b_df <- as.data.frame(em_b)

con_b <- contrast(em_b, method = list("Community I - Community II" = c(1, -1)), adjust = "none")
con_b_df <- as.data.frame(summary(con_b, infer = TRUE))

mean_II_b <- em_b_df$emmean[em_b_df$AMF == "Community II"]
pct_IvII_b <- 100 * (con_b_df$estimate[1] / mean_II_b)

cat(sprintf(
  "Before pathogen inoculation, Community I had an estimated %s%% %s total AMF colonisation than Community II (relative to Community II mean; EMM diff = %s percentage points, SE = %s, df = %s, t = %s, %s).\n",
  fmt_num(abs(pct_IvII_b), 1),
  dir_words(pct_IvII_b),
  fmt_num(con_b_df$estimate[1], 2),
  fmt_num(con_b_df$SE[1], 2),
  fmt_num(con_b_df$df[1], 0),
  fmt_num(con_b_df$t.ratio[1], 2),
  fmt_p(con_b_df$p.value[1])
))

# --- 3b-ii) Week 1 & Week 2: Community I vs II within each Pathogen ---
tp_post_levels <- setdiff(levels(col$Timepoint), "Before Pathogen")

for (tp in tp_post_levels) {
  sub <- col %>% filter(Timepoint == tp)
  
  m_tp <- lm(pct_total_amf ~ AMF * Pathogen, data = sub)
  
  em_amf_by_path <- emmeans(m_tp, ~ AMF | Pathogen)
  em_df <- as.data.frame(em_amf_by_path)
  
  con_IvII <- contrast(
    em_amf_by_path,
    method = list("Community I - Community II" = c(1, -1)),
    by = "Pathogen",
    adjust = "tukey"
  )
  con_df <- as.data.frame(summary(con_IvII, infer = TRUE))
  
  cat("\n", "---- ", tp, " (Community I vs Community II within each pathogen level) ----\n", sep = "")
  
  for (pth in levels(col$Pathogen)) {
    subc <- con_df %>% filter(Pathogen == pth)
    
    mean_II <- em_df$emmean[em_df$Pathogen == pth & em_df$AMF == "Community II"]
    pct_IvII <- 100 * (subc$estimate[1] / mean_II)
    
    cat(sprintf(
      "At %s (%s), Community I had an estimated %s%% %s colonisation than Community II (relative to Community II mean; EMM diff = %s pp, SE = %s, df = %s, t = %s, %s; Tukey).\n",
      ifelse(tp == "1 week after","1 week post-inoculation","2 weeks post-inoculation"),
      ifelse(pth == "Absent","no pathogen","with pathogen"),
      fmt_num(abs(pct_IvII), 1),
      dir_words(pct_IvII),
      fmt_num(subc$estimate[1], 2),
      fmt_num(subc$SE[1], 2),
      fmt_num(subc$df[1], 0),
      fmt_num(subc$t.ratio[1], 2),
      fmt_p(subc$p.value[1])
    ))
  }
}

# --- 3b-iii) Pathogen effect within each community at week 1 & week 2 ---
mod_post <- lm(pct_total_amf ~ AMF * Pathogen * Timepoint, data = col_post)
em_path_within <- emmeans(mod_post, ~ Pathogen | AMF * Timepoint)

con_path <- contrast(
  em_path_within,
  method = list("Present - Absent" = c(-1, 1)),
  by = c("AMF", "Timepoint"),
  adjust = "holm"
)
con_path_df <- as.data.frame(summary(con_path, infer = TRUE))
em_path_df <- as.data.frame(em_path_within)

cat("\n---- Pathogen effect (Present vs Absent) within each community at week 1 & 2 ----\n")

for (i in seq_len(nrow(con_path_df))) {
  tp  <- as.character(con_path_df$Timepoint[i])
  amf <- as.character(con_path_df$AMF[i])
  
  mean_abs <- em_path_df$emmean[em_path_df$Timepoint == tp & em_path_df$AMF == amf & em_path_df$Pathogen == "Absent"]
  pct <- 100 * (con_path_df$estimate[i] / mean_abs)
  
  cat(sprintf(
    "At %s in %s, pathogen presence %s colonisation by an estimated %s%% compared with the no-pathogen counterpart (Present vs Absent; EMM diff = %s pp, SE = %s, df = %s, t = %s, %s; Holm).\n",
    ifelse(tp == "1 week after","1 week post-inoculation","2 weeks post-inoculation"),
    amf,
    dir_verb(pct),
    fmt_num(abs(pct), 1),
    fmt_num(con_path_df$estimate[i], 2),
    fmt_num(con_path_df$SE[i], 2),
    fmt_num(con_path_df$df[i], 0),
    fmt_num(con_path_df$t.ratio[i], 2),
    fmt_p(con_path_df$p.value[i])
  ))
}

# =============================================================================
# 4) Comprehensive Tukey HSD Analysis (UNCHANGED)
# =============================================================================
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
mod_before2 <- lm(pct_total_amf ~ AMF, data = filter(col, Timepoint == "Before Pathogen"))
tukey_before <- emmeans(mod_before2, ~ AMF) %>% pairs(adjust = "tukey")
print(tukey_before)

# =============================================================================
# 5) CLD LETTERS GENERATION (UNCHANGED)
# =============================================================================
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

# =============================================================================
# 6) Week Summaries (Tables) (UNCHANGED)
# =============================================================================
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

# =============================================================================
# 7) Structure Table (UNCHANGED)
# =============================================================================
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

# =============================================================================
# 8) Long data for COMBINED structures plot (UNCHANGED)
# =============================================================================
col_long <- col %>%
  pivot_longer(cols = c(pct_hyphae, pct_arbuscule, pct_vesicle),
               names_to = "Structure", values_to = "Percent") %>%
  mutate(
    Structure = dplyr::recode(Structure,
                              "pct_hyphae"    = "Hyphae",
                              "pct_arbuscule" = "Arbuscules",
                              "pct_vesicle"   = "Vesicles",
                              .default = Structure),
    Structure = factor(Structure, levels = c("Arbuscules", "Hyphae", "Vesicles")),
    # SAFETY: avoid ordered-vs-factor comparison bugs in later functions
    Timepoint = factor(as.character(Timepoint), levels = levels(col$Timepoint))
  )

# =============================================================================
# 9) CLD Letters for Combined Structures (FIXED)
# =============================================================================
get_cld_letters_struct <- function(dat, timepoint, structure) {
  
  sub <- dat %>%
    filter(
      as.character(Timepoint) == as.character(timepoint),
      as.character(Structure) == as.character(structure)
    )
  
  if (as.character(timepoint) == "Before Pathogen") {
    if (n_distinct(sub$AMF) > 1) {
      m <- lm(Percent ~ AMF, data = sub)
      em <- emmeans(m, ~ AMF)
      cl <- as.data.frame(cld(em, Letters = letters, type = "response"))
      
      cl_expanded <- expand.grid(
        AMF = cl$AMF,
        Pathogen = c("Absent", "Present")
      ) %>%
        left_join(cl %>% dplyr::select(AMF, .group), by = "AMF") %>%
        mutate(Timepoint = as.character(timepoint), Structure = as.character(structure))
      
      cl_expanded
    } else {
      expand.grid(
        AMF = unique(sub$AMF),
        Pathogen = c("Absent", "Present"),
        .group = "a"
      ) %>%
        mutate(Timepoint = as.character(timepoint),
               Structure = as.character(structure))
    }
  } else {
    if (n_distinct(sub$AMF) > 1 & n_distinct(sub$Pathogen) > 1) {
      m <- lm(Percent ~ AMF * Pathogen, data = sub)
      em <- emmeans(m, ~ AMF * Pathogen)
      cl <- as.data.frame(cld(em, Letters = letters, type = "response"))
      cl$Timepoint <- as.character(timepoint)
      cl$Structure <- as.character(structure)
      cl
    } else {
      expand.grid(
        AMF = unique(sub$AMF),
        Pathogen = unique(sub$Pathogen),
        .group = "a"
      ) %>%
        mutate(Timepoint = as.character(timepoint),
               Structure = as.character(structure))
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

# =============================================================================
# 10) Palette and labels (UNCHANGED)
# =============================================================================
pal_path <- c("Absent" = "ivory3", "Present" = "deeppink2")

time_labels <- c(
  "Before Pathogen" = "Before pathogen inoculation",
  "1 week after"    = "1 week post-inoculation",
  "2 week after"    = "2 weeks post-inoculation"
)

DODGE_W <- 0.80

# =============================================================================
# 11) Main AMF Plotting Function — LESION STYLE (UNCHANGED)
# =============================================================================
plot_amf_lesion_style <- function(data, title = NULL, ylab = "Percentage colonisation (%)") {
  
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
      shape = 21, size = 3.8, colour = "black", stroke = 0.9
    ) +
    
    geom_text(
      data = cld_plot,
      aes(x = AMF, y = y_pos, label = Signif,
          group = interaction(AMF, Pathogen)),
      position = position_dodge2(width = DODGE_W, preserve = "single"),
      size = 6, fontface="bold", color = "gray22", family = "Times"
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
    
    theme_pubr(base_size = 13, base_family = "Times", border = TRUE) +
    theme(
      axis.title.y       = element_text(size = 16, angle = 90, vjust = 0.5),
      axis.text.x        = element_text(size = 14, family = "Times"),
      axis.text.y        = element_text(size = 14, family = "Times", color = "gray22"),
      strip.text         = element_text(size = 14, family = "Times"),
      strip.background   = element_rect(colour = alpha("grey40", 0.35), fill = NA, linewidth = 0.7),
      panel.border       = element_rect(colour = alpha("grey40", 0.35), fill = NA, linewidth = 0.7),
      legend.position    = "top",
      panel.grid.major.y = element_line(colour = "#DDDDDD", linetype = "dotted"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor   = element_blank(),
      plot.margin        = margin(t = 8, r = 14, b = 6, l = 6)
    )
}

# =============================================================================
# 12) Combined structures — LESION STYLE (UNCHANGED)
# =============================================================================
plot_combined_structures_lesion_style <- function(data, title = NULL, ylab = "Percentage colonisation") {
  
  plot_sum <- data %>%
    group_by(Timepoint, Structure, AMF, Pathogen) %>%
    summarise(
      mean_y = mean(Percent, na.rm = TRUE),
      se_y   = sd(Percent,  na.rm = TRUE) / sqrt(dplyr::n()),
      .groups = "drop"
    )
  
  cld_plot <- cld_structures %>%
    filter(!(Timepoint == "Before Pathogen" & Pathogen == "Present")) %>%
    mutate(Signif = stringr::str_trim(Signif))
  
  ggplot() +
    geom_point(
      data = data,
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
      shape = 21, size = 3.6, colour = "black", stroke = 0.9
    ) +
    
    geom_text(
      data = cld_plot,
      aes(x = AMF, y = y_pos, label = Signif,
          group = interaction(AMF, Pathogen)),
      position = position_dodge2(width = DODGE_W, preserve = "single"),
      size = 6, fontface="bold", color = "gray22", family = "Times"
    ) +
    
    facet_grid(Structure ~ Timepoint, labeller = labeller(Timepoint = time_labels)) +
    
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
    labs(x = NULL, title = NULL) +
    
    theme_pubr(base_size = 13, base_family = "Times", border = TRUE) +
    theme(
      axis.title.y       = element_text(size = 18, angle = 90, vjust = 0.5),
      axis.text.x        = element_text(size = 14, family = "Times"),
      axis.text.y        = element_text(size = 12, family = "Times", color = "gray22"),
      strip.text         = element_text(size = 14, family = "Times"),
      strip.text.y       = element_text(angle = 270),
      strip.background   = element_rect(colour = alpha("grey40", 0.35), fill = NA, linewidth = 0.7),
      panel.border       = element_rect(colour = alpha("grey40", 0.35), fill = NA, linewidth = 0.7),
      legend.position    = "top",
      panel.grid.major.y = element_line(colour = "#DDDDDD", linetype = "dotted"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor   = element_blank(),
      plot.margin        = margin(t = 5, r = 14, b = 6, l = 6)
    )
}

## 13) Generate Plots
p_amf_violin_all   <- plot_amf_lesion_style(col, "", "Percentage colonisation (%)")
p_amf_violin_post  <- plot_amf_lesion_style(col_post, "", "Percentage colonisation (%)")
p_structures_combined <- plot_combined_structures_lesion_style(col_long, "", "Percentage colonisation")

## 14) Display
print(p_amf_violin_all)
print(p_amf_violin_post)
print(p_structures_combined)

## 15) Save high-resolution plots (optional)
# ggsave("AMF_Total_LesionStyle_All.png",  p_amf_violin_all,  width = 12, height = 6.2, dpi = 400, bg = "white")
# ggsave("AMF_Total_LesionStyle_Post.png", p_amf_violin_post, width = 12, height = 6.2, dpi = 400, bg = "white")
# ggsave("AMF_Structures_LesionStyle.png", p_structures_combined, width = 12, height = 10, dpi = 400, bg = "white")
###############################################################################
# End
###############################################################################
