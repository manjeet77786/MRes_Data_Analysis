# =============================================================================
# Foliar Phosphorus (ppm)
# - SAME data cleaning + plot style as your script
# - NEW: console sentences for % differences (like biomass script)
#   A) AMF vs No AMF within each Timepoint × Pathogen (1w & 2w): Dunnett
#   B) Community I vs Community II within each Timepoint × Pathogen (1w & 2w): Tukey
#   C) Pathogen Present vs Absent within each Treatment × Timepoint (1w & 2w): Holm
#   D) Before Pathogen (Pathogen constant): Dunnett + I vs II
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
})
options(contrasts = c("contr.sum","contr.poly"))

# ------------------------ 0) USER SETTINGS -----------------------------------
XRF_FILE <- "XRF_data.xlsx"   # or "XRF_data.csv"
SHEET    <- 1                 # used only if Excel

wanted_levels <- c("Before Pathogen","1 week after","2 week after")
time_labels   <- c("Before Pathogen" = "Before pathogen inoculation",
                   "1 week after"    = "1 week post-inoculation",
                   "2 week after"    = "2 weeks post-inoculation")

DODGE_W <- 0.80

fill_vals  <- c(Absent = "ivory2", Present = "violetred1")
BASE_FAMILY <- "Times"  # change to "serif" if Windows font warnings

drop_plants <- c("67","68")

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
    P_ppm    = suppressWarnings(as.numeric(.data[[col_p]]))
  ) %>%
  filter(!as.character(Plant_ID) %in% drop_plants) %>%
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
    Timepoint = factor(Timepoint, levels = wanted_levels, ordered = TRUE)
  ) %>%
  rename(Y = P_ppm) %>%
  filter(is.finite(Y))

# ------------------------ 2) MODELS (for stats + printing) -------------------
df_post   <- df %>% filter(Timepoint != "Before Pathogen")
df_before <- df %>% filter(Timepoint == "Before Pathogen")

mod_post   <- lm(Y ~ Treatment * Pathogen * Timepoint, data = df_post)
mod_before <- lm(Y ~ Treatment, data = df_before)

cat("\nType-III ANOVA for Post-Inoculation timepoints (Foliar P):\n")
print(car::Anova(mod_post, type = 3))

cat("\nType-III ANOVA for Before Pathogen timepoint (Foliar P):\n")
print(car::Anova(mod_before, type = 3))

# ------------------------ 2b) PAPER-STYLE % COMPARISONS ----------------------
fmt_p <- function(p) {
  if (is.na(p)) return("p = NA")
  if (p < 0.001) return("p < 0.001")
  paste0("p = ", formatC(p, format = "f", digits = 3))
}
fmt_num <- function(x, d = 1) formatC(x, format = "f", digits = d)
dir_words <- function(pct) ifelse(pct >= 0, "higher", "lower")
dir_verb  <- function(pct) ifelse(pct >= 0, "increased", "decreased")

print_amf_contrasts_by_tp_path <- function(mod_before, mod_post, dat_all, response_label) {
  cat("\n",
      "====================================================================\n",
      "AMF community effects (percent differences) — ", response_label, "\n",
      "Within each timepoint (and within each pathogen level post-inoculation)\n",
      "====================================================================\n", sep = "")
  
  # ---- BEFORE PATHOGEN ----
  em_b <- emmeans(mod_before, ~ Treatment)
  em_b_df <- as.data.frame(em_b)
  
  # Dunnett: (Community I vs No AMF) and (Community II vs No AMF)
  con_b_vs0 <- contrast(
    em_b, method = "trt.vs.ctrl",
    ref = which(levels(dat_all$Treatment) == "No AM Fungi"),
    adjust = "dunnett"
  )
  con_b_df <- as.data.frame(summary(con_b_vs0, infer = TRUE))
  base0_b <- em_b_df$emmean[em_b_df$Treatment == "No AM Fungi"]
  
  for (i in seq_len(nrow(con_b_df))) {
    trt <- gsub(" - No AM Fungi", "", con_b_df$contrast[i], fixed = TRUE)
    pct <- 100 * (con_b_df$estimate[i] / base0_b)
    
    cat(sprintf(
      "Before pathogen inoculation, %s had an estimated %s%% %s foliar P than the No AMF control (EMM diff = %s ppm, SE = %s, df = %s, t = %s, %s; Dunnett).\n",
      trt,
      fmt_num(abs(pct), 1),
      dir_words(pct),
      fmt_num(con_b_df$estimate[i], 2),
      fmt_num(con_b_df$SE[i], 2),
      fmt_num(con_b_df$df[i], 0),
      fmt_num(con_b_df$t.ratio[i], 2),
      fmt_p(con_b_df$p.value[i])
    ))
  }
  
  # Community I vs Community II (pre)
  con_b_IvII <- contrast(
    em_b,
    method = list("Community I - Community II" = c(0, 1, -1)),
    adjust = "none"
  )
  con_b_IvII_df <- as.data.frame(summary(con_b_IvII, infer = TRUE))
  mean_II_b <- em_b_df$emmean[em_b_df$Treatment == "Community II"]
  pct_IvII_b <- 100 * (con_b_IvII_df$estimate[1] / mean_II_b)
  
  cat(sprintf(
    "Before pathogen inoculation, Community I was an estimated %s%% %s than Community II (relative to Community II mean; EMM diff = %s ppm, SE = %s, df = %s, t = %s, %s).\n",
    fmt_num(abs(pct_IvII_b), 1),
    dir_words(pct_IvII_b),
    fmt_num(con_b_IvII_df$estimate[1], 2),
    fmt_num(con_b_IvII_df$SE[1], 2),
    fmt_num(con_b_IvII_df$df[1], 0),
    fmt_num(con_b_IvII_df$t.ratio[1], 2),
    fmt_p(con_b_IvII_df$p.value[1])
  ))
  
  # ---- POST (1w & 2w): within Timepoint × Pathogen ----
  em_p <- emmeans(mod_post, ~ Treatment | Timepoint * Pathogen)
  em_p_df <- as.data.frame(em_p)
  
  # Dunnett vs No AMF within each Timepoint×Pathogen
  con_p_vs0 <- contrast(
    em_p, method = "trt.vs.ctrl",
    ref = which(levels(dat_all$Treatment) == "No AM Fungi"),
    adjust = "dunnett"
  )
  con_p_df <- as.data.frame(summary(con_p_vs0, infer = TRUE))
  
  # Community I vs II within each Timepoint×Pathogen (Tukey)
  con_p_IvII <- contrast(
    em_p,
    method = list("Community I - Community II" = c(0, 1, -1)),
    by = c("Timepoint", "Pathogen"),
    adjust = "tukey"
  )
  con_p_IvII_df <- as.data.frame(summary(con_p_IvII, infer = TRUE))
  
  tp_post <- setdiff(levels(dat_all$Timepoint), "Before Pathogen")
  
  for (tp in tp_post) {
    for (pth in levels(dat_all$Pathogen)) {
      
      cat("\n", "---- ", time_labels[tp], " | ",
          ifelse(pth == "Absent", "No pathogen", "With pathogen"),
          " ----\n", sep = "")
      
      base0 <- em_p_df$emmean[em_p_df$Timepoint == tp & em_p_df$Pathogen == pth & em_p_df$Treatment == "No AM Fungi"]
      
      # Comm I/II vs No AMF
      sub <- con_p_df %>% dplyr::filter(Timepoint == tp, Pathogen == pth)
      for (i in seq_len(nrow(sub))) {
        trt <- gsub(" - No AM Fungi", "", sub$contrast[i], fixed = TRUE)
        pct <- 100 * (sub$estimate[i] / base0)
        
        cat(sprintf(
          "At %s (%s), %s had an estimated %s%% %s foliar P than the No AMF control (EMM diff = %s ppm, SE = %s, df = %s, t = %s, %s; Dunnett).\n",
          time_labels[tp],
          ifelse(pth == "Absent", "no pathogen", "with pathogen"),
          trt,
          fmt_num(abs(pct), 1),
          dir_words(pct),
          fmt_num(sub$estimate[i], 2),
          fmt_num(sub$SE[i], 2),
          fmt_num(sub$df[i], 0),
          fmt_num(sub$t.ratio[i], 2),
          fmt_p(sub$p.value[i])
        ))
      }
      
      # Community I vs Community II
      sub2 <- con_p_IvII_df %>% dplyr::filter(Timepoint == tp, Pathogen == pth)
      mean_II <- em_p_df$emmean[em_p_df$Timepoint == tp & em_p_df$Pathogen == pth & em_p_df$Treatment == "Community II"]
      pct_IvII <- 100 * (sub2$estimate[1] / mean_II)
      
      cat(sprintf(
        "At %s (%s), Community I was an estimated %s%% %s than Community II (relative to Community II mean; EMM diff = %s ppm, SE = %s, df = %s, t = %s, %s; Tukey).\n",
        time_labels[tp],
        ifelse(pth == "Absent", "no pathogen", "with pathogen"),
        fmt_num(abs(pct_IvII), 1),
        dir_words(pct_IvII),
        fmt_num(sub2$estimate[1], 2),
        fmt_num(sub2$SE[1], 2),
        fmt_num(sub2$df[1], 0),
        fmt_num(sub2$t.ratio[1], 2),
        fmt_p(sub2$p.value[1])
      ))
    }
  }
}

print_pathogen_vs_no_pathogen_by_treatment <- function(mod_post, dat_all, response_label) {
  cat("\n",
      "====================================================================\n",
      "Pathogen effect within each treatment (Present vs Absent)\n",
      "1w and 2w — ", response_label, "\n",
      "====================================================================\n", sep = "")
  
  em <- emmeans(mod_post, ~ Pathogen | Treatment * Timepoint)
  em_df <- as.data.frame(em)
  
  con <- contrast(
    em,
    method = list("Present - Absent" = c(-1, 1)),
    by = c("Treatment", "Timepoint"),
    adjust = "holm"
  )
  con_df <- as.data.frame(summary(con, infer = TRUE)) %>%
    dplyr::filter(Timepoint != "Before Pathogen")
  
  for (i in seq_len(nrow(con_df))) {
    tp  <- as.character(con_df$Timepoint[i])
    trt <- as.character(con_df$Treatment[i])
    
    mean_abs <- em_df$emmean[em_df$Timepoint == tp & em_df$Treatment == trt & em_df$Pathogen == "Absent"]
    pct <- 100 * (con_df$estimate[i] / mean_abs)
    
    cat(sprintf(
      "At %s in %s, pathogen presence %s foliar P by an estimated %s%% compared with the no-pathogen counterpart (Present vs Absent; EMM diff = %s ppm, SE = %s, df = %s, t = %s, %s; Holm).\n",
      time_labels[tp],
      trt,
      dir_verb(pct),
      fmt_num(abs(pct), 1),
      fmt_num(con_df$estimate[i], 2),
      fmt_num(con_df$SE[i], 2),
      fmt_num(con_df$df[i], 0),
      fmt_num(con_df$t.ratio[i], 2),
      fmt_p(con_df$p.value[i])
    ))
  }
}

# ---- RUN printing ----
print_amf_contrasts_by_tp_path(
  mod_before = mod_before,
  mod_post   = mod_post,
  dat_all    = df,
  response_label = "Foliar phosphorus (ppm)"
)

print_pathogen_vs_no_pathogen_by_treatment(
  mod_post = mod_post,
  dat_all  = df,
  response_label = "Foliar phosphorus (ppm)"
)

# ------------------------ 2c) CLDs (kept as your approach) -------------------
run_type3_and_cld <- function(formula, data, specs, labels) {
  m  <- lm(formula, data = data)
  print(car::Anova(m, type = 3))
  cl <- multcomp::cld(
    emmeans::emmeans(m, specs),
    adjust  = "tukey",
    Letters = letters
  )
  as.data.frame(cl) %>%
    dplyr::rename(Signif = .group) %>%
    dplyr::mutate(!!!labels)
}

# Before Pathogen (only Absent)
base_df <- df %>% filter(Timepoint == "Before Pathogen")
cld0 <- run_type3_and_cld(
  Y ~ Treatment, base_df,
  specs  = ~ Treatment,
  labels = list(Pathogen = "Absent", Timepoint = "Before Pathogen")
)

# Post timepoints: Treatment * Pathogen
post_levels <- setdiff(levels(df$Timepoint), "Before Pathogen")
cld_post <- purrr::map_dfr(post_levels, function(tp) {
  dd <- df %>% filter(Timepoint == tp)
  run_type3_and_cld(
    Y ~ Treatment * Pathogen, dd,
    specs  = ~ Treatment * Pathogen,
    labels = list(Timepoint = tp)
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

# ------------------------ 4) Plot style settings (MATCH MGR) ------------------
xguide_single_line <- scale_x_discrete(guide = guide_axis(n.dodge = 1))

# ------------------------ 5) PLOT (your MGR styling) --------------------------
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
  
  labs(x = "", y = expression(Phosphorus~"(ppm)")) +
  
  theme_pubr(base_size = 13, base_family = BASE_FAMILY, border = TRUE) +
  theme(
    axis.text.x        = element_text(angle = 25, hjust = 1,
                                      vjust = 1,  size = 14, family = BASE_FAMILY),
    axis.text.y        = element_text(size = 14, family = BASE_FAMILY,
                                      color = "gray22"),
    axis.title         = element_text(size = 15, family = BASE_FAMILY,
                                      margin = margin(r = 8)),
    strip.text         = element_text(size = 14, family = BASE_FAMILY),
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
    legend.position    = "top",
    legend.title       = element_blank(),
    legend.text        = element_text(size = 15, family = BASE_FAMILY),
    legend.spacing.x   = unit(8, "pt"),
    panel.grid.major.y = element_line(colour = "#DDDDDD", linetype = "dotted"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    panel.spacing.x    = unit(0.9, "lines"),
    plot.margin        = margin(t = 8, r = 14, b = 6, l = 6)
  )

print(p)

# ggsave("Foliar_P_ppm_points_SE_MGRstyle.png", p,
#        width = 12, height = 6.2, dpi = 400, bg = "white")
