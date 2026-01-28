###############################################################################
# FINAL RESULTS SCRIPT — FOLIAR PHOSPHORUS (ppm) + % sentences (biomass-style)
# + NEW: MPR (%) per Timepoint × Pathogen (printed to console)
# + NEW: How many % / fold MPR decreases with pathogen (Community I & II at 1w, 2w)
# Author: Manjeet
#
# Outputs (in /results):
#   1) foliarP_emm_by_stratum.csv
#   2) foliarP_pathogen_effect_pct.csv
#   3) foliarP_pathogen_contrasts_present_minus_absent_ppm.csv     (Holm)
#   4) foliarP_contrasts_amf_vs_noamf.csv                          (Dunnett; % + ppm)
#   5) foliarP_contrasts_I_vs_II.csv                               (Tukey post; none pre)
#   6) foliarP_results_text_ready.txt                              <-- paste into paper
#   7) Foliar_P_ppm_points_SE_MGRstyle.png (optional; set SAVE_PLOT=TRUE)
#   8) foliarP_MPR_by_timepoint_pathogen.csv                       <-- NEW
#   9) foliarP_MPR_drop_after_pathogen_by_week.csv                 <-- NEW
###############################################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(emmeans)
  library(multcomp)
  library(car)
  library(scales)
  library(ggpubr)
})

options(contrasts = c("contr.sum","contr.poly"))

# ------------------------ 0) USER SETTINGS -----------------------------------
XRF_FILE <- "XRF_data.xlsx"   # or "XRF_data.csv"
SHEET    <- 1                 # used only if Excel

wanted_levels <- c("Before Pathogen","1 week after","2 week after")
time_labels   <- c("Before Pathogen" = "Before pathogen inoculation",
                   "1 week after"    = "1 week post-inoculation",
                   "2 week after"    = "2 weeks post-inoculation")

drop_plants <- c("67","68")

# Plot options (optional)
SAVE_PLOT <- FALSE
OUT_PNG   <- "results/Foliar_P_ppm_points_SE_MGRstyle.png"
DODGE_W   <- 0.80
fill_vals <- c(Absent = "ivory2", Present = "violetred1")
BASE_FAMILY <- "Times"  # or "serif" if font warnings

dir.create("results", showWarnings = FALSE, recursive = TRUE)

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

# Standardize emmeans outputs
standardize_tbl <- function(x) {
  x <- tibble::as_tibble(x)
  if ("t.ratio" %in% names(x) && !"t" %in% names(x)) x <- dplyr::rename(x, t = t.ratio)
  if ("p.value" %in% names(x) && !"p" %in% names(x)) x <- dplyr::rename(x, p = p.value)
  x
}

# Formatting helpers (paper-style)
fmt_p <- function(p) {
  p <- suppressWarnings(as.numeric(p))[1]
  if (is.na(p)) return("p = NA")
  if (p < 0.001) "p < 0.001" else paste0("p = ", formatC(p, format = "f", digits = 3))
}
fmt_num <- function(x, d = 2) formatC(as.numeric(x), format = "f", digits = d)
fmt_pct <- function(x, d = 1) formatC(as.numeric(x), format = "f", digits = d)
dir_words <- function(pct) ifelse(as.numeric(pct) >= 0, "higher", "lower")
dir_verb  <- function(pct) ifelse(as.numeric(pct) >= 0, "increased", "decreased")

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
  dplyr::transmute(
    Plant_ID = if (!is.na(col_pid)) .data[[col_pid]] else dplyr::row_number(),
    AMF_raw  = .data[[col_amf]],
    Time_raw = .data[[col_tp]],
    Path_raw = .data[[col_path]],
    P_ppm    = suppressWarnings(as.numeric(.data[[col_p]]))
  ) %>%
  dplyr::filter(!as.character(Plant_ID) %in% drop_plants) %>%
  dplyr::mutate(
    Timepoint = standardize_timepoint(as.character(Time_raw)),
    Treatment = dplyr::recode(
      as.character(AMF_raw),
      "No AMF"      = "No AM Fungi",
      "No AM Fungi" = "No AM Fungi",
      "no_AMF"      = "No AM Fungi",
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
  dplyr::filter(Timepoint %in% wanted_levels) %>%
  dplyr::mutate(
    Treatment = factor(Treatment, levels = c("No AM Fungi","Community I","Community II")),
    Pathogen  = factor(Pathogen, levels = c("Absent","Present")),
    Timepoint = factor(Timepoint, levels = wanted_levels, ordered = TRUE)
  ) %>%
  dplyr::rename(Y = P_ppm) %>%
  dplyr::filter(is.finite(Y))

stopifnot(nrow(df) > 0)

# ------------------------ 2) MODELS ------------------------------------------
df_post <- df %>% dplyr::filter(Timepoint != "Before Pathogen")
df_before_all <- df %>% dplyr::filter(Timepoint == "Before Pathogen")

# Before pathogen: pathogen should be constant; if both levels exist, keep Absent
df_before <- if (nlevels(droplevels(df_before_all$Pathogen)) > 1) {
  df_before_all %>% dplyr::filter(Pathogen == "Absent")
} else df_before_all

stopifnot(nrow(df_post) > 0, nrow(df_before) > 0)

mod_post   <- lm(Y ~ Treatment * Pathogen * Timepoint, data = df_post)
mod_before <- lm(Y ~ Treatment, data = df_before)

# Save ANOVA tables (optional quick reference)
anova_post <- as.data.frame(car::Anova(mod_post, type = 3))
anova_post$Term <- rownames(anova_post)
write.csv(anova_post, "results/foliarP_anova_type3_post.csv", row.names = FALSE)

anova_before <- as.data.frame(car::Anova(mod_before, type = 3))
anova_before$Term <- rownames(anova_before)
write.csv(anova_before, "results/foliarP_anova_type3_before.csv", row.names = FALSE)

# ------------------------ 3) EMMs --------------------------------------------
emm_before <- emmeans(mod_before, ~ Treatment)
emm_before_tbl <- summary(emm_before) %>%
  tibble::as_tibble() %>%
  dplyr::mutate(Timepoint = "Before Pathogen", Pathogen = "Absent") %>%
  dplyr::select(Timepoint, Pathogen, Treatment, emmean, SE, df, lower.CL, upper.CL)

emm_post <- emmeans(mod_post, ~ Treatment | Timepoint * Pathogen)
emm_post_tbl <- summary(emm_post) %>%
  tibble::as_tibble() %>%
  dplyr::select(Timepoint, Pathogen, Treatment, emmean, SE, df, lower.CL, upper.CL)

emm_all <- dplyr::bind_rows(emm_before_tbl, emm_post_tbl)
readr::write_csv(emm_all, "results/foliarP_emm_by_stratum.csv")

# ------------------------ 3b) NEW: MPR (%) per Timepoint × Pathogen ----------
# MPR (%) = (Treatment EMM − No AM Fungi EMM) / No AM Fungi EMM × 100
mpr_by_stratum <- emm_all %>%
  dplyr::select(Timepoint, Pathogen, Treatment, emmean) %>%
  dplyr::left_join(
    emm_all %>%
      dplyr::filter(Treatment == "No AM Fungi") %>%
      dplyr::select(Timepoint, Pathogen, noamf_emm = emmean),
    by = c("Timepoint","Pathogen")
  ) %>%
  dplyr::mutate(
    MPR_pct = dplyr::case_when(
      Treatment == "No AM Fungi" ~ 0,
      is.na(noamf_emm) | noamf_emm == 0 ~ NA_real_,
      TRUE ~ (emmean - noamf_emm) / noamf_emm * 100
    )
  ) %>%
  dplyr::arrange(Timepoint, Pathogen, Treatment)

readr::write_csv(mpr_by_stratum, "results/foliarP_MPR_by_timepoint_pathogen.csv")

# Print MPR by timepoint and pathogen
cat("\n================ MPR (Foliar P) by Timepoint × Pathogen ================\n")
cat("MPR (%) = (Treatment EMM − No AM Fungi EMM) / No AM Fungi EMM × 100\n\n")

for (tp in wanted_levels) {
  tp_lab <- if (!is.null(time_labels[tp])) time_labels[tp] else tp
  cat(tp_lab, "\n", sep = "")
  cat(strrep("-", nchar(tp_lab)), "\n", sep = "")
  
  paths_here <- mpr_by_stratum %>%
    dplyr::filter(Timepoint == tp) %>%
    dplyr::pull(Pathogen) %>%
    unique() %>%
    as.character()
  
  for (pa in paths_here) {
    pa_lab <- dplyr::recode(pa, Absent = "No pathogen", Present = "With pathogen", .default = pa)
    cat("  ", pa_lab, "\n", sep = "")
    
    sub <- mpr_by_stratum %>%
      dplyr::filter(Timepoint == tp, Pathogen == pa) %>%
      dplyr::arrange(factor(Treatment, levels = c("No AM Fungi","Community I","Community II")))
    
    ctrl <- sub %>% dplyr::filter(Treatment == "No AM Fungi") %>% dplyr::pull(emmean)
    ctrl_txt <- if (length(ctrl) == 1) fmt_num(ctrl, 2) else "NA"
    
    for (i in seq_len(nrow(sub))) {
      rr <- sub[i, ]
      if (rr$Treatment == "No AM Fungi") {
        cat(sprintf("    %-14s : %6s%%  (control EMM=%s ppm)\n",
                    rr$Treatment, fmt_pct(rr$MPR_pct, 1), ctrl_txt))
      } else {
        cat(sprintf("    %-14s : %6s%%  (EMM=%s ppm; control=%s ppm)\n",
                    rr$Treatment, fmt_pct(rr$MPR_pct, 1),
                    fmt_num(rr$emmean, 2), ctrl_txt))
      }
    }
    cat("\n")
  }
}
cat("=======================================================================\n\n")

# ------------------------ 3c) NEW: % + fold drop in MPR after pathogen -------
# For each week (1w, 2w) and Community I/II:
#   % change in MPR = (MPR_Present - MPR_Absent) / MPR_Absent * 100
#   fold decrease   = MPR_Absent / MPR_Present (only if both > 0 and Present < Absent)

fold_note <- function(absent, present) {
  if (!is.finite(absent) || !is.finite(present)) return("Fold: NA")
  if (absent <= 0 || present <= 0) return("Fold: not defined (MPR ≤ 0 in at least one condition)")
  ratio <- present / absent
  if (!is.finite(ratio)) return("Fold: NA")
  if (abs(ratio - 1) < 1e-10) return("Fold: 1.00× (no change)")
  if (ratio < 1) return(paste0("Fold decrease: ", fmt_num(1/ratio, 2), "×"))
  paste0("Fold increase: ", fmt_num(ratio, 2), "×")
}

mpr_drop_tbl <- mpr_by_stratum %>%
  dplyr::filter(
    Timepoint %in% c("1 week after", "2 week after"),
    Treatment %in% c("Community I", "Community II"),
    Pathogen %in% c("Absent", "Present")
  ) %>%
  dplyr::select(Timepoint, Treatment, Pathogen, MPR_pct) %>%
  tidyr::pivot_wider(names_from = Pathogen, values_from = MPR_pct) %>%
  dplyr::mutate(
    pct_change = dplyr::if_else(
      is.finite(Absent) & Absent != 0 & is.finite(Present),
      (Present - Absent) / Absent * 100,
      NA_real_
    ),
    fold_decrease = dplyr::case_when(
      is.finite(Absent) & is.finite(Present) & Absent > 0 & Present > 0 & Present < Absent ~ Absent / Present,
      TRUE ~ NA_real_
    )
  ) %>%
  dplyr::arrange(Timepoint, Treatment)

readr::write_csv(mpr_drop_tbl, "results/foliarP_MPR_drop_after_pathogen_by_week.csv")

cat("\n=========== MPR drop after pathogen (Community I & II; per week) ===========\n")
cat("MPR (%) is relative to No AM Fungi within the same Timepoint × Pathogen stratum.\n\n")

for (i in seq_len(nrow(mpr_drop_tbl))) {
  rr <- mpr_drop_tbl[i, ]
  tp_lab <- if (!is.null(time_labels[rr$Timepoint])) time_labels[rr$Timepoint] else rr$Timepoint
  
  if (is.na(rr$pct_change)) {
    pct_txt <- "Percent change: NA (Absent MPR is 0/NA)"
  } else if (rr$pct_change < 0) {
    pct_txt <- paste0("Pathogen decreased MPR by ", fmt_pct(abs(rr$pct_change), 1), "%")
  } else {
    pct_txt <- paste0("Pathogen increased MPR by ", fmt_pct(abs(rr$pct_change), 1), "%")
  }
  
  cat(sprintf(
    "%s — %s: Absent=%s%%; Present=%s%%. %s. %s\n",
    tp_lab,
    rr$Treatment,
    fmt_pct(rr$Absent, 1),
    fmt_pct(rr$Present, 1),
    pct_txt,
    fold_note(rr$Absent, rr$Present)
  ))
}
cat("=========================================================================\n\n")

# ------------------------ 4) CONTRASTS / % TABLES -----------------------------

# (C) Pathogen effect within each Treatment × Timepoint (Holm) [post only]
emm_path_within <- emmeans(mod_post, ~ Pathogen | Treatment * Timepoint)
con_path <- contrast(emm_path_within, method = "revpairwise", adjust = "holm")  # Present - Absent
con_path_tbl <- summary(con_path, infer = TRUE) %>%
  standardize_tbl() %>%
  dplyr::select(Treatment, Timepoint, estimate, SE, df, t, p) %>%
  dplyr::mutate(contrast = "Present - Absent")

# add Absent mean to compute % change
abs_means <- summary(emm_path_within) %>%
  tibble::as_tibble() %>%
  dplyr::filter(Pathogen == "Absent") %>%
  dplyr::select(Treatment, Timepoint, Absent = emmean)

con_path_tbl <- con_path_tbl %>%
  dplyr::left_join(abs_means, by = c("Treatment","Timepoint")) %>%
  dplyr::mutate(pct_change = (estimate / Absent) * 100)

readr::write_csv(con_path_tbl, "results/foliarP_pathogen_contrasts_present_minus_absent_ppm.csv")

# Also a simple % change table from EMMs (post)
path_pct <- emm_post_tbl %>%
  dplyr::select(Timepoint, Pathogen, Treatment, emmean) %>%
  tidyr::pivot_wider(names_from = Pathogen, values_from = emmean) %>%
  dplyr::mutate(pct_change = (Present - Absent) / Absent * 100)

readr::write_csv(path_pct, "results/foliarP_pathogen_effect_pct.csv")

# (A) Dunnett: AMF vs No AMF within strata (before + post)
con_before_vs0 <- contrast(emm_before, method = "trt.vs.ctrl", ref = 1, adjust = "dunnett")
con_before_tbl <- summary(con_before_vs0, infer = TRUE) %>%
  tibble::as_tibble() %>%
  dplyr::mutate(Timepoint = "Before Pathogen", Pathogen = "Absent") %>%
  dplyr::rename(diff_ppm = estimate, t = t.ratio, p = p.value) %>%
  dplyr::select(Timepoint, Pathogen, contrast, diff_ppm, SE, df, t, p)

con_post_vs0 <- contrast(emm_post, method = "trt.vs.ctrl", ref = 1, adjust = "dunnett")
con_post_tbl <- summary(con_post_vs0, infer = TRUE) %>%
  tibble::as_tibble() %>%
  dplyr::rename(diff_ppm = estimate, t = t.ratio, p = p.value) %>%
  dplyr::select(Timepoint, Pathogen, contrast, diff_ppm, SE, df, t, p)

con_vs0_all <- dplyr::bind_rows(con_before_tbl, con_post_tbl)

# join No AMF EMM to compute percent vs control
noamf_means <- emm_all %>%
  dplyr::filter(Treatment == "No AM Fungi") %>%
  dplyr::select(Timepoint, Pathogen, noamf_emm = emmean)

con_vs0_all <- con_vs0_all %>%
  dplyr::left_join(noamf_means, by = c("Timepoint","Pathogen")) %>%
  dplyr::mutate(pct_vs_noamf = (diff_ppm / noamf_emm) * 100)

readr::write_csv(con_vs0_all, "results/foliarP_contrasts_amf_vs_noamf.csv")

# (B) Community I vs II within strata
con_IvII_before <- contrast(emm_before, method = list("Community I - Community II" = c(0, 1, -1)), adjust = "none")
IvII_before_tbl <- summary(con_IvII_before, infer = TRUE) %>%
  tibble::as_tibble() %>%
  dplyr::mutate(Timepoint = "Before Pathogen", Pathogen = "Absent") %>%
  dplyr::rename(diff_ppm = estimate, t = t.ratio, p = p.value) %>%
  dplyr::select(Timepoint, Pathogen, contrast, diff_ppm, SE, df, t, p)

con_IvII_post <- contrast(
  emm_post,
  method = list("Community I - Community II" = c(0, 1, -1)),
  by = c("Timepoint","Pathogen"),
  adjust = "tukey"
)
IvII_post_tbl <- summary(con_IvII_post, infer = TRUE) %>%
  tibble::as_tibble() %>%
  dplyr::rename(diff_ppm = estimate, t = t.ratio, p = p.value) %>%
  dplyr::select(Timepoint, Pathogen, contrast, diff_ppm, SE, df, t, p)

IvII_all <- dplyr::bind_rows(IvII_before_tbl, IvII_post_tbl)

# add Community II mean per stratum to compute % relative to II mean
mean_II <- emm_all %>%
  dplyr::filter(Treatment == "Community II") %>%
  dplyr::transmute(Timepoint, Pathogen, mean_II = emmean)

IvII_all <- IvII_all %>%
  dplyr::left_join(mean_II, by = c("Timepoint","Pathogen")) %>%
  dplyr::mutate(pct_rel_to_II = (diff_ppm / mean_II) * 100)

readr::write_csv(IvII_all, "results/foliarP_contrasts_I_vs_II.csv")

# ------------------------ 5) BUILD TEXT (paste-ready) -------------------------
stmt_dunnett <- function(Timepoint, Pathogen, contrast, diff_ppm, pct_vs_noamf, SE, df, t, p) {
  who <- str_trim(str_split_fixed(contrast, "-", 2)[,1])
  sprintf(
    "%s (%s), %s had an estimated %s%% %s foliar P than the No AMF control (EMM diff = %s ppm, SE = %s, df = %s, t = %s, %s; Dunnett).",
    Timepoint, Pathogen, who,
    fmt_pct(abs(pct_vs_noamf), 1), dir_words(pct_vs_noamf),
    fmt_num(diff_ppm, 2), fmt_num(SE, 2), fmt_num(df, 0), fmt_num(t, 2), fmt_p(p)
  )
}

stmt_IvII <- function(Timepoint, Pathogen, diff_ppm, pct_rel_to_II, SE, df, t, p) {
  sprintf(
    "%s (%s), Community I was an estimated %s%% %s than Community II (relative to Community II mean; EMM diff = %s ppm, SE = %s, df = %s, t = %s, %s; Tukey where applicable).",
    Timepoint, Pathogen,
    fmt_pct(abs(pct_rel_to_II), 1), dir_words(pct_rel_to_II),
    fmt_num(diff_ppm, 2), fmt_num(SE, 2), fmt_num(df, 0), fmt_num(t, 2), fmt_p(p)
  )
}

stmt_path_pct <- function(Timepoint, Treatment, pct_change, Absent, Present) {
  sprintf(
    "%s, within %s, pathogen presence %s foliar P by %s%% (Absent EMM = %s ppm; Present EMM = %s ppm).",
    Timepoint, Treatment, dir_verb(pct_change), fmt_pct(abs(pct_change), 1),
    fmt_num(Absent, 2), fmt_num(Present, 2)
  )
}

stmt_path_ppm <- function(Timepoint, Treatment, estimate, pct_change, SE, df, t, p) {
  sprintf(
    "%s, within %s, pathogen changed foliar P by %s ppm (Present − Absent), corresponding to %s%% (%s; Holm-adjusted).",
    Timepoint, Treatment,
    fmt_num(estimate, 2),
    fmt_pct(pct_change, 1),
    paste0("SE = ", fmt_num(SE, 2), ", df = ", fmt_num(df, 0), ", t = ", fmt_num(t, 2), ", ", fmt_p(p))
  )
}

# Sentences
sent_dunnett <- con_vs0_all %>%
  dplyr::arrange(Timepoint, Pathogen, contrast) %>%
  dplyr::mutate(sentence = purrr::pmap_chr(
    dplyr::select(., Timepoint, Pathogen, contrast, diff_ppm, pct_vs_noamf, SE, df, t, p),
    function(Timepoint, Pathogen, contrast, diff_ppm, pct_vs_noamf, SE, df, t, p) {
      stmt_dunnett(Timepoint, Pathogen, contrast, diff_ppm, pct_vs_noamf, SE, df, t, p)
    }
  )) %>%
  dplyr::pull(sentence)

sent_IvII <- IvII_all %>%
  dplyr::arrange(Timepoint, Pathogen) %>%
  dplyr::mutate(sentence = purrr::pmap_chr(
    dplyr::select(., Timepoint, Pathogen, diff_ppm, pct_rel_to_II, SE, df, t, p),
    function(Timepoint, Pathogen, diff_ppm, pct_rel_to_II, SE, df, t, p) {
      stmt_IvII(Timepoint, Pathogen, diff_ppm, pct_rel_to_II, SE, df, t, p)
    }
  )) %>%
  dplyr::pull(sentence)

sent_path_pct <- path_pct %>%
  dplyr::arrange(Timepoint, Treatment) %>%
  dplyr::mutate(sentence = purrr::pmap_chr(
    dplyr::select(., Timepoint, Treatment, pct_change, Absent, Present),
    function(Timepoint, Treatment, pct_change, Absent, Present) {
      stmt_path_pct(Timepoint, Treatment, pct_change, Absent, Present)
    }
  )) %>%
  dplyr::pull(sentence)

sent_path_ppm <- con_path_tbl %>%
  dplyr::arrange(Timepoint, Treatment) %>%
  dplyr::mutate(sentence = purrr::pmap_chr(
    dplyr::select(., Timepoint, Treatment, estimate, pct_change, SE, df, t, p),
    function(Timepoint, Treatment, estimate, pct_change, SE, df, t, p) {
      stmt_path_ppm(Timepoint, Treatment, estimate, pct_change, SE, df, t, p)
    }
  )) %>%
  dplyr::pull(sentence)

out_text <- c(
  "RESULTS (text-ready) — Foliar Phosphorus (ppm)",
  "===============================================",
  "",
  "A) AMF effects relative to No AMF (Dunnett; % with ppm in brackets)",
  "------------------------------------------------------------",
  sent_dunnett,
  "",
  "B) Community I vs Community II (relative to Community II mean; Tukey post)",
  "------------------------------------------------------------",
  sent_IvII,
  "",
  "C) Pathogen sensitivity (% change from EMMs; Present vs Absent within Treatment)",
  "------------------------------------------------------------",
  sent_path_pct,
  "",
  "C2) Pathogen contrasts with Holm-adjusted p-values (Present − Absent; ppm and %)",
  "------------------------------------------------------------",
  sent_path_ppm
)

writeLines(out_text, "results/foliarP_results_text_ready.txt")
cat("\nWrote: results/foliarP_results_text_ready.txt\n")
cat("Preview (first ~35 lines):\n\n")
cat(paste(head(out_text, 35), collapse = "\n"), "\n")

# ------------------------ 6) OPTIONAL PLOT (your style) -----------------------
if (isTRUE(SAVE_PLOT)) {
  
  sum_df <- df %>%
    dplyr::group_by(Timepoint, Treatment, Pathogen) %>%
    dplyr::summarise(
      n = dplyr::n(),
      mean_Y = mean(Y, na.rm = TRUE),
      se_Y   = ifelse(n > 1, sd(Y, na.rm = TRUE) / sqrt(n), 0),
      .groups = "drop"
    )
  
  # CLD (same approach as you used)
  run_type3_and_cld <- function(formula, data, specs, labels) {
    m  <- lm(formula, data = data)
    cl <- multcomp::cld(
      emmeans::emmeans(m, specs),
      adjust  = "tukey",
      Letters = letters
    )
    as.data.frame(cl) %>%
      dplyr::rename(Signif = .group) %>%
      dplyr::mutate(!!!labels)
  }
  
  base_df <- df %>% dplyr::filter(Timepoint == "Before Pathogen", Pathogen == "Absent")
  cld0 <- run_type3_and_cld(
    Y ~ Treatment, base_df,
    specs  = ~ Treatment,
    labels = list(Pathogen = "Absent", Timepoint = "Before Pathogen")
  )
  
  post_levels <- setdiff(levels(df$Timepoint), "Before Pathogen")
  cld_post <- purrr::map_dfr(post_levels, function(tp) {
    dd <- df %>% dplyr::filter(Timepoint == tp)
    run_type3_and_cld(
      Y ~ Treatment * Pathogen, dd,
      specs  = ~ Treatment * Pathogen,
      labels = list(Timepoint = tp)
    )
  })
  
  cld_all <- dplyr::bind_rows(cld0, cld_post)
  
  tp_offset <- df %>%
    dplyr::group_by(Timepoint) %>%
    dplyr::summarise(rng = max(Y, na.rm = TRUE) - min(Y, na.rm = TRUE), .groups = "drop") %>%
    dplyr::mutate(offset = pmax(25, 0.06 * rng))
  
  cld_plot_df <- cld_all %>%
    dplyr::mutate(Signif = gsub("\\s+", "", Signif)) %>%
    dplyr::left_join(sum_df, by = c("Timepoint","Treatment","Pathogen")) %>%
    dplyr::left_join(tp_offset, by = "Timepoint") %>%
    dplyr::mutate(y_pos = mean_Y + se_Y + offset)
  
  y_lo <- 0
  y_hi <- max(df$Y, na.rm = TRUE) + max(tp_offset$offset, na.rm = TRUE) * 2
  
  p <- ggplot(df, aes(x = Treatment, y = Y)) +
    geom_point(
      aes(fill = Pathogen, group = interaction(Treatment, Pathogen)),
      position = position_jitterdodge(jitter.width = 0.10, dodge.width = DODGE_W),
      shape = 21, size = 2, alpha = 0.45,
      colour = "black", stroke = 0.00
    ) +
    geom_errorbar(
      data = sum_df,
      inherit.aes = FALSE,
      aes(x = Treatment, ymin = mean_Y - se_Y, ymax = mean_Y + se_Y,
          group = interaction(Treatment, Pathogen)),
      position = position_dodge(width = DODGE_W),
      width = 0.20, linewidth = 0.7, colour = "black"
    ) +
    geom_point(
      data = sum_df,
      inherit.aes = FALSE,
      aes(x = Treatment, y = mean_Y, fill = Pathogen,
          group = interaction(Treatment, Pathogen)),
      position = position_dodge(width = DODGE_W),
      shape = 21, size = 3.2, colour = "black", stroke = 0.7
    ) +
    geom_text(
      data = cld_plot_df,
      inherit.aes = FALSE,
      aes(x = Treatment, y = y_pos + 10, label = Signif,
          group = interaction(Treatment, Pathogen)),
      position = position_dodge2(width = DODGE_W, preserve = "single"),
      vjust = 0.1, size = 4.5, color = "gray22",
      fontface = "bold", family = BASE_FAMILY
    ) +
    facet_wrap(
      ~ factor(Timepoint, levels = wanted_levels, labels = time_labels[wanted_levels]),
      nrow = 1, scales = "fixed"
    ) +
    scale_fill_manual(values = fill_vals, name = NULL,
                      labels = c(Absent = "No pathogen", Present = "With pathogen")) +
    coord_cartesian(ylim = c(y_lo, y_hi)) +
    scale_y_continuous(breaks = pretty_breaks(6),
                       expand = expansion(mult = c(0.05, 0.22))) +
    labs(x = "", y = expression(Phosphorus~"(ppm)")) +
    theme_pubr(base_size = 13, base_family = BASE_FAMILY, border = TRUE) +
    theme(
      axis.text.x        = element_text(angle = 25, hjust = 1, vjust = 1, size = 14),
      axis.text.y        = element_text(size = 14, color = "gray22"),
      axis.title         = element_text(size = 15, margin = margin(r = 8)),
      strip.text         = element_text(size = 14),
      strip.background   = element_rect(colour = scales::alpha("grey40", 0.35),
                                        fill = NA, linewidth = 0.7),
      panel.border       = element_rect(colour = scales::alpha("grey40", 0.35),
                                        fill = NA, linewidth = 0.7),
      legend.position    = "top",
      legend.title       = element_blank(),
      legend.text        = element_text(size = 15),
      panel.grid.major.y = element_line(colour = "#DDDDDD", linetype = "dotted"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor   = element_blank(),
      panel.spacing.x    = unit(0.9, "lines"),
      plot.margin        = margin(t = 8, r = 14, b = 6, l = 6)
    )
  
  print(p)
  ggsave(OUT_PNG, p, width = 12, height = 6.2, dpi = 400, bg = "white")
  cat("\nSaved plot: ", OUT_PNG, "\n", sep = "")
}
