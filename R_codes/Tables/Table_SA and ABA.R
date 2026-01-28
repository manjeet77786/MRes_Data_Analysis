###############################################################################
# GCMS hormones (SA, ABA) → Table-S2-style summary (NO PLOTS), publication-ready
# UPDATED to match your *latest biomass* aesthetics + “reviewer-safe” headers.
#
# MODELS (NO CHANGE):
#   - Before pathogen:        Concentration ~ Treatment
#   - 1 WPI & 2 WPI (post):   Concentration ~ Treatment * Pathogen
#
# REPORTS (per Hormone × Timepoint):
#   A) Type-III tests: Treatment; (post) Pathogen; Treatment×Pathogen
#   B) Planned contrasts vs No AM fungi:
#        - Before pathogen: overall
#        - Post: within each Pathogen level (Absent, Present)
#      + Planned interaction contrasts (diff-in-diff vs No AM fungi)
#
# Robust (HC3):
#   - Type-III: car::Anova(..., white.adjust="hc3") when supported
#   - Contrasts: sandwich::vcovHC(type="HC3") when available
#
# OUTPUTS (OUT_DIR):
#   - Table_S2_GCMS_Hormones_CommunityContrasts.csv
#   - Table_S2_GCMS_Hormones_CommunityContrasts.xlsx   (if openxlsx installed)
#   - Table_S2_GCMS_Hormones_CommunityContrasts.docx   (Word; officer+flextable)
#
# NOTES:
#   - NO caption added (you will add manually).
#   - Blank / not-applicable F and P cells are grey-filled (pre-inoculation Pathogen terms).
###############################################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(car)
  library(dplyr)
  library(emmeans)
  library(tibble)
  library(purrr)
})

options(contrasts = c("contr.sum","contr.poly"))

# ======================= USER SETTINGS =======================================
GCMS_FILE   <- "GCMS data.xlsx"
drop_plants <- c(67, 68)

wanted_levels <- c("Before Pathogen","1 week after","2 week after")

# compact body labels (less wrapping)
tp_labels <- c(
  "Before Pathogen" = "Pre-inoculation",
  "1 week after"    = "1 WPI",
  "2 week after"    = "2 WPI"
)

OUT_DIR <- "results"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# HC3 robust for BOTH Type-III and contrasts (match biomass/phosphorus)
USE_HC3 <- TRUE

# ---- Word table settings (match biomass) ----
LANDSCAPE_DOCX <- TRUE
BASE_FONT      <- "Arial"
BASE_SIZE_PT   <- 9.0
FOOTNOTE_PT    <- 8.25
BOLD_P_CUTOFF  <- 0.05

# Grey fill for blank / not-applicable cells
BLANK_BG <- "#F0F0F0"

FOOTNOTE_1 <- "Test statistics are reported as F with numerator and denominator degrees of freedom."
FOOTNOTE_3 <- paste0("Significant effects (P < ", BOLD_P_CUTOFF, ") are in bold.")

if (USE_HC3 && !requireNamespace("sandwich", quietly = TRUE)) {
  stop("Package 'sandwich' is required for HC3 contrasts. Install with install.packages('sandwich').")
}

# ======================= 1) READ + TIDY ======================================
stopifnot(file.exists(GCMS_FILE))
GCMS_raw <- readxl::read_excel(GCMS_FILE)

names(GCMS_raw) <- trimws(names(GCMS_raw))
GCMS_raw[] <- lapply(GCMS_raw, function(x) if (is.character(x)) trimws(x) else x)

pick_first <- function(nms, candidates) {
  hit <- candidates[candidates %in% nms]
  if (length(hit) == 0) NA_character_ else hit[1]
}

nms <- names(GCMS_raw)

# --- detect SA/ABA columns (same logic; broadened a bit safely) ---
col_sa  <- pick_first(nms, c("SA Final Conc.", "SA-Methyl Final Conc.", "SA Final Conc", "SA-Methyl Final Conc", "SA"))
col_aba <- pick_first(nms, c("ABA Final Conc.", "ABA Final Conc", "ABA", "ABA Final"))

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

gcms_dat <- GCMS_raw %>%
  transmute(
    Plant_ID  = suppressWarnings(as.integer(Plant_ID)),
    Treatment = as.character(AMF),
    Timepoint = as.character(Timepoint),
    Pathogen  = as.character(Macrophomina),
    SA        = suppressWarnings(as.numeric(.data[[col_sa]])),
    ABA       = suppressWarnings(as.numeric(.data[[col_aba]]))
  ) %>%
  mutate(
    Treatment = case_when(
      Treatment %in% c("No AMF","No AM","No AM fungi","No AM Fungi","No AMF ") ~ "No AM Fungi",
      Treatment %in% c("AM_1","AM1","AM 1") ~ "Community I",
      Treatment %in% c("AM_2","AM2","AM 2") ~ "Community II",
      TRUE ~ Treatment
    ),
    Pathogen  = trimws(Pathogen),
    Timepoint = trimws(Timepoint)
  ) %>%
  filter(!Plant_ID %in% drop_plants) %>%
  filter(Timepoint %in% wanted_levels) %>%
  mutate(
    Treatment = factor(Treatment, levels = c("No AM Fungi","Community I","Community II")),
    Pathogen  = factor(Pathogen,  levels = c("Absent","Present")),
    Timepoint = factor(Timepoint, levels = wanted_levels, ordered = TRUE)
  ) %>%
  droplevels()

# Long: one row per Plant_ID × Hormone
long_gcms <- gcms_dat %>%
  pivot_longer(cols = c(SA, ABA), names_to = "Hormone_raw", values_to = "Concentration") %>%
  mutate(
    Hormone = factor(Hormone_raw,
                     levels = c("SA","ABA"),
                     labels = c("Salicylic acid","Abscisic acid"))
  ) %>%
  filter(is.finite(Concentration)) %>%
  droplevels()

# ======================= 2) HELPERS ==========================================
fmt_p <- function(p) {
  if (is.na(p)) return(NA_character_)
  if (p < 0.001) return("<0.001")
  sprintf("%.3f", p)
}
fmt_f <- function(f) {
  if (is.na(f)) return(NA_character_)
  sprintf("%.2f", f)
}
fmt_df <- function(x) {
  if (is.na(x)) return(NA_integer_)
  as.integer(round(as.numeric(x)))
}
make_F_cell <- function(df1, df2, fval) {
  if (is.na(df1) || is.na(df2) || is.na(fval)) return(NA_character_)
  paste0("F(", fmt_df(df1), ", ", fmt_df(df2), ") ", fmt_f(fval))
}
p_to_num <- function(x) {
  if (is.na(x) || x == "") return(NA_real_)
  x <- trimws(x)
  if (grepl("^<", x)) return(as.numeric(sub("^<", "", x)))
  suppressWarnings(as.numeric(x))
}

hc3_supported_by_car <- function() {
  dd <- data.frame(Y = rnorm(10), x = gl(2, 5))
  m  <- lm(Y ~ x, data = dd)
  out <- tryCatch(car::Anova(m, type = 3, white.adjust = "hc3"),
                  error = function(e) e)
  !inherits(out, "error")
}
HC3_SUPPORTED_CAR <- hc3_supported_by_car()

hc3_supported_by_sandwich <- function() {
  if (!requireNamespace("sandwich", quietly = TRUE)) return(FALSE)
  dd <- data.frame(Y = rnorm(10), x = gl(2, 5))
  m  <- lm(Y ~ x, data = dd)
  out <- tryCatch(sandwich::vcovHC(m, type = "HC3"), error = function(e) NULL)
  !is.null(out)
}
HC3_SUPPORTED_SANDWICH <- hc3_supported_by_sandwich()

get_vcov_for_emm <- function(model, want_hc3 = TRUE) {
  if (!want_hc3) return(vcov(model))
  if (HC3_SUPPORTED_SANDWICH) return(sandwich::vcovHC(model, type = "HC3"))
  vcov(model)
}

# record what happened by timepoint (for FOOTNOTE_2)
HC3_USED_CAR_BY_TP <- setNames(rep(NA, length(wanted_levels)), wanted_levels)
HC3_USED_EMM_BY_TP <- setNames(rep(NA, length(wanted_levels)), wanted_levels)

safe_type3_record <- function(model, use_hc3 = TRUE, tp_tag = NA_character_) {
  if (!use_hc3) {
    if (!is.na(tp_tag)) HC3_USED_CAR_BY_TP[tp_tag] <<- FALSE
    return(suppressMessages(car::Anova(model, type = 3)))
  }
  if (!HC3_SUPPORTED_CAR) {
    if (!is.na(tp_tag)) HC3_USED_CAR_BY_TP[tp_tag] <<- FALSE
    return(suppressMessages(car::Anova(model, type = 3)))
  }
  out <- tryCatch(
    suppressMessages(car::Anova(model, type = 3, white.adjust = "hc3")),
    error = function(e) NULL
  )
  used_now <- !is.null(out)
  if (!is.na(tp_tag)) HC3_USED_CAR_BY_TP[tp_tag] <<- used_now
  if (is.null(out)) suppressMessages(car::Anova(model, type = 3)) else out
}

extract_term <- function(an_obj, model, term) {
  a <- as.data.frame(an_obj)
  a$term <- rownames(a)
  
  if (!term %in% a$term) {
    return(tibble(df1 = NA_real_, df2 = model$df.residual, F = NA_real_, P = NA_real_))
  }
  
  df_col <- intersect(c("Df"), names(a))
  f_col  <- intersect(c("F value", "F", "Chisq"), names(a))
  p_col  <- intersect(c("Pr(>F)", "Pr(>Chisq)"), names(a))
  
  df1 <- if (length(df_col) == 1) a[a$term == term, df_col] else NA_real_
  f   <- if (length(f_col)  == 1) a[a$term == term, f_col]  else NA_real_
  p   <- if (length(p_col)  == 1) a[a$term == term, p_col]  else NA_real_
  
  tibble(df1 = as.numeric(df1), df2 = model$df.residual, F = as.numeric(f), P = as.numeric(p))
}

contrast_to_FP <- function(ctr_row) {
  if (is.null(ctr_row) || nrow(ctr_row) < 1) {
    return(tibble(df1 = NA_real_, df2 = NA_real_, F = NA_real_, P = NA_real_))
  }
  tval <- suppressWarnings(as.numeric(ctr_row$t.ratio[1]))
  df2  <- suppressWarnings(as.numeric(ctr_row$df[1]))
  pval <- suppressWarnings(as.numeric(ctr_row$p.value[1]))
  if (!is.finite(tval)) tval <- NA_real_
  if (!is.finite(df2))  df2  <- NA_real_
  if (!is.finite(pval)) pval <- NA_real_
  tibble(df1 = 1, df2 = df2, F = ifelse(is.na(tval), NA_real_, tval^2), P = pval)
}

# ======================= 3) PER-HORMONE × TIMEPOINT RUNNER ====================
run_tp_model <- function(dat_h, hormone_label, tp) {
  
  sub <- dat_h %>%
    filter(Timepoint == tp) %>%
    filter(is.finite(Concentration)) %>%
    droplevels()
  
  if (nrow(sub) < 3 || dplyr::n_distinct(sub$Treatment) < 2) {
    return(tibble(
      Hormone = hormone_label,
      Timepoint = unname(tp_labels[tp]),
      
      Treatment_F = NA_character_, Treatment_P = NA_character_,
      Pathogen_F  = NA_character_, Pathogen_P  = NA_character_,
      Trt_x_Path_F = NA_character_, Trt_x_Path_P = NA_character_,
      
      CommI_before_F = NA_character_, CommI_before_P = NA_character_,
      CommII_before_F = NA_character_, CommII_before_P = NA_character_,
      
      CommI_abs_F = NA_character_, CommI_abs_P = NA_character_,
      CommI_pres_F = NA_character_, CommI_pres_P = NA_character_,
      CommII_abs_F = NA_character_, CommII_abs_P = NA_character_,
      CommII_pres_F = NA_character_, CommII_pres_P = NA_character_,
      
      CommI_x_Pathogen_contrast_F = NA_character_, CommI_x_Pathogen_contrast_P = NA_character_,
      CommII_x_Pathogen_contrast_F = NA_character_, CommII_x_Pathogen_contrast_P = NA_character_
    ))
  }
  
  # ---------- Before pathogen ----------
  if (tp == "Before Pathogen" || dplyr::n_distinct(sub$Pathogen) < 2) {
    
    m  <- lm(Concentration ~ Treatment, data = sub)
    
    an <- safe_type3_record(m, use_hc3 = USE_HC3, tp_tag = tp)
    sT <- extract_term(an, m, "Treatment")
    
    V <- get_vcov_for_emm(m, want_hc3 = USE_HC3)
    HC3_USED_EMM_BY_TP[tp] <<- (USE_HC3 && HC3_SUPPORTED_SANDWICH)
    
    emm <- emmeans::emmeans(m, ~ Treatment, vcov. = V)
    ctr <- contrast(
      emm,
      method = list(
        "Community I vs No AMF"  = c(-1,  1,  0),
        "Community II vs No AMF" = c(-1,  0,  1)
      ),
      adjust = "none"
    )
    ctr_df <- as.data.frame(ctr)
    
    c1 <- contrast_to_FP(ctr_df[ctr_df$contrast == "Community I vs No AMF", , drop = FALSE])
    c2 <- contrast_to_FP(ctr_df[ctr_df$contrast == "Community II vs No AMF", , drop = FALSE])
    
    return(tibble(
      Hormone = hormone_label,
      Timepoint = unname(tp_labels[tp]),
      
      Treatment_F = make_F_cell(sT$df1, sT$df2, sT$F),
      Treatment_P = fmt_p(sT$P),
      Pathogen_F  = NA_character_, Pathogen_P = NA_character_,
      Trt_x_Path_F = NA_character_, Trt_x_Path_P = NA_character_,
      
      CommI_before_F  = make_F_cell(c1$df1, c1$df2, c1$F),
      CommI_before_P  = fmt_p(c1$P),
      CommII_before_F = make_F_cell(c2$df1, c2$df2, c2$F),
      CommII_before_P = fmt_p(c2$P),
      
      CommI_abs_F = NA_character_, CommI_abs_P = NA_character_,
      CommI_pres_F = NA_character_, CommI_pres_P = NA_character_,
      CommII_abs_F = NA_character_, CommII_abs_P = NA_character_,
      CommII_pres_F = NA_character_, CommII_pres_P = NA_character_,
      
      CommI_x_Pathogen_contrast_F = NA_character_, CommI_x_Pathogen_contrast_P = NA_character_,
      CommII_x_Pathogen_contrast_F = NA_character_, CommII_x_Pathogen_contrast_P = NA_character_
    ))
  }
  
  # ---------- Post (Treatment * Pathogen) ----------
  m  <- lm(Concentration ~ Treatment * Pathogen, data = sub)
  an <- safe_type3_record(m, use_hc3 = USE_HC3, tp_tag = tp)
  
  sT  <- extract_term(an, m, "Treatment")
  sP  <- extract_term(an, m, "Pathogen")
  sTP <- extract_term(an, m, "Treatment:Pathogen")
  
  V <- get_vcov_for_emm(m, want_hc3 = USE_HC3)
  HC3_USED_EMM_BY_TP[tp] <<- (USE_HC3 && HC3_SUPPORTED_SANDWICH)
  
  # Within-pathogen planned contrasts
  emm_by_pat <- emmeans::emmeans(m, ~ Treatment | Pathogen, vcov. = V)
  ctr_within <- contrast(
    emm_by_pat,
    method = list(
      "Community I vs No AMF"  = c(-1,  1,  0),
      "Community II vs No AMF" = c(-1,  0,  1)
    ),
    adjust = "none"
  )
  within_df <- as.data.frame(ctr_within)
  
  c1_abs <- contrast_to_FP(within_df[within_df$Pathogen == "Absent"  & within_df$contrast == "Community I vs No AMF", , drop = FALSE])
  c1_pre <- contrast_to_FP(within_df[within_df$Pathogen == "Present" & within_df$contrast == "Community I vs No AMF", , drop = FALSE])
  c2_abs <- contrast_to_FP(within_df[within_df$Pathogen == "Absent"  & within_df$contrast == "Community II vs No AMF", , drop = FALSE])
  c2_pre <- contrast_to_FP(within_df[within_df$Pathogen == "Present" & within_df$contrast == "Community II vs No AMF", , drop = FALSE])
  
  # Difference-in-differences planned interaction contrasts (vs No AM fungi)
  emm_cell <- emmeans::emmeans(m, ~ Treatment * Pathogen, vcov. = V)
  grid <- as.data.frame(emm_cell)
  grid$key <- paste(grid$Treatment, grid$Pathogen, sep = " | ")
  
  key_order <- c(
    "No AM Fungi | Absent",
    "No AM Fungi | Present",
    "Community I | Absent",
    "Community I | Present",
    "Community II | Absent",
    "Community II | Present"
  )
  emm_cell_ord <- emm_cell[match(key_order, grid$key)]
  
  v_int_C1 <- c(+1, -1, -1, +1, 0, 0)
  v_int_C2 <- c(+1, -1, 0, 0, -1, +1)
  
  ctr_int <- contrast(
    emm_cell_ord,
    method = list(
      "Community I × Pathogen (diff-in-diff)"  = v_int_C1,
      "Community II × Pathogen (diff-in-diff)" = v_int_C2
    ),
    adjust = "none"
  )
  int_df <- as.data.frame(ctr_int)
  
  i1 <- contrast_to_FP(int_df[int_df$contrast == "Community I × Pathogen (diff-in-diff)", , drop = FALSE])
  i2 <- contrast_to_FP(int_df[int_df$contrast == "Community II × Pathogen (diff-in-diff)", , drop = FALSE])
  
  tibble(
    Hormone = hormone_label,
    Timepoint = unname(tp_labels[tp]),
    
    Treatment_F = make_F_cell(sT$df1, sT$df2, sT$F),
    Treatment_P = fmt_p(sT$P),
    Pathogen_F  = make_F_cell(sP$df1, sP$df2, sP$F),
    Pathogen_P  = fmt_p(sP$P),
    Trt_x_Path_F = make_F_cell(sTP$df1, sTP$df2, sTP$F),
    Trt_x_Path_P = fmt_p(sTP$P),
    
    CommI_before_F = NA_character_, CommI_before_P = NA_character_,
    CommII_before_F = NA_character_, CommII_before_P = NA_character_,
    
    CommI_abs_F  = make_F_cell(c1_abs$df1, c1_abs$df2, c1_abs$F),
    CommI_abs_P  = fmt_p(c1_abs$P),
    CommI_pres_F = make_F_cell(c1_pre$df1, c1_pre$df2, c1_pre$F),
    CommI_pres_P = fmt_p(c1_pre$P),
    
    CommII_abs_F  = make_F_cell(c2_abs$df1, c2_abs$df2, c2_abs$F),
    CommII_abs_P  = fmt_p(c2_abs$P),
    CommII_pres_F = make_F_cell(c2_pre$df1, c2_pre$df2, c2_pre$F),
    CommII_pres_P = fmt_p(c2_pre$P),
    
    CommI_x_Pathogen_contrast_F = make_F_cell(i1$df1, i1$df2, i1$F),
    CommI_x_Pathogen_contrast_P = fmt_p(i1$P),
    CommII_x_Pathogen_contrast_F = make_F_cell(i2$df1, i2$df2, i2$F),
    CommII_x_Pathogen_contrast_P = fmt_p(i2$P)
  )
}

# ======================= 4) BUILD TABLE (SA + ABA) ===========================
tab <- purrr::map_dfr(levels(long_gcms$Hormone), function(h) {
  ddh <- long_gcms %>% filter(Hormone == h)
  purrr::map_dfr(levels(ddh$Timepoint), \(tp) run_tp_model(ddh, hormone_label = as.character(h), tp = tp))
})

tab_out <- tab %>%
  dplyr::select(
    Hormone, Timepoint,
    
    Treatment_F, Treatment_P,
    Pathogen_F, Pathogen_P,
    Trt_x_Path_F, Trt_x_Path_P,
    
    CommI_before_F, CommI_before_P,
    CommII_before_F, CommII_before_P,
    
    CommI_abs_F, CommI_abs_P,
    CommI_pres_F, CommI_pres_P,
    CommII_abs_F, CommII_abs_P,
    CommII_pres_F, CommII_pres_P,
    
    CommI_x_Pathogen_contrast_F, CommI_x_Pathogen_contrast_P,
    CommII_x_Pathogen_contrast_F, CommII_x_Pathogen_contrast_P
  ) %>%
  mutate(
    Timepoint = factor(Timepoint, levels = unname(tp_labels[wanted_levels]), ordered = TRUE),
    Hormone   = factor(Hormone, levels = levels(long_gcms$Hormone), ordered = TRUE)
  ) %>%
  arrange(Hormone, Timepoint) %>%
  mutate(Timepoint = as.character(Timepoint), Hormone = as.character(Hormone))

cat("\nPreview table:\n")
print(tab_out, n = Inf)

# ======================= FOOTNOTE_2: ROBUST DOCUMENTATION =====================
tp_short <- c("Before Pathogen"="Pre", "1 week after"="1 WPI", "2 week after"="2 WPI")
fmt_tp <- function(x) paste(tp_short[x], collapse = ", ")

car_used <- HC3_USED_CAR_BY_TP[wanted_levels]
emm_used <- HC3_USED_EMM_BY_TP[wanted_levels]

car_used_tp <- names(car_used)[!is.na(car_used) & car_used]
car_std_tp  <- names(car_used)[!is.na(car_used) & !car_used]

emm_used_tp <- names(emm_used)[!is.na(emm_used) & emm_used]
emm_std_tp  <- names(emm_used)[!is.na(emm_used) & !emm_used]

FOOTNOTE_2 <- paste0(
  "Robust inference (this run): ",
  "car::Anova(white.adjust='hc3') supported = ", HC3_SUPPORTED_CAR,
  "; sandwich::vcovHC(type='HC3') supported = ", HC3_SUPPORTED_SANDWICH,
  "; USE_HC3 = ", USE_HC3, ". ",
  "Type-III HC3 used for: ", if (length(car_used_tp) > 0) fmt_tp(car_used_tp) else "none",
  "; standard for: ", if (length(car_std_tp) > 0) fmt_tp(car_std_tp) else "none", ". ",
  "Contrasts HC3 used for: ", if (length(emm_used_tp) > 0) fmt_tp(emm_used_tp) else "none",
  "; standard for: ", if (length(emm_std_tp) > 0) fmt_tp(emm_std_tp) else "none", "."
)

cat("\n", FOOTNOTE_2, "\n\n", sep = "")

# ======================= 5) SAVE CSV / XLSX ==================================
csv_file <- file.path(OUT_DIR, "Table_S2_GCMS_Hormones_CommunityContrasts.csv")
write.csv(tab_out, csv_file, row.names = FALSE)

if (requireNamespace("openxlsx", quietly = TRUE)) {
  xlsx_file <- file.path(OUT_DIR, "Table_S2_GCMS_Hormones_CommunityContrasts.xlsx")
  openxlsx::write.xlsx(tab_out, xlsx_file, overwrite = TRUE)
}

# ======================= 6) SAVE WORD (DOCX) =================================
needed <- c("officer", "flextable")
to_install <- needed[!vapply(needed, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
if (length(to_install) > 0) install.packages(to_install)

library(officer)
library(flextable)

# P columns for bolding
p_cols <- c(
  "Treatment_P","Pathogen_P","Trt_x_Path_P",
  "CommI_before_P","CommII_before_P",
  "CommI_abs_P","CommI_pres_P","CommII_abs_P","CommII_pres_P",
  "CommI_x_Pathogen_contrast_P","CommII_x_Pathogen_contrast_P"
)

p_num <- lapply(p_cols, function(nm) vapply(tab_out[[nm]], p_to_num, numeric(1)))
names(p_num) <- p_cols

ft <- flextable(tab_out)

# -------- Reviewer-safe header mapping (3-row; match biomass) --------
hdr <- data.frame(
  col_keys = names(tab_out),
  h1 = c(
    "Hormone", "Timepoint",
    rep("Type III tests", 6),
    rep("Planned contrasts (vs No AMF)", 4),
    rep("Post-inoculation contrasts (within pathogen; vs No AMF)", 8),
    rep("Interaction contrasts (difference-in-differences; vs No AMF)", 4)
  ),
  h2 = c(
    "Hormone", "Timepoint",
    
    "Treatment", "Treatment",
    "Pathogen", "Pathogen",
    "Treatment × Pathogen", "Treatment × Pathogen",
    
    "Community I", "Community I",
    "Community II", "Community II",
    
    "Pathogen absent: Community I", "Pathogen absent: Community I",
    "Pathogen absent: Community II", "Pathogen absent: Community II",
    "Pathogen present: Community I", "Pathogen present: Community I",
    "Pathogen present: Community II", "Pathogen present: Community II",
    
    "Community I × Pathogen", "Community I × Pathogen",
    "Community II × Pathogen", "Community II × Pathogen"
  ),
  h3 = c(
    "", "",
    
    "F", "P",
    "F", "P",
    "F", "P",
    
    "F", "P",
    "F", "P",
    
    "F", "P",
    "F", "P",
    "F", "P",
    "F", "P",
    
    "F", "P",
    "F", "P"
  ),
  stringsAsFactors = FALSE
)

ft <- set_header_df(ft, mapping = hdr, key = "col_keys")
ft <- merge_h(ft, part = "header")
ft <- valign(ft, part = "header", valign = "center")

# Italic P in header row 3 for every P column
for (jj in p_cols) {
  ft <- compose(
    ft, part = "header", i = 3, j = jj,
    value = as_paragraph(as_chunk("P", props = fp_text(italic = TRUE)))
  )
}

# Render all F cells as F_{df1,df2} value (body)
F_cols <- setdiff(names(tab_out), c("Hormone","Timepoint", p_cols))

split_F_cell <- function(x) {
  if (is.na(x) || x == "") return(list(df = NA_character_, val = NA_character_))
  x <- trimws(x)
  m <- regexec("^F\\(([^\\)]+)\\)\\s*(.*)$", x)
  r <- regmatches(x, m)[[1]]
  if (length(r) < 3) return(list(df = NA_character_, val = x))
  df_txt  <- gsub("\\s+", "", r[2])
  val_txt <- trimws(r[3])
  list(df = df_txt, val = val_txt)
}

for (jj in F_cols) {
  for (ii in seq_len(nrow(tab_out))) {
    parts <- split_F_cell(tab_out[[jj]][ii])
    if (is.na(parts$df) || is.na(parts$val) || parts$val == "") next
    ft <- compose(
      ft, part = "body", i = ii, j = jj,
      value = as_paragraph(
        as_chunk("F"),
        as_sub(parts$df),
        as_chunk(paste0(" ", parts$val))
      )
    )
  }
}

# Merge Hormone cells (like Response merge in biomass)
ft <- merge_v(ft, j = "Hormone", part = "body")
ft <- valign(ft, j = "Hormone", valign = "top", part = "body")

# Grey-fill blank / NA cells under F and P (reviewer clarity)
is_blank_cell <- function(x) is.na(x) | trimws(as.character(x)) == ""
stat_cols <- c(F_cols, p_cols)
for (jj in stat_cols) {
  idx_blank <- which(is_blank_cell(tab_out[[jj]]))
  if (length(idx_blank) > 0) {
    ft <- bg(ft, i = idx_blank, j = jj, bg = BLANK_BG, part = "body")
  }
}

# Typography + alignment (match biomass)
ft <- font(ft, fontname = BASE_FONT, part = "all")
ft <- fontsize(ft, size = BASE_SIZE_PT, part = "all")
ft <- bold(ft, part = "header")
ft <- align(ft, align = "center", part = "all")

ft <- align(ft, j = c("Hormone", "Timepoint"), align = "left", part = "body")
ft <- align(ft, j = setdiff(names(tab_out), c("Hormone","Timepoint")), align = "right", part = "body")

# Tight padding for fit
ft <- padding(ft, padding = 1.5, part = "all")

# Column widths (tuned for landscape)
ft <- width(ft, j = "Hormone",  width = 1.55)
ft <- width(ft, j = "Timepoint", width = 1.10)
ft <- width(ft, j = F_cols, width = 0.88)
ft <- width(ft, j = p_cols, width = 0.52)

# Bold significant blocks (bold BOTH F and P within each pair)
pair_map <- list(
  Treatment_P = "Treatment_F",
  Pathogen_P = "Pathogen_F",
  Trt_x_Path_P = "Trt_x_Path_F",
  CommI_before_P = "CommI_before_F",
  CommII_before_P = "CommII_before_F",
  CommI_abs_P = "CommI_abs_F",
  CommI_pres_P = "CommI_pres_F",
  CommII_abs_P = "CommII_abs_F",
  CommII_pres_P = "CommII_pres_F",
  CommI_x_Pathogen_contrast_P = "CommI_x_Pathogen_contrast_F",
  CommII_x_Pathogen_contrast_P = "CommII_x_Pathogen_contrast_F"
)

for (pname in names(pair_map)) {
  idx <- which(!is.na(p_num[[pname]]) & p_num[[pname]] < BOLD_P_CUTOFF)
  if (length(idx) > 0) {
    ft <- bold(ft, i = idx, j = c(pair_map[[pname]], pname), bold = TRUE, part = "body")
  }
}

# Booktabs rules (no vertical lines)
ft <- border_remove(ft)
ft <- hline_top(ft,    border = fp_border(width = 1.2), part = "header")
ft <- hline_bottom(ft, border = fp_border(width = 0.8), part = "header")
ft <- hline_bottom(ft, border = fp_border(width = 1.2), part = "body")
ft <- set_table_properties(ft, layout = "fixed", width = 1)

# Footer notes INSIDE table
ft <- add_footer_lines(ft, values = c(FOOTNOTE_1, FOOTNOTE_2, FOOTNOTE_3))
ft <- fontsize(ft, part = "footer", size = FOOTNOTE_PT)
ft <- align(ft, part = "footer", align = "left")
ft <- italic(ft, part = "footer")

# ---- Build Word doc (landscape-safe) ----
docx_file <- file.path(OUT_DIR, "Table_S2_GCMS_Hormones_CommunityContrasts.docx")
doc <- read_docx()

has_body_set_default_section <- exists("body_set_default_section", where = asNamespace("officer"), inherits = FALSE)
has_end_landscape            <- exists("body_end_section_landscape", where = asNamespace("officer"), inherits = FALSE)

if (LANDSCAPE_DOCX && has_body_set_default_section) {
  doc <- officer::body_set_default_section(
    doc,
    officer::prop_section(page_size = officer::page_size(orient = "landscape"))
  )
}

# NO caption added (as requested)
doc <- body_add_flextable(doc, ft)

if (LANDSCAPE_DOCX && !has_body_set_default_section) {
  if (has_end_landscape) {
    doc <- officer::body_end_section_landscape(doc)
  } else {
    stop("Update officer: install.packages('officer')")
  }
}

print(doc, target = docx_file)

cat("\nSaved files:\n")
cat(" - ", csv_file, "\n", sep = "")
if (file.exists(file.path(OUT_DIR, "Table_S2_GCMS_Hormones_CommunityContrasts.xlsx"))) {
  cat(" - ", file.path(OUT_DIR, "Table_S2_GCMS_Hormones_CommunityContrasts.xlsx"), "\n", sep = "")
}
cat(" - ", docx_file, "\n", sep = "")
