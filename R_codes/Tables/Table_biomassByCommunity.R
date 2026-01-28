###############################################################################
# Biomass → Table-S2-style summary (NO PLOTS) with:
#  (1) Omnibus Type-III tests (AMF, Pathogen, AMF×Pathogen) per timepoint
#  (2) Planned contrasts vs control (No AMF), matching your latest phosphorus table
#
# + NEW (requested): Grey-fill blank F/P cells (e.g., cells not applicable at a
#   given timepoint such as Pathogen terms pre-inoculation).
#
# MODELS (NO CHANGE):
#   - Before pathogen:        Y ~ AMF
#   - 1 WPI & 2 WPI (post):   Y ~ AMF * Pathogen
#
# PLANNED CONTRASTS (vs No AMF):
#   Before pathogen:
#     - Community I vs No AMF
#     - Community II vs No AMF
#   Post (WITHIN pathogen level):
#     - Community I vs No AMF (Absent)
#     - Community I vs No AMF (Present)
#     - Community II vs No AMF (Absent)
#     - Community II vs No AMF (Present)
#   + Interaction contrasts (difference-in-differences vs No AMF):
#     - Community I × Pathogen
#     - Community II × Pathogen
#
# Robust (HC3) behavior (same as phosphorus):
#   - Type-III term tests: car::Anova(..., white.adjust="hc3") when supported
#   - emmeans contrasts: sandwich::vcovHC(type="HC3") when available
#
# OUTPUTS (in OUT_DIR):
#   - Table_S2_Biomass_CommunityContrasts.csv
#   - Table_S2_Biomass_CommunityContrasts.xlsx   (if openxlsx installed)
#   - Table_S2_Biomass_CommunityContrasts.docx   (Word, publication-ready)
#
# NOTE:
#   - NO caption is added to the Word file (you will add manually).
#   - Header labels are "reviewer-safe": minimal repetition, explicit conditioning,
#     and consistent terminology to prevent confusion.
###############################################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(dplyr)
  library(car)
  library(emmeans)
  library(tibble)
  library(purrr)
})

options(contrasts = c("contr.sum", "contr.poly"))

# ======================= USER SETTINGS =======================================
BIO_FILE <- "Biomass data.xlsx"
drop_plants <- c("67", "68")

wanted_levels <- c("Before Pathogen", "1 week after", "2 week after")

# Body labels (more compact = less wrapping)
tp_labels <- c(
  "Before Pathogen" = "Pre-inoculation",
  "1 week after"    = "1 WPI",
  "2 week after"    = "2 WPI"
)

OUT_DIR <- "results"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# HC3: apply to ALL timepoints for Type-III and contrasts (set FALSE if you want)
USE_HC3 <- TRUE

# ---- Word table settings ----
LANDSCAPE_DOCX <- TRUE
BASE_FONT      <- "Arial"

# Reviewer-safe: smaller, tighter, avoids header wrapping in landscape
BASE_SIZE_PT   <- 9.0
FOOTNOTE_PT    <- 8.25
BOLD_P_CUTOFF  <- 0.05

# Grey fill for blank (non-applicable) F/P cells
BLANK_BG <- "#F0F0F0"   # light grey

FOOTNOTE_1 <- "Test statistics are reported as F with numerator and denominator degrees of freedom."
FOOTNOTE_3 <- paste0("Significant effects (P < ", BOLD_P_CUTOFF, ") are in bold.")

if (USE_HC3 && !requireNamespace("sandwich", quietly = TRUE)) {
  stop("Package 'sandwich' is required for HC3 contrasts. Install with install.packages('sandwich').")
}

# ======================= 1) READ & TIDY ======================================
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
      labels = c("No AMF", "Community I", "Community II")
    ),
    Timepoint = factor(Timepoint, levels = wanted_levels, ordered = TRUE),
    
    total     = Root + Leaf + Shoot + Panicle,
    above     = Leaf + Shoot + Panicle,
    below     = Root,
    R_S       = Root / Shoot
  ) %>%
  arrange(Timepoint, AMF, Pathogen) %>%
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

# record what actually happened by timepoint (for FOOTNOTE_2)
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

# ======================= 3) PER-TIMEPOINT RUNNER ==============================
run_tp_model <- function(dat, response, resp_label, tp) {
  
  sub <- dat %>%
    filter(Timepoint == tp) %>%
    filter(is.finite(.data[[response]])) %>%
    droplevels()
  
  if (nrow(sub) < 3 || dplyr::n_distinct(sub$AMF) < 2) {
    return(tibble(
      Response = resp_label,
      Timepoint = unname(tp_labels[tp]),
      
      # Type-III
      AMF_F = NA_character_, AMF_P = NA_character_,
      Pathogen_F = NA_character_, Pathogen_P = NA_character_,
      AMF_x_Pathogen_F = NA_character_, AMF_x_Pathogen_P = NA_character_,
      
      # Before pathogen planned contrasts
      CommI_before_F = NA_character_, CommI_before_P = NA_character_,
      CommII_before_F = NA_character_, CommII_before_P = NA_character_,
      
      # Post planned contrasts (within pathogen)
      CommI_abs_F = NA_character_, CommI_abs_P = NA_character_,
      CommI_pres_F = NA_character_, CommI_pres_P = NA_character_,
      CommII_abs_F = NA_character_, CommII_abs_P = NA_character_,
      CommII_pres_F = NA_character_, CommII_pres_P = NA_character_,
      
      # diff-in-diff planned interactions
      CommI_x_Pathogen_contrast_F = NA_character_, CommI_x_Pathogen_contrast_P = NA_character_,
      CommII_x_Pathogen_contrast_F = NA_character_, CommII_x_Pathogen_contrast_P = NA_character_
    ))
  }
  
  # ---------------- Before pathogen (or no pathogen variation) ----------------
  if (tp == "Before Pathogen" || dplyr::n_distinct(sub$Pathogen) < 2) {
    
    m  <- lm(reformulate("AMF", response = response), data = sub)
    
    # Type-III (HC3 if enabled/supported)
    an <- safe_type3_record(m, use_hc3 = USE_HC3, tp_tag = tp)
    sA <- extract_term(an, m, "AMF")
    
    # Planned contrasts vs No AMF (overall, before pathogen)
    V <- get_vcov_for_emm(m, want_hc3 = USE_HC3)
    HC3_USED_EMM_BY_TP[tp] <<- (USE_HC3 && HC3_SUPPORTED_SANDWICH)
    
    emm <- emmeans::emmeans(m, ~ AMF, vcov. = V)
    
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
      Response = resp_label,
      Timepoint = unname(tp_labels[tp]),
      
      # Type-III (before pathogen: AMF only)
      AMF_F = make_F_cell(sA$df1, sA$df2, sA$F),
      AMF_P = fmt_p(sA$P),
      Pathogen_F = NA_character_, Pathogen_P = NA_character_,
      AMF_x_Pathogen_F = NA_character_, AMF_x_Pathogen_P = NA_character_,
      
      # planned (before pathogen)
      CommI_before_F  = make_F_cell(c1$df1, c1$df2, c1$F),
      CommI_before_P  = fmt_p(c1$P),
      CommII_before_F = make_F_cell(c2$df1, c2$df2, c2$F),
      CommII_before_P = fmt_p(c2$P),
      
      # planned (post only: blank here)
      CommI_abs_F = NA_character_, CommI_abs_P = NA_character_,
      CommI_pres_F = NA_character_, CommI_pres_P = NA_character_,
      CommII_abs_F = NA_character_, CommII_abs_P = NA_character_,
      CommII_pres_F = NA_character_, CommII_pres_P = NA_character_,
      
      CommI_x_Pathogen_contrast_F = NA_character_, CommI_x_Pathogen_contrast_P = NA_character_,
      CommII_x_Pathogen_contrast_F = NA_character_, CommII_x_Pathogen_contrast_P = NA_character_
    ))
  }
  
  # ---------------- Post (AMF * Pathogen) ----------------
  m  <- lm(reformulate(c("AMF", "Pathogen", "AMF:Pathogen"), response = response), data = sub)
  
  # Type-III (HC3 if enabled/supported)
  an <- safe_type3_record(m, use_hc3 = USE_HC3, tp_tag = tp)
  sA  <- extract_term(an, m, "AMF")
  sP  <- extract_term(an, m, "Pathogen")
  sAP <- extract_term(an, m, "AMF:Pathogen")
  
  # Contrasts vcov (HC3 if possible)
  V <- get_vcov_for_emm(m, want_hc3 = USE_HC3)
  HC3_USED_EMM_BY_TP[tp] <<- (USE_HC3 && HC3_SUPPORTED_SANDWICH)
  
  # Within-pathogen planned contrasts vs No AMF
  emm_by_pat <- emmeans::emmeans(m, ~ AMF | Pathogen, vcov. = V)
  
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
  
  # Difference-in-differences planned interaction contrasts vs No AMF
  emm_cell <- emmeans::emmeans(m, ~ AMF * Pathogen, vcov. = V)
  grid <- as.data.frame(emm_cell)
  grid$key <- paste(grid$AMF, grid$Pathogen, sep = " | ")
  
  key_order <- c(
    "No AMF | Absent",
    "No AMF | Present",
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
    Response = resp_label,
    Timepoint = unname(tp_labels[tp]),
    
    # Type-III (post)
    AMF_F = make_F_cell(sA$df1, sA$df2, sA$F),
    AMF_P = fmt_p(sA$P),
    Pathogen_F = make_F_cell(sP$df1, sP$df2, sP$F),
    Pathogen_P = fmt_p(sP$P),
    AMF_x_Pathogen_F = make_F_cell(sAP$df1, sAP$df2, sAP$F),
    AMF_x_Pathogen_P = fmt_p(sAP$P),
    
    # planned (before pathogen blank here)
    CommI_before_F = NA_character_, CommI_before_P = NA_character_,
    CommII_before_F = NA_character_, CommII_before_P = NA_character_,
    
    # planned (post within pathogen)
    CommI_abs_F  = make_F_cell(c1_abs$df1, c1_abs$df2, c1_abs$F),
    CommI_abs_P  = fmt_p(c1_abs$P),
    CommI_pres_F = make_F_cell(c1_pre$df1, c1_pre$df2, c1_pre$F),
    CommI_pres_P = fmt_p(c1_pre$P),
    
    CommII_abs_F  = make_F_cell(c2_abs$df1, c2_abs$df2, c2_abs$F),
    CommII_abs_P  = fmt_p(c2_abs$P),
    CommII_pres_F = make_F_cell(c2_pre$df1, c2_pre$df2, c2_pre$F),
    CommII_pres_P = fmt_p(c2_pre$P),
    
    # diff-in-diff planned interactions
    CommI_x_Pathogen_contrast_F = make_F_cell(i1$df1, i1$df2, i1$F),
    CommI_x_Pathogen_contrast_P = fmt_p(i1$P),
    CommII_x_Pathogen_contrast_F = make_F_cell(i2$df1, i2$df2, i2$F),
    CommII_x_Pathogen_contrast_P = fmt_p(i2$P)
  )
}

# ======================= 4) RESPONSES TO INCLUDE =============================
responses <- tribble(
  ~Response,               ~var,
  "Total biomass",         "total",
  "Aboveground biomass",   "above",
  "Belowground biomass",   "below",
  "Root-to-shoot ratio",   "R_S",
  "Root biomass",          "Root",
  "Shoot biomass",         "Shoot",
  "Leaf biomass",          "Leaf",
  "Panicle biomass",       "Panicle"
)

# ======================= 5) BUILD TABLE ======================================
tab <- purrr::pmap_dfr(
  list(responses$var, responses$Response),
  function(var, label) {
    purrr::map_dfr(levels(bio$Timepoint), \(tp) run_tp_model(bio, var, label, tp))
  }
)

tp_order <- unname(tp_labels[wanted_levels])

tab_out <- tab %>%
  dplyr::select(
    Response, Timepoint,
    
    # Type-III
    AMF_F, AMF_P,
    Pathogen_F, Pathogen_P,
    AMF_x_Pathogen_F, AMF_x_Pathogen_P,
    
    # Before pathogen planned contrasts
    CommI_before_F, CommI_before_P,
    CommII_before_F, CommII_before_P,
    
    # Post within pathogen planned contrasts
    CommI_abs_F, CommI_abs_P,
    CommI_pres_F, CommI_pres_P,
    CommII_abs_F, CommII_abs_P,
    CommII_pres_F, CommII_pres_P,
    
    # diff-in-diff planned interactions
    CommI_x_Pathogen_contrast_F, CommI_x_Pathogen_contrast_P,
    CommII_x_Pathogen_contrast_F, CommII_x_Pathogen_contrast_P
  ) %>%
  mutate(
    Timepoint = factor(Timepoint, levels = tp_order, ordered = TRUE),
    Response  = factor(Response, levels = responses$Response, ordered = TRUE)
  ) %>%
  arrange(Response, Timepoint) %>%
  mutate(
    Timepoint = as.character(Timepoint),
    Response  = as.character(Response)
  )

cat("\nPreview table:\n")
print(tab_out, n = Inf)

# ======================= FOOTNOTE_2: WHAT HC3 ACTUALLY USED ===================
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

# ======================= 6) SAVE CSV / XLSX ==================================
csv_file <- file.path(OUT_DIR, "Table_S2_Biomass_CommunityContrasts.csv")
write.csv(tab_out, csv_file, row.names = FALSE)

if (requireNamespace("openxlsx", quietly = TRUE)) {
  xlsx_file <- file.path(OUT_DIR, "Table_S2_Biomass_CommunityContrasts.xlsx")
  openxlsx::write.xlsx(tab_out, xlsx_file, overwrite = TRUE)
}

# ======================= 7) SAVE WORD (DOCX) =================================
needed <- c("officer", "flextable")
to_install <- needed[!vapply(needed, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
if (length(to_install) > 0) install.packages(to_install)

library(officer)
library(flextable)

# P columns for bolding
p_cols <- c(
  "AMF_P","Pathogen_P","AMF_x_Pathogen_P",
  "CommI_before_P","CommII_before_P",
  "CommI_abs_P","CommI_pres_P","CommII_abs_P","CommII_pres_P",
  "CommI_x_Pathogen_contrast_P","CommII_x_Pathogen_contrast_P"
)
p_num <- lapply(p_cols, function(nm) vapply(tab_out[[nm]], p_to_num, numeric(1)))
names(p_num) <- p_cols

ft <- flextable(tab_out)

# -------- Reviewer-safe header mapping (3-row; minimal repetition) --------
hdr <- data.frame(
  col_keys = names(tab_out),
  h1 = c(
    "Response", "Timepoint",
    
    rep("Type III tests", 6),
    
    rep("Planned contrasts (vs No AMF)", 4),
    
    rep("Post-inoculation contrasts (within pathogen; vs No AMF)", 8),
    
    rep("Interaction contrasts (difference-in-differences; vs No AMF)", 4)
  ),
  h2 = c(
    "Response", "Timepoint",
    
    "AMF", "AMF",
    "Pathogen", "Pathogen",
    "AMF × Pathogen", "AMF × Pathogen",
    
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
F_cols <- setdiff(names(tab_out), c("Response","Timepoint", p_cols))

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

# Merge Response cells
ft <- merge_v(ft, j = "Response", part = "body")
ft <- valign(ft, j = "Response", valign = "top", part = "body")

# Typography + alignment
ft <- font(ft, fontname = BASE_FONT, part = "all")
ft <- fontsize(ft, size = BASE_SIZE_PT, part = "all")
ft <- bold(ft, part = "header")
ft <- align(ft, align = "center", part = "all")

# Left-align text columns, RIGHT-align numeric columns for a journal look
ft <- align(ft, j = c("Response", "Timepoint"), align = "left", part = "body")
ft <- align(ft, j = setdiff(names(tab_out), c("Response","Timepoint")), align = "right", part = "body")

# Tight padding improves fit and reduces wrapping
ft <- padding(ft, padding = 1.5, part = "all")

# Column widths (tuned for landscape; avoids header wrapping)
ft <- width(ft, j = "Response",  width = 2.25)
ft <- width(ft, j = "Timepoint", width = 1.10)
ft <- width(ft, j = F_cols, width = 0.88)
ft <- width(ft, j = p_cols, width = 0.52)

# ======================= NEW: GREY-FILL BLANK F/P CELLS =======================
# "blank" = NA or empty string AFTER formatting; applied only to numeric/stat columns.
is_blank_cell <- function(x) {
  is.na(x) | trimws(as.character(x)) == ""
}

stat_cols <- c(F_cols, p_cols)
for (jj in stat_cols) {
  idx_blank <- which(is_blank_cell(tab_out[[jj]]))
  if (length(idx_blank) > 0) {
    ft <- bg(ft, i = idx_blank, j = jj, bg = BLANK_BG, part = "body")
  }
}

# ======================= SIGNIFICANCE BOLDING ================================
pair_map <- list(
  AMF_P = "AMF_F",
  Pathogen_P = "Pathogen_F",
  AMF_x_Pathogen_P = "AMF_x_Pathogen_F",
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

docx_file <- file.path(OUT_DIR, "Table_S2_Biomass_CommunityContrasts.docx")
doc <- read_docx()

has_body_set_default_section <- exists("body_set_default_section", where = asNamespace("officer"), inherits = FALSE)
has_end_landscape            <- exists("body_end_section_landscape", where = asNamespace("officer"), inherits = FALSE)

if (LANDSCAPE_DOCX && has_body_set_default_section) {
  doc <- officer::body_set_default_section(
    doc,
    officer::prop_section(page_size = officer::page_size(orient = "landscape"))
  )
}

# NO caption added here (as requested)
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
if (file.exists(file.path(OUT_DIR, "Table_S2_Biomass_CommunityContrasts.xlsx"))) {
  cat(" - ", file.path(OUT_DIR, "Table_S2_Biomass_CommunityContrasts.xlsx"), "\n", sep = "")
}
cat(" - ", docx_file, "\n", sep = "")
