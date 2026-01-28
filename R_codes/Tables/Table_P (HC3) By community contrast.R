###############################################################################
# Foliar P (ppm) → Table-S2-style summary (NO PLOTS)
# FIXED VERSION (your error was header length mismatch: h1/h2/h3 must each be 24)
#
# AESTHETICS (match your latest biomass table):
#   - Reviewer-safe 3-row header (explicit conditioning; minimal repetition)
#   - Landscape Word output + compact font sizes to prevent wrapping
#   - Right-align numeric columns; left-align Response/Timepoint
#   - Booktabs-like (no vertical lines; clean horizontal rules)
#   - Bold significant effects (P < 0.05) for BOTH F and P cells per test
#   - Grey-fill blank / not-applicable F and P cells (pre-inoculation Pathogen terms)
#   - F formatted as F_{df1,df2} value (subscript dfs)
#
# MODELS (NO CHANGE):
#   - Before Pathogen:        Y ~ Treatment
#   - 1 WPI & 2 WPI (post):   Y ~ Treatment * Pathogen
#
# Outputs (in OUT_DIR):
#   results/Table_S2_FoliarP_CommunityContrasts.csv
#   results/Table_S2_FoliarP_CommunityContrasts.xlsx   (if openxlsx installed)
#   results/Table_S2_FoliarP_CommunityContrasts.docx   (Word; officer+flextable)
#
# NOTE:
#   - NO caption is added to the Word file (you will add manually).
###############################################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readxl)
  library(car)
  library(tibble)
  library(emmeans)
  library(purrr)
})

options(contrasts = c("contr.sum","contr.poly"))

# ======================= USER SETTINGS =======================================
XRF_FILE <- "XRF_data.xlsx"
SHEET    <- 1

drop_plants <- c("67","68")

wanted_levels <- c("Before Pathogen","1 week after","2 week after")

tp_labels <- c(
  "Before Pathogen" = "Pre-inoculation",
  "1 week after"    = "1 WPI",
  "2 week after"    = "2 WPI"
)

OUT_DIR <- "results"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# HC3-robust ONLY for post-inoculation timepoints:
USE_HC3_POST <- TRUE

# ---- Word table settings (match biomass aesthetics) ----
LANDSCAPE_DOCX <- TRUE
BASE_FONT      <- "Arial"
BASE_SIZE_PT   <- 9.0
FOOTNOTE_PT    <- 8.25
BOLD_P_CUTOFF  <- 0.05

BLANK_BG <- "#F0F0F0"

FOOTNOTE_1 <- "Test statistics are reported as F with numerator and denominator degrees of freedom."
FOOTNOTE_3 <- paste0("Significant effects (P < ", BOLD_P_CUTOFF, ") are in bold.")

if (USE_HC3_POST && !requireNamespace("sandwich", quietly = TRUE)) {
  stop("Package 'sandwich' is required for HC3 contrasts. Install with install.packages('sandwich').")
}

# ======================= helpers: column detection ============================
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

# ======================= formatting helpers ==================================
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

# ======================= HC3 support checks ==================================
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

# ======================= 1) READ + TIDY ======================================
stopifnot(file.exists(XRF_FILE))

xrf_raw <- if (grepl("\\.csv$", XRF_FILE, ignore.case = TRUE)) {
  if (!requireNamespace("readr", quietly = TRUE)) stop("Install readr for CSV input.")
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
      "No AMF"       = "No AM Fungi",
      "No AM Fungi"  = "No AM Fungi",
      "AM_1"         = "Community I",
      "AM_2"         = "Community II",
      "Community I"  = "Community I",
      "Community II" = "Community II",
      .default       = as.character(AMF_raw)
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
    Pathogen  = factor(Pathogen,  levels = c("Absent","Present")),
    Timepoint = factor(Timepoint, levels = wanted_levels, ordered = TRUE),
    Y         = P_ppm
  ) %>%
  filter(is.finite(Y)) %>%
  droplevels()

# ======================= 2) PER-TIMEPOINT RUNNER =============================
run_tp_model <- function(dat, tp) {
  
  sub <- dat %>% filter(Timepoint == tp) %>% droplevels()
  
  # ---------- BEFORE PATHOGEN ----------
  if (tp == "Before Pathogen" || dplyr::n_distinct(sub$Pathogen) < 2) {
    
    m  <- lm(Y ~ Treatment, data = sub)
    
    an <- suppressMessages(car::Anova(m, type = 3))
    HC3_USED_CAR_BY_TP[tp] <<- FALSE
    sT <- extract_term(an, m, "Treatment")
    
    V <- get_vcov_for_emm(m, want_hc3 = FALSE)
    HC3_USED_EMM_BY_TP[tp] <<- FALSE
    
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
      Response = "Foliar phosphorus (ppm)",
      Timepoint = unname(tp_labels[tp]),
      
      Treatment_F = make_F_cell(sT$df1, sT$df2, sT$F),
      Treatment_P = fmt_p(sT$P),
      Pathogen_F = NA_character_, Pathogen_P = NA_character_,
      Treat_x_Pathogen_F = NA_character_, Treat_x_Pathogen_P = NA_character_,
      
      CommI_before_F  = make_F_cell(c1$df1, c1$df2, c1$F),
      CommI_before_P  = fmt_p(c1$P),
      CommII_before_F = make_F_cell(c2$df1, c2$df2, c2$F),
      CommII_before_P = fmt_p(c2$P),
      
      CommI_abs_F = NA_character_,  CommI_abs_P = NA_character_,
      CommI_pres_F = NA_character_, CommI_pres_P = NA_character_,
      CommII_abs_F = NA_character_, CommII_abs_P = NA_character_,
      CommII_pres_F = NA_character_,CommII_pres_P = NA_character_,
      
      CommI_x_Pathogen_F = NA_character_, CommI_x_Pathogen_P = NA_character_,
      CommII_x_Pathogen_F = NA_character_, CommII_x_Pathogen_P = NA_character_
    ))
  }
  
  # ---------- POST ----------
  m  <- lm(Y ~ Treatment * Pathogen, data = sub)
  want_hc3 <- isTRUE(USE_HC3_POST)
  
  an <- safe_type3_record(m, use_hc3 = want_hc3, tp_tag = tp)
  sT  <- extract_term(an, m, "Treatment")
  sP  <- extract_term(an, m, "Pathogen")
  sTP <- extract_term(an, m, "Treatment:Pathogen")
  
  V <- get_vcov_for_emm(m, want_hc3 = want_hc3)
  HC3_USED_EMM_BY_TP[tp] <<- (want_hc3 && HC3_SUPPORTED_SANDWICH)
  
  # Planned contrasts (within pathogen)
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
  
  # Interaction contrasts (difference-in-differences vs No AMF)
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
    Response = "Foliar phosphorus (ppm)",
    Timepoint = unname(tp_labels[tp]),
    
    Treatment_F = make_F_cell(sT$df1, sT$df2, sT$F),
    Treatment_P = fmt_p(sT$P),
    Pathogen_F = make_F_cell(sP$df1, sP$df2, sP$F),
    Pathogen_P = fmt_p(sP$P),
    Treat_x_Pathogen_F = make_F_cell(sTP$df1, sTP$df2, sTP$F),
    Treat_x_Pathogen_P = fmt_p(sTP$P),
    
    CommI_before_F = NA_character_,  CommI_before_P = NA_character_,
    CommII_before_F = NA_character_, CommII_before_P = NA_character_,
    
    CommI_abs_F  = make_F_cell(c1_abs$df1, c1_abs$df2, c1_abs$F),
    CommI_abs_P  = fmt_p(c1_abs$P),
    CommI_pres_F = make_F_cell(c1_pre$df1, c1_pre$df2, c1_pre$F),
    CommI_pres_P = fmt_p(c1_pre$P),
    CommII_abs_F  = make_F_cell(c2_abs$df1, c2_abs$df2, c2_abs$F),
    CommII_abs_P  = fmt_p(c2_abs$P),
    CommII_pres_F = make_F_cell(c2_pre$df1, c2_pre$df2, c2_pre$F),
    CommII_pres_P = fmt_p(c2_pre$P),
    
    CommI_x_Pathogen_F = make_F_cell(i1$df1, i1$df2, i1$F),
    CommI_x_Pathogen_P = fmt_p(i1$P),
    CommII_x_Pathogen_F = make_F_cell(i2$df1, i2$df2, i2$F),
    CommII_x_Pathogen_P = fmt_p(i2$P)
  )
}

tab <- purrr::map_dfr(levels(df$Timepoint), \(tp) run_tp_model(df, tp))

tp_order <- unname(tp_labels[wanted_levels])

tab_out <- tab %>%
  dplyr::select(
    Response, Timepoint,
    
    Treatment_F, Treatment_P,
    Pathogen_F, Pathogen_P,
    Treat_x_Pathogen_F, Treat_x_Pathogen_P,
    
    CommI_before_F, CommI_before_P,
    CommII_before_F, CommII_before_P,
    
    CommI_abs_F, CommI_abs_P,
    CommI_pres_F, CommI_pres_P,
    CommII_abs_F, CommII_abs_P,
    CommII_pres_F, CommII_pres_P,
    
    CommI_x_Pathogen_F, CommI_x_Pathogen_P,
    CommII_x_Pathogen_F, CommII_x_Pathogen_P
  ) %>%
  mutate(Timepoint = factor(Timepoint, levels = tp_order, ordered = TRUE)) %>%
  arrange(Timepoint) %>%
  mutate(Timepoint = as.character(Timepoint))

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
  "; USE_HC3_POST = ", USE_HC3_POST, ". ",
  "Type-III HC3 used for: ", if (length(car_used_tp) > 0) fmt_tp(car_used_tp) else "none",
  "; standard for: ", if (length(car_std_tp) > 0) fmt_tp(car_std_tp) else "none", ". ",
  "Contrasts HC3 used for: ", if (length(emm_used_tp) > 0) fmt_tp(emm_used_tp) else "none",
  "; standard for: ", if (length(emm_std_tp) > 0) fmt_tp(emm_std_tp) else "none", "."
)

cat("\n", FOOTNOTE_2, "\n\n", sep = "")

# ======================= 3) SAVE CSV / XLSX ==================================
csv_file <- file.path(OUT_DIR, "Table_S2_FoliarP_CommunityContrasts.csv")
write.csv(tab_out, csv_file, row.names = FALSE)

if (requireNamespace("openxlsx", quietly = TRUE)) {
  xlsx_file <- file.path(OUT_DIR, "Table_S2_FoliarP_CommunityContrasts.xlsx")
  openxlsx::write.xlsx(tab_out, xlsx_file, overwrite = TRUE)
}

# ======================= 4) SAVE WORD (DOCX) =================================
needed <- c("officer", "flextable")
to_install <- needed[!vapply(needed, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
if (length(to_install) > 0) install.packages(to_install)

library(officer)
library(flextable)

p_cols <- c(
  "Treatment_P","Pathogen_P","Treat_x_Pathogen_P",
  "CommI_before_P","CommII_before_P",
  "CommI_abs_P","CommI_pres_P","CommII_abs_P","CommII_pres_P",
  "CommI_x_Pathogen_P","CommII_x_Pathogen_P"
)
p_num <- lapply(p_cols, function(nm) vapply(tab_out[[nm]], p_to_num, numeric(1)))
names(p_num) <- p_cols

ft <- flextable(tab_out)

# ---- FIXED 3-row header (24 columns EXACTLY) ----
hdr <- data.frame(
  col_keys = names(tab_out),
  
  h1 = c(
    "Response", "Timepoint",
    rep("Type III tests", 6),
    rep("Planned contrasts (vs No AMF)", 4),
    rep("Post contrasts (within pathogen; vs No AMF)", 8),
    rep("Interaction contrasts (diff-in-diff; vs No AMF)", 4)
  ),
  
  h2 = c(
    "Response", "Timepoint",
    "Treatment", "Treatment",
    "Pathogen", "Pathogen",
    "Treatment × Pathogen", "Treatment × Pathogen",
    
    "Community I", "Community I",
    "Community II", "Community II",
    
    "Absent: Comm I", "Absent: Comm I",
    "Absent: Comm II", "Absent: Comm II",
    "Present: Comm I", "Present: Comm I",
    "Present: Comm II", "Present: Comm II",
    
    "Comm I × Pathogen", "Comm I × Pathogen",
    "Comm II × Pathogen", "Comm II × Pathogen"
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

# Safety check (prevents your exact error)
stopifnot(nrow(hdr) == ncol(tab_out))

ft <- set_header_df(ft, mapping = hdr, key = "col_keys")
ft <- merge_h(ft, part = "header")
ft <- valign(ft, part = "header", valign = "center")

# Italic P in header row 3
for (jj in p_cols) {
  ft <- compose(
    ft, part = "header", i = 3, j = jj,
    value = as_paragraph(as_chunk("P", props = fp_text(italic = TRUE)))
  )
}

# Render F cells as F_{df1,df2} value (body)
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

# Grey-fill NA/blank cells for F and P columns
is_blank_cell <- function(x) is.na(x) | trimws(as.character(x)) == ""
stat_cols <- c(F_cols, p_cols)
for (jj in stat_cols) {
  idx_blank <- which(is_blank_cell(tab_out[[jj]]))
  if (length(idx_blank) > 0) {
    ft <- bg(ft, i = idx_blank, j = jj, bg = BLANK_BG, part = "body")
  }
}

# Typography + alignment
ft <- font(ft, fontname = BASE_FONT, part = "all")
ft <- fontsize(ft, size = BASE_SIZE_PT, part = "all")
ft <- bold(ft, part = "header")

ft <- align(ft, align = "center", part = "all")
ft <- align(ft, j = c("Response","Timepoint"), align = "left", part = "body")
ft <- align(ft, j = setdiff(names(tab_out), c("Response","Timepoint")), align = "right", part = "body")

ft <- padding(ft, padding = 1.5, part = "all")

# widths
ft <- width(ft, j = "Response",  width = 1.70)
ft <- width(ft, j = "Timepoint", width = 1.05)
ft <- width(ft, j = F_cols,      width = 0.88)
ft <- width(ft, j = p_cols,      width = 0.52)

# Bold significant blocks (bold BOTH F and P within each pair)
pair_map <- list(
  Treatment_P = "Treatment_F",
  Pathogen_P  = "Pathogen_F",
  Treat_x_Pathogen_P = "Treat_x_Pathogen_F",
  CommI_before_P  = "CommI_before_F",
  CommII_before_P = "CommII_before_F",
  CommI_abs_P     = "CommI_abs_F",
  CommI_pres_P    = "CommI_pres_F",
  CommII_abs_P    = "CommII_abs_F",
  CommII_pres_P   = "CommII_pres_F",
  CommI_x_Pathogen_P  = "CommI_x_Pathogen_F",
  CommII_x_Pathogen_P = "CommII_x_Pathogen_F"
)

for (pname in names(pair_map)) {
  idx <- which(!is.na(p_num[[pname]]) & p_num[[pname]] < BOLD_P_CUTOFF)
  if (length(idx) > 0) {
    ft <- bold(ft, i = idx, j = c(pair_map[[pname]], pname), bold = TRUE, part = "body")
  }
}

# Booktabs rules (clean)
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
docx_file <- file.path(OUT_DIR, "Table_S2_FoliarP_CommunityContrasts.docx")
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
if (file.exists(file.path(OUT_DIR, "Table_S2_FoliarP_CommunityContrasts.xlsx"))) {
  cat(" - ", file.path(OUT_DIR, "Table_S2_FoliarP_CommunityContrasts.xlsx"), "\n", sep = "")
}
cat(" - ", docx_file, "\n", sep = "")
