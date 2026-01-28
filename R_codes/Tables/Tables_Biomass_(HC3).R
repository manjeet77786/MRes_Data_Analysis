###############################################################################
# Biomass → Publication-ready Table-S2-like ANOVA summary (NO PLOTS)
# Outputs:
#   results/Table_S2_like_Biomass.csv
#   results/Table_S2_like_Biomass.xlsx   (optional; needs openxlsx)
#   results/Table_S2_like_Biomass.docx   (Word; needs officer + flextable)
#
# Word table style (top-journal):
#   - booktabs-like: NO vertical lines; clean horizontal rules
#   - merged group headers: AM fungi | Pathogen | AM fungi × Pathogen
#   - merged "Response" cells across timepoints
#   - consistent column widths
#   - caption above + notes inside table footer
#   - significant effects (P < 0.05) bolds BOTH F and P
#
# ONLY ADDITION (NO CHANGE TO STATS):
#   - Auto-document (in FOOTNOTE_2) where HC3 actually got used (or fell back)
#     in THIS run, per timepoint.
#
# ONLY CHANGE (requested now, Word styling only):
#   - In WORD table:
#       * Every F cell is rendered as: F_{df1,df2} value   (df as subscript)
#       * Header "P" is italic
#       * (optional toggle) italicise P values in body (default FALSE)
###############################################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(dplyr)
  library(car)  # note: loads MASS which masks select(); we always use dplyr::select below
})

options(contrasts = c("contr.sum", "contr.poly"))

# ======================= USER SETTINGS =======================================
BIO_FILE <- "Biomass data.xlsx"
drop_plants <- c("67", "68")

wanted_levels <- c("Before Pathogen", "1 week after", "2 week after")
tp_labels <- c(
  "Before Pathogen" = "Before inoculation",
  "1 week after"    = "1 WPI",
  "2 week after"    = "2 WPI"
)

OUT_DIR <- "results"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# Try HC3 Type-III in car::Anova if supported; otherwise falls back to standard
USE_HC3_TYPE3 <- TRUE

# ---- Word table settings ----
LANDSCAPE_DOCX <- TRUE     # TRUE = landscape doc (recommended for wide tables)
BASE_FONT      <- "Times New Roman"
BASE_SIZE_PT   <- 10.5
FOOTNOTE_PT    <- 9
BOLD_P_CUTOFF  <- 0.05

CAPTION_TEXT <- "Type-III ANOVA for biomass traits by timepoint."
FOOTNOTE_2   <- "HC3 (heteroskedasticity-consistent) adjustment was used where supported; otherwise standard Type-III ANOVA."


# NEW (Word-only formatting)
ITALICIZE_P_VALUES <- FALSE   # set TRUE if you also want P values italic in body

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
      labels = c("No AM Fungi", "Community I", "Community II")
    ),
    Timepoint = factor(Timepoint, levels = wanted_levels, ordered = TRUE),
    
    # Derived traits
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

# ---- ORIGINAL safe_type3 (kept) ----
safe_type3 <- function(model, use_hc3 = TRUE) {
  if (!use_hc3) return(suppressMessages(car::Anova(model, type = 3)))
  out <- tryCatch(
    suppressMessages(car::Anova(model, type = 3, white.adjust = "hc3")),
    error = function(e) NULL
  )
  if (is.null(out)) suppressMessages(car::Anova(model, type = 3)) else out
}

# ======================= HC3 DOCUMENTATION (NO CHANGE TO MODELS) ==============
hc3_supported_by_car <- function() {
  dd <- data.frame(Y = rnorm(10), x = gl(2, 5))
  m  <- lm(Y ~ x, data = dd)
  out <- tryCatch(
    car::Anova(m, type = 3, white.adjust = "hc3"),
    error = function(e) e
  )
  !inherits(out, "error")
}

HC3_SUPPORTED <- hc3_supported_by_car()

# Track actual usage per timepoint during this run (filled later)
HC3_USED_BY_TP <- setNames(rep(NA, length(wanted_levels)), wanted_levels)

# Wrapper ONLY to record whether HC3 succeeded; returns same object as safe_type3()
safe_type3_record <- function(model, use_hc3 = TRUE, tp_tag = NA_character_) {
  if (!use_hc3) {
    if (!is.na(tp_tag)) HC3_USED_BY_TP[tp_tag] <<- FALSE
    return(suppressMessages(car::Anova(model, type = 3)))
  }
  
  out <- tryCatch(
    suppressMessages(car::Anova(model, type = 3, white.adjust = "hc3")),
    error = function(e) NULL
  )
  
  used_now <- !is.null(out)
  if (!is.na(tp_tag)) HC3_USED_BY_TP[tp_tag] <<- used_now
  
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

make_F_cell <- function(df1, df2, fval) {
  if (is.na(df1) || is.na(df2) || is.na(fval)) return(NA_character_)
  paste0("F(", fmt_df(df1), ", ", fmt_df(df2), ") ", fmt_f(fval))
}

run_tp_model <- function(dat, response, resp_label, tp) {
  
  sub <- dat %>%
    filter(Timepoint == tp) %>%
    filter(is.finite(.data[[response]])) %>%
    droplevels()
  
  # If nothing to model
  if (nrow(sub) < 3 || dplyr::n_distinct(sub$AMF) < 2) {
    return(tibble(
      Response = resp_label,
      Timepoint = unname(tp_labels[tp]),
      AMF_F = NA_character_, AMF_P = NA_character_,
      Pathogen_F = NA_character_, Pathogen_P = NA_character_,
      AMF_x_Pathogen_F = NA_character_, AMF_x_Pathogen_P = NA_character_,
      AMF_P_num = NA_real_, Pathogen_P_num = NA_real_, AMF_x_Pathogen_P_num = NA_real_
    ))
  }
  
  # Before inoculation: Pathogen not meaningful (often only Absent)
  if (tp == "Before Pathogen" || dplyr::n_distinct(sub$Pathogen) < 2) {
    m  <- lm(reformulate("AMF", response = response), data = sub)
    
    # ONLY change vs your original: call recorder wrapper instead of safe_type3
    an <- safe_type3_record(m, use_hc3 = USE_HC3_TYPE3, tp_tag = tp)
    
    sA <- extract_term(an, m, "AMF")
    
    return(tibble(
      Response = resp_label,
      Timepoint = unname(tp_labels[tp]),
      AMF_F = make_F_cell(sA$df1, sA$df2, sA$F),
      AMF_P = fmt_p(sA$P),
      Pathogen_F = NA_character_, Pathogen_P = NA_character_,
      AMF_x_Pathogen_F = NA_character_, AMF_x_Pathogen_P = NA_character_,
      AMF_P_num = sA$P, Pathogen_P_num = NA_real_, AMF_x_Pathogen_P_num = NA_real_
    ))
  }
  
  # Post timepoints: 2-way model (AMF * Pathogen)
  m  <- lm(reformulate(c("AMF", "Pathogen", "AMF:Pathogen"), response = response), data = sub)
  
  # ONLY change vs your original: call recorder wrapper instead of safe_type3
  an <- safe_type3_record(m, use_hc3 = USE_HC3_TYPE3, tp_tag = tp)
  
  sA  <- extract_term(an, m, "AMF")
  sP  <- extract_term(an, m, "Pathogen")
  sAP <- extract_term(an, m, "AMF:Pathogen")
  
  tibble(
    Response = resp_label,
    Timepoint = unname(tp_labels[tp]),
    AMF_F = make_F_cell(sA$df1, sA$df2, sA$F),
    AMF_P = fmt_p(sA$P),
    Pathogen_F = make_F_cell(sP$df1, sP$df2, sP$F),
    Pathogen_P = fmt_p(sP$P),
    AMF_x_Pathogen_F = make_F_cell(sAP$df1, sAP$df2, sAP$F),
    AMF_x_Pathogen_P = fmt_p(sAP$P),
    AMF_P_num = sA$P, Pathogen_P_num = sP$P, AMF_x_Pathogen_P_num = sAP$P
  )
}

# ======================= 3) RESPONSES TO INCLUDE =============================
responses <- tribble(
  ~Response,               ~var,
  "Total biomass",         "total",
  "Aboveground biomass",   "above",
  "Belowground biomass",   "below",
  "Root : Shoot",          "R_S",
  "Root biomass",          "Root",
  "Shoot biomass",         "Shoot",
  "Leaf biomass",          "Leaf",
  "Panicle biomass",       "Panicle"
)

# ======================= 4) BUILD TABLE ======================================
tab <- purrr::pmap_dfr(
  list(responses$var, responses$Response),
  function(var, label) {
    purrr::map_dfr(levels(bio$Timepoint), \(tp) run_tp_model(bio, var, label, tp))
  }
)

# Ensure order: Response then timepoints
tp_order <- unname(tp_labels[wanted_levels])

tab_out <- tab %>%
  dplyr::select(
    Response, Timepoint,
    AMF_F, AMF_P,
    Pathogen_F, Pathogen_P,
    AMF_x_Pathogen_F, AMF_x_Pathogen_P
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

# ======================= AUTO-FOOTNOTE: DOCUMENT HC3 USED WHERE ===============
tp_short <- c("Before Pathogen"="Before", "1 week after"="1 WPI", "2 week after"="2 WPI")

used_vec <- HC3_USED_BY_TP[wanted_levels]
used_names <- names(used_vec)

used_tp  <- used_names[!is.na(used_vec) & used_vec]
std_tp   <- used_names[!is.na(used_vec) & !used_vec]
unk_tp   <- used_names[is.na(used_vec)]

fmt_tp <- function(x) paste(tp_short[x], collapse = ", ")

hc3_run_line <- paste0(
  "HC3 documentation (this run): car::Anova(white.adjust='hc3') supported = ", HC3_SUPPORTED,
  "; USE_HC3_TYPE3 = ", USE_HC3_TYPE3, ". ",
  if (length(used_tp) > 0) paste0("HC3 used for: ", fmt_tp(used_tp), ". ") else "HC3 used for: none. ",
  if (length(std_tp)  > 0) paste0("Standard Type-III used for: ", fmt_tp(std_tp), ". ") else "",
  if (length(unk_tp)  > 0) paste0("Not evaluated: ", fmt_tp(unk_tp), ". ") else ""
)

cat("\n", hc3_run_line, "\n\n", sep = "")

# Replace FOOTNOTE_2 with exact run info (keeps table same; just documents usage)
FOOTNOTE_2 <- hc3_run_line

# ======================= 5) SAVE CSV / XLSX ==================================
csv_file <- file.path(OUT_DIR, "Table_S2_like_Biomass.csv")
write.csv(tab_out, csv_file, row.names = FALSE)

if (requireNamespace("openxlsx", quietly = TRUE)) {
  xlsx_file <- file.path(OUT_DIR, "Table_S2_like_Biomass.xlsx")
  openxlsx::write.xlsx(tab_out, xlsx_file, overwrite = TRUE)
}

# ======================= 6) SAVE WORD (DOCX) =================================
needed <- c("officer", "flextable")
to_install <- needed[!vapply(needed, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
if (length(to_install) > 0) install.packages(to_install)

library(officer)
library(flextable)

# Convert P strings to numeric for bolding
p_to_num <- function(x) {
  if (is.na(x) || x == "") return(NA_real_)
  x <- trimws(x)
  if (grepl("^<", x)) return(as.numeric(sub("^<", "", x)))
  suppressWarnings(as.numeric(x))
}

p_amf <- vapply(tab_out$AMF_P, p_to_num, numeric(1))
p_pat <- vapply(tab_out$Pathogen_P, p_to_num, numeric(1))
p_int <- vapply(tab_out$AMF_x_Pathogen_P, p_to_num, numeric(1))

# ---- Create flextable with 2-line header (journal style) ----
ft <- flextable(tab_out)

hdr <- data.frame(
  col_keys = names(tab_out),
  line1 = c("Response", "Time", "AM fungi", "AM fungi", "Pathogen", "Pathogen", "AM fungi × Pathogen", "AM fungi × Pathogen"),
  line2 = c("Response", "Time", "F", "P", "F", "P", "F", "P"),
  stringsAsFactors = FALSE
)

ft <- set_header_df(ft, mapping = hdr, key = "col_keys")
ft <- merge_h(ft, part = "header")

# ===== NEW: HEADER styling (italic P in the 2nd header row) =====
P_cols <- c("AMF_P", "Pathogen_P", "AMF_x_Pathogen_P")
for (jj in P_cols) {
  ft <- compose(
    ft, part = "header", i = 2, j = jj,
    value = as_paragraph(as_chunk("P", props = fp_text(italic = TRUE)))
  )
}
# ===============================================================

# ===== NEW: BODY styling — render every F cell as F_{df1,df2} value =====
F_cols <- c("AMF_F", "Pathogen_F", "AMF_x_Pathogen_F")

split_F_cell <- function(x) {
  if (is.na(x) || x == "") return(list(df = NA_character_, val = NA_character_))
  x <- trimws(x)
  
  m <- regexec("^F\\(([^\\)]+)\\)\\s*(.*)$", x)
  r <- regmatches(x, m)[[1]]
  if (length(r) < 3) return(list(df = NA_character_, val = x)) # fallback
  
  df_txt  <- gsub("\\s+", "", r[2])  # "1, 40" -> "1,40"
  val_txt <- trimws(r[3])            # the numeric value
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

if (isTRUE(ITALICIZE_P_VALUES)) {
  ft <- italic(ft, j = P_cols, part = "body")
}
# ============================================================================

# Merge Response cells down (cleaner)
ft <- merge_v(ft, j = "Response", part = "body")
ft <- valign(ft, j = "Response", valign = "top", part = "body")

# Typography + alignment
ft <- font(ft, fontname = BASE_FONT, part = "all")
ft <- fontsize(ft, size = BASE_SIZE_PT, part = "all")
ft <- align(ft, align = "center", part = "all")
ft <- align(ft, j = c("Response", "Timepoint"), align = "left", part = "body")
ft <- padding(ft, padding = 3, part = "all")

# Column widths tuned for Word
ft <- width(ft, j = "Response",  width = 2.0)
ft <- width(ft, j = "Timepoint", width = 1.2)
ft <- width(ft, j = c("AMF_F","Pathogen_F","AMF_x_Pathogen_F"), width = 1.45)
ft <- width(ft, j = c("AMF_P","Pathogen_P","AMF_x_Pathogen_P"), width = 0.75)

ft <- bold(ft, part = "header")

# Bold significant blocks (bold both F and P)
idx_amf <- which(!is.na(p_amf) & p_amf < BOLD_P_CUTOFF)
idx_pat <- which(!is.na(p_pat) & p_pat < BOLD_P_CUTOFF)
idx_int <- which(!is.na(p_int) & p_int < BOLD_P_CUTOFF)

if (length(idx_amf) > 0) ft <- bold(ft, i = idx_amf, j = c("AMF_F","AMF_P"), bold = TRUE, part = "body")
if (length(idx_pat) > 0) ft <- bold(ft, i = idx_pat, j = c("Pathogen_F","Pathogen_P"), bold = TRUE, part = "body")
if (length(idx_int) > 0) ft <- bold(ft, i = idx_int, j = c("AMF_x_Pathogen_F","AMF_x_Pathogen_P"), bold = TRUE, part = "body")

# ---- Booktabs rules (NO vertical lines) ----
ft <- border_remove(ft)
ft <- hline_top(ft, border = fp_border(width = 1.2), part = "header")     # toprule
ft <- hline_bottom(ft, border = fp_border(width = 0.8), part = "header")  # midrule
ft <- hline_bottom(ft, border = fp_border(width = 1.2), part = "body")    # bottomrule

ft <- set_table_properties(ft, layout = "fixed", width = 1)

# Footer notes INSIDE table
ft <- add_footer_lines(ft, values = c(FOOTNOTE_2))
ft <- fontsize(ft, part = "footer", size = FOOTNOTE_PT)
ft <- align(ft, part = "footer", align = "left")
ft <- italic(ft, part = "footer")

# ---- Build Word doc ----
docx_file <- file.path(OUT_DIR, "Table_S2_like_Biomass.docx")
doc <- read_docx()

# Landscape handling without body_add_section()
has_body_set_default_section <- exists("body_set_default_section", where = asNamespace("officer"), inherits = FALSE)
has_end_landscape            <- exists("body_end_section_landscape", where = asNamespace("officer"), inherits = FALSE)

if (LANDSCAPE_DOCX && has_body_set_default_section) {
  # Best: set whole doc to landscape BEFORE adding content
  doc <- officer::body_set_default_section(
    doc,
    officer::prop_section(page_size = officer::page_size(orient = "landscape"))
  )
}

# Caption ABOVE table (journal style)
doc <- body_add_par(doc, CAPTION_TEXT, style = "Normal")
doc <- body_add_flextable(doc, ft)

if (LANDSCAPE_DOCX && !has_body_set_default_section) {
  # Fallback for older officer: landscape section applied to PRECEDING content
  if (has_end_landscape) {
    doc <- officer::body_end_section_landscape(doc)
  } else {
    stop(
      "Your officer version doesn't support body_set_default_section() or body_end_section_landscape().\n",
      "Please run: install.packages('officer')"
    )
  }
}

print(doc, target = docx_file)

# ======================= DONE ===============================================
cat("\nSaved files:\n")
cat(" - ", csv_file, "\n", sep = "")
if (file.exists(file.path(OUT_DIR, "Table_S2_like_Biomass.xlsx"))) {
  cat(" - ", file.path(OUT_DIR, "Table_S2_like_Biomass.xlsx"), "\n", sep = "")
}
cat(" - ", docx_file, "\n", sep = "")
