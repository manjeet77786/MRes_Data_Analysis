###############################################################################
# Lesion severity → BIOMASS-STYLE Table-S2 summary WITH Community × Pathogen
# (Type-III tests + planned contrasts + diff-in-diff interactions), NO PLOTS
#
# Model per timepoint:
#   log1p(lesion_cm) ~ Treatment * Pathogen
#
# Planned contrasts (vs No AMF):
#   - within each Pathogen level (Absent, Present):
#       Community I vs No AMF
#       Community II vs No AMF
#
# Interaction contrasts (diff-in-diff vs No AMF):
#   - Community I × Pathogen
#   - Community II × Pathogen
#
# Outputs:
#   results/Table_S2_Lesion_Community_Pathogen_Interactions.csv
#   results/Table_S2_Lesion_Community_Pathogen_Interactions.xlsx (optional)
#   results/Table_S2_Lesion_Community_Pathogen_Interactions.docx
###############################################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(dplyr)
  library(readxl)
  library(tidyr)
  library(car)
  library(tibble)
  library(purrr)
  library(emmeans)
})

options(contrasts = c("contr.sum","contr.poly"))

# -------------------- USER SETTINGS --------------------
LESION_FILE <- "lesion length.xlsx"  # or .csv
SHEET       <- 1

wanted_levels <- c("Before Pathogen","1 week after","2 week after")
# For lesion you likely only want post, but keep flexible:
keep_timepoints <- c("1 week after", "2 week after")

tp_labels <- c(
  "1 week after" = "1 WPI",
  "2 week after" = "2 WPI"
)

drop_plants <- c("67","68")

OUT_DIR <- "results"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# Robust Type-III term tests (only if your car supports it)
USE_HC3_TYPE3 <- FALSE

# Word style (biomass-like)
LANDSCAPE_DOCX <- TRUE
BASE_FONT      <- "Arial"
BASE_SIZE_PT   <- 9.0
FOOTNOTE_PT    <- 8.25
BOLD_P_CUTOFF  <- 0.05
BLANK_BG       <- "#F0F0F0"

CAPTION_TEXT <- "Table Sx. Type-III ANOVA for lesion length with planned contrasts and Community × Pathogen interactions."
FOOTNOTE_1   <- "Lesion length was analysed after log1p transformation (log_e(1 + cm)) to accommodate zero lesions."
FOOTNOTE_2   <- "Models were fitted separately by timepoint: log1p(lesion) ~ AM fungi (Treatment) × Pathogen."
FOOTNOTE_3   <- paste0("Significant effects (P < ", BOLD_P_CUTOFF, ") are in bold.")

# -------------------- helpers --------------------
pick_first <- function(nms, candidates) {
  hit <- candidates[candidates %in% nms]
  if (length(hit) == 0) NA_character_ else hit[1]
}

map_treatment <- function(x) {
  x <- trimws(as.character(x))
  dplyr::recode(
    x,
    "No AMF"       = "No AM Fungi",
    "No AM Fungi"  = "No AM Fungi",
    "AM_1"         = "Community I",
    "AM_2"         = "Community II",
    "Community I"  = "Community I",
    "Community II" = "Community II",
    .default       = x
  )
}

fix_timepoint <- function(x) {
  x <- trimws(as.character(x))
  dplyr::recode(
    x,
    "2 weeks after" = "2 week after",
    "1 weeks after" = "1 week after",
    .default = x
  )
}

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

safe_type3 <- function(model, use_hc3 = FALSE) {
  if (!use_hc3) return(suppressMessages(car::Anova(model, type = 3)))
  out <- tryCatch(
    suppressMessages(car::Anova(model, type = 3, white.adjust = "hc3")),
    error = function(e) NULL
  )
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

# -------------------- 1) Read --------------------
stopifnot(file.exists(LESION_FILE))

raw <- if (grepl("\\.csv$", LESION_FILE, ignore.case = TRUE)) {
  if (!requireNamespace("readr", quietly = TRUE)) stop("Install readr for CSV input.")
  readr::read_csv(LESION_FILE, show_col_types = FALSE)
} else {
  readxl::read_excel(LESION_FILE, sheet = SHEET)
}

names(raw) <- trimws(names(raw))
raw <- raw %>% mutate(across(where(is.character), ~ trimws(.x)))

nms <- names(raw)
col_amf   <- pick_first(nms, c("AMF", "Treatment"))
col_tp    <- pick_first(nms, c("Timepoint", "Time_point", "Time"))
col_path  <- pick_first(nms, c("Macrophomina", "Pathogen"))
col_les   <- pick_first(nms, c("Lesion length (cm)", "Lesion_length_cm", "Lesion", "lesion_cm", "Lesion_cm"))
col_pid   <- pick_first(nms, c("Plant_ID", "PlantID", "ID"))

if (any(is.na(c(col_amf, col_tp, col_path, col_les)))) {
  stop(
    "Could not detect required columns.\n",
    "Detected:\n",
    "  AMF/Treatment = ", col_amf, "\n",
    "  Timepoint     = ", col_tp, "\n",
    "  Pathogen      = ", col_path, "\n",
    "  Lesion (cm)   = ", col_les, "\n"
  )
}

les <- raw %>%
  transmute(
    Plant_ID  = if (!is.na(col_pid)) .data[[col_pid]] else row_number(),
    Treatment = map_treatment(.data[[col_amf]]),
    Timepoint = fix_timepoint(.data[[col_tp]]),
    Pathogen  = trimws(as.character(.data[[col_path]])),
    lesion_cm = suppressWarnings(as.numeric(.data[[col_les]]))
  ) %>%
  filter(!as.character(Plant_ID) %in% drop_plants) %>%
  filter(Timepoint %in% keep_timepoints) %>%
  mutate(
    Treatment = factor(Treatment, levels = c("No AM Fungi", "Community I", "Community II")),
    Pathogen  = factor(Pathogen, levels = c("Absent","Present")),
    Timepoint = factor(Timepoint, levels = keep_timepoints, ordered = TRUE)
  ) %>%
  filter(is.finite(lesion_cm)) %>%
  droplevels()

# log1p transform handles 0 cm safely
les <- les %>% mutate(log_lesion = log1p(lesion_cm))

# -------------------- 2) Per-timepoint runner --------------------
run_tp <- function(tp) {
  dd <- les %>% filter(Timepoint == tp) %>% droplevels()
  
  if (nrow(dd) < 4 ||
      dplyr::n_distinct(dd$Treatment) < 2 ||
      dplyr::n_distinct(dd$Pathogen) < 2) {
    return(tibble(
      Response = "Lesion length (log1p cm)",
      Timepoint = unname(tp_labels[tp]),
      
      Treatment_F = NA_character_, Treatment_P = NA_character_,
      Pathogen_F  = NA_character_, Pathogen_P  = NA_character_,
      Trt_x_Path_F = NA_character_, Trt_x_Path_P = NA_character_,
      
      CommI_abs_F = NA_character_, CommI_abs_P = NA_character_,
      CommI_pres_F = NA_character_, CommI_pres_P = NA_character_,
      CommII_abs_F = NA_character_, CommII_abs_P = NA_character_,
      CommII_pres_F = NA_character_, CommII_pres_P = NA_character_,
      
      CommI_x_Path_F = NA_character_, CommI_x_Path_P = NA_character_,
      CommII_x_Path_F = NA_character_, CommII_x_Path_P = NA_character_
    ))
  }
  
  m  <- lm(log_lesion ~ Treatment * Pathogen, data = dd)
  an <- safe_type3(m, use_hc3 = USE_HC3_TYPE3)
  
  sT  <- extract_term(an, m, "Treatment")
  sP  <- extract_term(an, m, "Pathogen")
  sTP <- extract_term(an, m, "Treatment:Pathogen")
  
  # planned contrasts within pathogen
  emm_by_pat <- emmeans::emmeans(m, ~ Treatment | Pathogen)
  ctr_within <- contrast(
    emm_by_pat,
    method = list(
      "Community I vs No AMF"  = c(-1,  1,  0),
      "Community II vs No AMF" = c(-1,  0,  1)
    ),
    adjust = "none"
  )
  within_df <- as.data.frame(ctr_within)
  
  c1_abs <- contrast_to_FP(within_df[within_df$Pathogen=="Absent"  & within_df$contrast=="Community I vs No AMF", , drop=FALSE])
  c1_pre <- contrast_to_FP(within_df[within_df$Pathogen=="Present" & within_df$contrast=="Community I vs No AMF", , drop=FALSE])
  c2_abs <- contrast_to_FP(within_df[within_df$Pathogen=="Absent"  & within_df$contrast=="Community II vs No AMF", , drop=FALSE])
  c2_pre <- contrast_to_FP(within_df[within_df$Pathogen=="Present" & within_df$contrast=="Community II vs No AMF", , drop=FALSE])
  
  # diff-in-diff (interaction) contrasts vs No AMF
  emm_cell <- emmeans::emmeans(m, ~ Treatment * Pathogen)
  grid <- as.data.frame(emm_cell)
  grid$key <- paste(grid$Treatment, grid$Pathogen, sep=" | ")
  
  key_order <- c(
    "No AM Fungi | Absent",
    "No AM Fungi | Present",
    "Community I | Absent",
    "Community I | Present",
    "Community II | Absent",
    "Community II | Present"
  )
  emm_ord <- emm_cell[match(key_order, grid$key)]
  
  v_int_C1 <- c(+1, -1, -1, +1, 0, 0)
  v_int_C2 <- c(+1, -1, 0, 0, -1, +1)
  
  ctr_int <- contrast(
    emm_ord,
    method = list(
      "Community I × Pathogen (diff-in-diff)"  = v_int_C1,
      "Community II × Pathogen (diff-in-diff)" = v_int_C2
    ),
    adjust = "none"
  )
  int_df <- as.data.frame(ctr_int)
  
  i1 <- contrast_to_FP(int_df[int_df$contrast=="Community I × Pathogen (diff-in-diff)", , drop=FALSE])
  i2 <- contrast_to_FP(int_df[int_df$contrast=="Community II × Pathogen (diff-in-diff)", , drop=FALSE])
  
  tibble(
    Response = "Lesion length (log1p cm)",
    Timepoint = unname(tp_labels[tp]),
    
    Treatment_F = make_F_cell(sT$df1,  sT$df2,  sT$F),
    Treatment_P = fmt_p(sT$P),
    Pathogen_F  = make_F_cell(sP$df1,  sP$df2,  sP$F),
    Pathogen_P  = fmt_p(sP$P),
    Trt_x_Path_F = make_F_cell(sTP$df1, sTP$df2, sTP$F),
    Trt_x_Path_P = fmt_p(sTP$P),
    
    CommI_abs_F = make_F_cell(c1_abs$df1, c1_abs$df2, c1_abs$F),
    CommI_abs_P = fmt_p(c1_abs$P),
    CommI_pres_F = make_F_cell(c1_pre$df1, c1_pre$df2, c1_pre$F),
    CommI_pres_P = fmt_p(c1_pre$P),
    
    CommII_abs_F = make_F_cell(c2_abs$df1, c2_abs$df2, c2_abs$F),
    CommII_abs_P = fmt_p(c2_abs$P),
    CommII_pres_F = make_F_cell(c2_pre$df1, c2_pre$df2, c2_pre$F),
    CommII_pres_P = fmt_p(c2_pre$P),
    
    CommI_x_Path_F = make_F_cell(i1$df1, i1$df2, i1$F),
    CommI_x_Path_P = fmt_p(i1$P),
    CommII_x_Path_F = make_F_cell(i2$df1, i2$df2, i2$F),
    CommII_x_Path_P = fmt_p(i2$P)
  )
}

tab_out <- purrr::map_dfr(levels(les$Timepoint), run_tp) %>%
  mutate(Timepoint = factor(Timepoint, levels = unname(tp_labels[keep_timepoints]), ordered = TRUE)) %>%
  arrange(Timepoint) %>%
  mutate(Timepoint = as.character(Timepoint))

cat("\nPreview table:\n")
print(tab_out, n = Inf)

# -------------------- Save CSV / XLSX --------------------
csv_file <- file.path(OUT_DIR, "Table_S2_Lesion_Community_Pathogen_Interactions.csv")
write.csv(tab_out, csv_file, row.names = FALSE)

if (requireNamespace("openxlsx", quietly = TRUE)) {
  xlsx_file <- file.path(OUT_DIR, "Table_S2_Lesion_Community_Pathogen_Interactions.xlsx")
  openxlsx::write.xlsx(tab_out, xlsx_file, overwrite = TRUE)
}

# -------------------- Word (biomass-like) --------------------
needed <- c("officer", "flextable")
to_install <- needed[!vapply(needed, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
if (length(to_install) > 0) install.packages(to_install)

library(officer)
library(flextable)

# helper: format F as F_{df1,df2} value
split_F_cell <- function(x) {
  if (is.na(x) || x == "") return(list(df = NA_character_, val = NA_character_))
  x <- trimws(x)
  m <- regexec("^F\\(([^\\)]+)\\)\\s*(.*)$", x)
  r <- regmatches(x, m)[[1]]
  if (length(r) < 3) return(list(df = NA_character_, val = x))
  list(df = gsub("\\s+", "", r[2]), val = trimws(r[3]))
}

# significance (bold BOTH F and P within each pair)
pcols <- c("Treatment_P","Pathogen_P","Trt_x_Path_P",
           "CommI_abs_P","CommI_pres_P","CommII_abs_P","CommII_pres_P",
           "CommI_x_Path_P","CommII_x_Path_P")
pnum <- lapply(pcols, function(nm) vapply(tab_out[[nm]], p_to_num, numeric(1)))
names(pnum) <- pcols

pair_map <- list(
  Treatment_P="Treatment_F",
  Pathogen_P="Pathogen_F",
  Trt_x_Path_P="Trt_x_Path_F",
  CommI_abs_P="CommI_abs_F",
  CommI_pres_P="CommI_pres_F",
  CommII_abs_P="CommII_abs_F",
  CommII_pres_P="CommII_pres_F",
  CommI_x_Path_P="CommI_x_Path_F",
  CommII_x_Path_P="CommII_x_Path_F"
)

ft <- flextable(tab_out)

# 3-row header (biomass-style; robust to column count)
hdr <- data.frame(
  col_keys = names(tab_out),
  h1 = c("Response","Timepoint",
         rep("Type III tests", 6),
         rep("Planned contrasts (vs No AMF)", 8),
         rep("Interaction contrasts (diff-in-diff vs No AMF)", 4)),
  h2 = c("Response","Timepoint",
         "Treatment","Treatment",
         "Pathogen","Pathogen",
         "Treatment × Pathogen","Treatment × Pathogen",
         "Absent: Community I","Absent: Community I",
         "Present: Community I","Present: Community I",
         "Absent: Community II","Absent: Community II",
         "Present: Community II","Present: Community II",
         "Community I × Pathogen","Community I × Pathogen",
         "Community II × Pathogen","Community II × Pathogen"),
  h3 = c("", "",
         "F","P","F","P","F","P",
         "F","P","F","P","F","P","F","P",
         "F","P","F","P"),
  stringsAsFactors = FALSE
)
stopifnot(nrow(hdr) == ncol(tab_out))

ft <- set_header_df(ft, mapping = hdr, key = "col_keys")
ft <- merge_h(ft, part = "header")
ft <- bold(ft, part = "header")
ft <- valign(ft, part = "header", valign = "center")

# Italic P in header row 3
for (jj in pcols) {
  ft <- compose(ft, part="header", i=3, j=jj,
                value = as_paragraph(as_chunk("P", props = fp_text(italic = TRUE))))
}

# Render all F cells with subscript dfs
F_cols <- unlist(pair_map)
for (jj in unique(F_cols)) {
  for (ii in seq_len(nrow(tab_out))) {
    parts <- split_F_cell(tab_out[[jj]][ii])
    if (is.na(parts$df) || is.na(parts$val) || parts$val == "") next
    ft <- compose(
      ft, part="body", i=ii, j=jj,
      value = as_paragraph(as_chunk("F"), as_sub(parts$df), as_chunk(paste0(" ", parts$val)))
    )
  }
}

# Grey-fill blanks
is_blank <- function(x) is.na(x) | trimws(as.character(x)) == ""
stat_cols <- c(unique(F_cols), pcols)
for (jj in stat_cols) {
  idx_blank <- which(is_blank(tab_out[[jj]]))
  if (length(idx_blank) > 0) ft <- bg(ft, i=idx_blank, j=jj, bg=BLANK_BG, part="body")
}

# Typography + alignment
ft <- font(ft, fontname = BASE_FONT, part="all")
ft <- fontsize(ft, size = BASE_SIZE_PT, part="all")
ft <- align(ft, align="center", part="all")
ft <- align(ft, j=c("Response","Timepoint"), align="left", part="body")
ft <- align(ft, j=setdiff(names(tab_out), c("Response","Timepoint")), align="right", part="body")
ft <- padding(ft, padding = 1.5, part="all")

# widths (compact)
ft <- width(ft, j="Response", width=1.75)
ft <- width(ft, j="Timepoint", width=0.9)
ft <- width(ft, j=unique(F_cols), width=0.9)
ft <- width(ft, j=pcols, width=0.55)

# Bold significant pairs
for (pname in names(pair_map)) {
  idx <- which(!is.na(pnum[[pname]]) & pnum[[pname]] < BOLD_P_CUTOFF)
  if (length(idx) > 0) {
    ft <- bold(ft, i=idx, j=c(pair_map[[pname]], pname), bold=TRUE, part="body")
  }
}

# Booktabs rules
ft <- border_remove(ft)
ft <- hline_top(ft, border = fp_border(width=1.2), part="header")
ft <- hline_bottom(ft, border = fp_border(width=0.8), part="header")
ft <- hline_bottom(ft, border = fp_border(width=1.2), part="body")
ft <- set_table_properties(ft, layout="fixed", width=1)

# Footer notes
ft <- add_footer_lines(ft, values = c(FOOTNOTE_1, FOOTNOTE_2, FOOTNOTE_3))
ft <- fontsize(ft, part="footer", size=FOOTNOTE_PT)
ft <- align(ft, part="footer", align="left")
ft <- italic(ft, part="footer")

docx_file <- file.path(OUT_DIR, "Table_S2_Lesion_Community_Pathogen_Interactions.docx")
doc <- read_docx()

has_body_set_default_section <- exists("body_set_default_section", where = asNamespace("officer"), inherits = FALSE)
has_end_landscape <- exists("body_end_section_landscape", where = asNamespace("officer"), inherits = FALSE)

if (LANDSCAPE_DOCX && has_body_set_default_section) {
  doc <- officer::body_set_default_section(
    doc,
    officer::prop_section(page_size = officer::page_size(orient="landscape"))
  )
}

doc <- body_add_par(doc, CAPTION_TEXT, style="Normal")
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
cat(" - ", csv_file, "\n", sep="")
if (file.exists(file.path(OUT_DIR, "Table_S2_Lesion_Community_Pathogen_Interactions.xlsx"))) {
  cat(" - ", file.path(OUT_DIR, "Table_S2_Lesion_Community_Pathogen_Interactions.xlsx"), "\n", sep="")
}
cat(" - ", docx_file, "\n", sep="")
