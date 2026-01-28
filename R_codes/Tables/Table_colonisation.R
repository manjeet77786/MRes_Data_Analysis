###############################################################################
# AMF COLONISATION — TABLE ONLY (NO PLOTS) — FINAL (WIDE Table-S2; FIXED)
# Post-inoculation only (1 WPI, 2 WPI)
# Communities only (AM_1 vs AM_2)
#
# WIDE Table-S2 layout:
#   one row per Metric × Harvest
#   each EFFECT is a column block with F and P
#   (AMF | Pathogen | AMF × Pathogen) × (F, P)
#
# Publication-ready Word:
#   landscape (A4), Times New Roman, fixed widths
#   bold significant F+P within each effect block (not whole row)
#
# Version-safe:
#   - No officer::page_margins needed
#   - Tries flextable::add_header_row; if it errors, fallback header inside body
#
# Outputs:
#   results/Table_Sx_Colonisation_post_only.csv
#   results/Table_Sx_Colonisation_post_only.docx
###############################################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(stringr)
  library(car)
  library(officer)
  library(flextable)
})

HAS_SANDWICH <- requireNamespace("sandwich", quietly = TRUE)
USE_HC3 <- TRUE

# ======================= SETTINGS =============================================
INFILE   <- "AMF colonisation.xlsx"
OUT_DIR  <- "results"
OUT_CSV  <- file.path(OUT_DIR, "Table_Sx_Colonisation_post_only.csv")
OUT_DOCX <- file.path(OUT_DIR, "Table_Sx_Colonisation_post_only.docx")

POST_TIMEPOINTS <- c("1 week after", "2 week after")
tp_map <- c("1 week after" = "1 WPI", "2 week after" = "2 WPI")

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
if (!file.exists(INFILE)) stop("Could not find: ", INFILE)

options(contrasts = c("contr.sum","contr.poly"))

# ======================= HELPERS: F(df1,df2) as subscripts ====================
to_sub <- function(x) {
  subs <- c("0"="₀","1"="₁","2"="₂","3"="₃","4"="₄","5"="₅","6"="₆","7"="₇","8"="₈","9"="₉")
  chars <- strsplit(as.character(x), "")[[1]]
  if (any(!chars %in% names(subs))) return(as.character(x))
  paste0(unname(subs[chars]), collapse = "")
}
F_subscript <- function(df1, df2) paste0("F", to_sub(df1), ",", to_sub(df2))

p_fmt <- function(p) {
  if (is.na(p)) return(NA_character_)
  if (p < 0.001) return("<0.001")
  formatC(p, format = "f", digits = 3)
}

can_add_header_row <- function() "add_header_row" %in% getNamespaceExports("flextable")

# ======================= 1) READ + BUILD % VARIABLES =========================
col_raw <- readxl::read_excel(INFILE)
names(col_raw) <- trimws(names(col_raw))
col_raw[] <- lapply(col_raw, function(x) if (is.character(x)) trimws(x) else x)

col <- col_raw %>%
  dplyr::filter(AMF %in% c("AM_1", "AM_2")) %>%
  dplyr::rename(
    JustHypae    = `Just Hypae`,
    ArbusculeVes = `Arbuscule & Vesicle`,
    AMFAbsent    = `AMF Absent`
  ) %>%
  dplyr::mutate(
    JustHypae    = as.numeric(JustHypae),
    Arbuscule    = as.numeric(Arbuscule),
    Vesicle      = as.numeric(Vesicle),
    ArbusculeVes = as.numeric(ArbusculeVes),
    AMFAbsent    = as.numeric(AMFAbsent),
    
    AMF = factor(
      AMF,
      levels = c("AM_1", "AM_2"),
      labels = c("Community I", "Community II")
    ),
    Pathogen  = factor(Macrophomina, levels = c("Absent", "Present")),
    Timepoint = factor(Timepoint, levels = c("Before Pathogen", "1 week after", "2 week after"), ordered = TRUE),
    
    total_intersections = JustHypae + Arbuscule + Vesicle + ArbusculeVes + AMFAbsent
  ) %>%
  dplyr::filter(Timepoint %in% POST_TIMEPOINTS) %>%
  droplevels()

cat("\n=== Denominator checks (post only; communities only) ===\n")
cat("Rows:", nrow(col), "\n")
cat("Any NA in denominator? ", any(is.na(col$total_intersections)), "\n")
cat("Any zero denominator?  ", any(col$total_intersections == 0, na.rm = TRUE), "\n")
cat("Range denominator:      ", paste(range(col$total_intersections, na.rm = TRUE), collapse = " to "), "\n")

col <- col %>%
  dplyr::mutate(
    pct_total_amf = (JustHypae + Arbuscule + Vesicle + ArbusculeVes) / total_intersections * 100,
    pct_arbuscule = (Arbuscule + ArbusculeVes) / total_intersections * 100,
    pct_vesicle   = (Vesicle + ArbusculeVes) / total_intersections * 100
  )

# ======================= 2) TYPE-III (HC3 optional) ===========================
get_type3 <- function(m) {
  if (isTRUE(USE_HC3) && isTRUE(HAS_SANDWICH)) {
    V <- sandwich::vcovHC(m, type = "HC3")
    car::Anova(m, type = 3, vcov. = V)
  } else {
    car::Anova(m, type = 3)
  }
}

tidy_type3 <- function(m, time_label, metric_label) {
  a   <- get_type3(m)
  df2 <- df.residual(m)
  
  adf <- as.data.frame(a) %>%
    tibble::rownames_to_column("Effect") %>%
    dplyr::filter(Effect %in% c("AMF", "Pathogen", "AMF:Pathogen"))
  
  stat_col <- dplyr::case_when(
    "F value" %in% names(adf) ~ "F value",
    "F" %in% names(adf)       ~ "F",
    TRUE ~ NA_character_
  )
  p_col <- dplyr::case_when(
    "Pr(>F)" %in% names(adf) ~ "Pr(>F)",
    TRUE ~ NA_character_
  )
  
  if (is.na(stat_col) || is.na(p_col)) {
    stop("car::Anova did not return F-tests. Columns were: ", paste(names(adf), collapse = ", "))
  }
  
  adf %>%
    dplyr::mutate(
      Metric  = metric_label,
      Harvest = time_label,
      Effect  = dplyr::recode(
        Effect,
        "AMF"          = "AMF (Community II vs I)",
        "Pathogen"     = "Pathogen (Present vs Absent)",
        "AMF:Pathogen" = "AMF × Pathogen"
      ),
      df1    = Df,
      df2    = df2,
      Stat   = .data[[stat_col]],
      P_num  = .data[[p_col]],
      P      = vapply(P_num, p_fmt, character(1)),
      sig    = !is.na(P_num) & P_num < 0.05,
      F_text = paste0(F_subscript(df1, df2), " = ", formatC(Stat, format = "f", digits = 2))
    ) %>%
    dplyr::select(Metric, Harvest, Effect, F_text, P, sig, P_num)
}

fit_one <- function(df, yvar) {
  lm(reformulate(c("AMF", "Pathogen", "AMF:Pathogen"), response = yvar), data = df)
}

# ======================= 3) RUN PER METRIC × TIMEPOINT ========================
metric_map <- tibble::tibble(
  Metric = c("Total colonisation (%)", "Arbuscular colonisation (%)", "Vesicular colonisation (%)"),
  yvar   = c("pct_total_amf",          "pct_arbuscule",              "pct_vesicle")
)

all_tabs <- list()

for (i in seq_len(nrow(metric_map))) {
  metric_label <- metric_map$Metric[i]
  yvar <- metric_map$yvar[i]
  
  for (tp in POST_TIMEPOINTS) {
    sub <- col %>% dplyr::filter(Timepoint == tp) %>% droplevels()
    
    if (nrow(sub) < 6) stop("Too few rows for: ", metric_label, " at ", tp)
    if (dplyr::n_distinct(sub$AMF) < 2) stop("AMF has <2 levels for: ", metric_label, " at ", tp)
    if (dplyr::n_distinct(sub$Pathogen) < 2) stop("Pathogen has <2 levels for: ", metric_label, " at ", tp)
    
    m <- fit_one(sub, yvar)
    all_tabs[[paste(metric_label, tp)]] <- tidy_type3(m, tp_map[[tp]], metric_label)
  }
}

table_long <- dplyr::bind_rows(all_tabs)

effect_order  <- c("AMF (Community II vs I)", "Pathogen (Present vs Absent)", "AMF × Pathogen")
metric_order  <- metric_map$Metric
harvest_order <- c("1 WPI", "2 WPI")

table_long <- table_long %>%
  dplyr::mutate(
    Metric  = factor(Metric, levels = metric_order, ordered = TRUE),
    Harvest = factor(Harvest, levels = harvest_order, ordered = TRUE),
    Effect  = factor(Effect, levels = effect_order, ordered = TRUE)
  ) %>%
  dplyr::arrange(Metric, Harvest, Effect) %>%
  dplyr::mutate(
    Metric  = as.character(Metric),
    Harvest = as.character(Harvest),
    Effect  = as.character(Effect)
  )

# ======================= 4) WIDE TABLE (FIX: explicit dplyr::select) ==========
wide_disp <- table_long %>%
  dplyr::mutate(
    Effect_key = dplyr::recode(
      Effect,
      "AMF (Community II vs I)"      = "AMF",
      "Pathogen (Present vs Absent)" = "Pathogen",
      "AMF × Pathogen"               = "AMF_x_Pathogen"
    )
  ) %>%
  dplyr::select(Metric, Harvest, Effect_key, F_text, P) %>%
  tidyr::pivot_wider(
    names_from  = Effect_key,
    values_from = c(F_text, P),
    names_sep   = "__"
  )

wide_pnum <- table_long %>%
  dplyr::mutate(
    Effect_key = dplyr::recode(
      Effect,
      "AMF (Community II vs I)"      = "AMF",
      "Pathogen (Present vs Absent)" = "Pathogen",
      "AMF × Pathogen"               = "AMF_x_Pathogen"
    )
  ) %>%
  dplyr::select(Metric, Harvest, Effect_key, P_num) %>%
  tidyr::pivot_wider(
    names_from   = Effect_key,
    values_from  = P_num,
    names_prefix = "Pnum__"
  )

wide_df <- wide_disp %>%
  dplyr::left_join(wide_pnum, by = c("Metric","Harvest")) %>%
  tibble::as_tibble() %>%
  dplyr::select(
    Metric, Harvest,
    F_text__AMF,            P__AMF,
    F_text__Pathogen,       P__Pathogen,
    F_text__AMF_x_Pathogen, P__AMF_x_Pathogen,
    Pnum__AMF, Pnum__Pathogen, Pnum__AMF_x_Pathogen
  )

# ======================= 5) SAVE CSV =========================================
utils::write.csv(
  wide_df %>%
    dplyr::rename(
      AMF_F = F_text__AMF, AMF_P = P__AMF,
      Pathogen_F = F_text__Pathogen, Pathogen_P = P__Pathogen,
      `AMF×Pathogen_F` = F_text__AMF_x_Pathogen, `AMF×Pathogen_P` = P__AMF_x_Pathogen
    ),
  OUT_CSV,
  row.names = FALSE
)

# ======================= 6) WORD TABLE (WIDE; publication-ready) ==============
ft_print <- wide_df %>%
  dplyr::select(
    Metric, Harvest,
    F_text__AMF,            P__AMF,
    F_text__Pathogen,       P__Pathogen,
    F_text__AMF_x_Pathogen, P__AMF_x_Pathogen
  ) %>%
  dplyr::rename(
    AMF_F = F_text__AMF, AMF_P = P__AMF,
    Pathogen_F = F_text__Pathogen, Pathogen_P = P__Pathogen,
    Int_F = F_text__AMF_x_Pathogen, Int_P = P__AMF_x_Pathogen
  )

sig_AMF <- which(!is.na(wide_df$Pnum__AMF) & wide_df$Pnum__AMF < 0.05)
sig_PAT <- which(!is.na(wide_df$Pnum__Pathogen) & wide_df$Pnum__Pathogen < 0.05)
sig_INT <- which(!is.na(wide_df$Pnum__AMF_x_Pathogen) & wide_df$Pnum__AMF_x_Pathogen < 0.05)

make_ft_grouped <- function(ft_print) {
  ft <- flextable::flextable(ft_print)
  ft <- flextable::add_header_row(
    ft,
    values = c(" ", " ", "AMF (Community II vs I)", "Pathogen (Present vs Absent)", "AMF × Pathogen"),
    colwidths = c(1, 1, 2, 2, 2)
  )
  ft <- flextable::set_header_labels(
    ft,
    Metric  = "Metric",
    Harvest = "Harvest",
    AMF_F = "F(df1, df2)", AMF_P = "P",
    Pathogen_F = "F(df1, df2)", Pathogen_P = "P",
    Int_F = "F(df1, df2)", Int_P = "P"
  )
  ft
}

make_ft_fallback <- function(ft_print) {
  header_rows <- tibble::tibble(
    Metric  = c("Metric",  ""),
    Harvest = c("Harvest", ""),
    AMF_F   = c("AMF (Community II vs I)", "F(df1, df2)"),
    AMF_P   = c("", "P"),
    Pathogen_F = c("Pathogen (Present vs Absent)", "F(df1, df2)"),
    Pathogen_P = c("", "P"),
    Int_F   = c("AMF × Pathogen", "F(df1, df2)"),
    Int_P   = c("", "P")
  )
  disp <- dplyr::bind_rows(header_rows, ft_print)
  ft <- flextable::flextable(disp)
  ft <- flextable::merge_at(ft, i = 1, j = 3:4, part = "body")
  ft <- flextable::merge_at(ft, i = 1, j = 5:6, part = "body")
  ft <- flextable::merge_at(ft, i = 1, j = 7:8, part = "body")
  ft <- flextable::delete_part(ft, part = "header")
  ft
}

ft <- NULL
header_in_body <- FALSE
if (can_add_header_row()) {
  ft_try <- try(make_ft_grouped(ft_print), silent = TRUE)
  if (inherits(ft_try, "try-error")) {
    ft <- make_ft_fallback(ft_print)
    header_in_body <- TRUE
  } else {
    ft <- ft_try
    header_in_body <- FALSE
  }
} else {
  ft <- make_ft_fallback(ft_print)
  header_in_body <- TRUE
}

ft <- ft %>%
  flextable::theme_booktabs() %>%
  flextable::font(fontname = "Times New Roman", part = "all") %>%
  flextable::fontsize(size = 10.5, part = "all") %>%
  flextable::padding(padding = 3, part = "all") %>%
  flextable::valign(valign = "top", part = "all") %>%
  flextable::align(align = "left",  j = "Metric", part = "all") %>%
  flextable::align(align = "center", j = c("Harvest","AMF_F","AMF_P","Pathogen_F","Pathogen_P","Int_F","Int_P"), part = "all") %>%
  flextable::set_table_properties(layout = "fixed", width = 1)

# widths (inches)
ft <- flextable::width(ft, j = "Metric",  width = 2.4)
ft <- flextable::width(ft, j = "Harvest", width = 0.8)
ft <- flextable::width(ft, j = c("AMF_F","Pathogen_F","Int_F"), width = 1.25)
ft <- flextable::width(ft, j = c("AMF_P","Pathogen_P","Int_P"), width = 0.75)

# Header tweaks
if (!isTRUE(header_in_body)) {
  ft <- flextable::bold(ft, part = "header", bold = TRUE)
  ft <- flextable::italic(ft, j = c("AMF_P","Pathogen_P","Int_P"), part = "header")
  ft <- flextable::bold(ft, j = "Metric", part = "body", bold = TRUE)
} else {
  ft <- flextable::bold(ft, i = 1:2, part = "body", bold = TRUE)
  ft <- flextable::italic(ft, i = 2, j = c(4,6,8), part = "body")
  ft <- flextable::hline(ft, i = 2, part = "body",
                         border = flextable::fp_border(color = "black", width = 1))
  ft <- flextable::bold(ft, i = 3:(nrow(ft_print)+2), j = "Metric", part = "body", bold = TRUE)
}

# Bold significant blocks (F+P only)
if (!isTRUE(header_in_body)) {
  if (length(sig_AMF) > 0) ft <- flextable::bold(ft, i = sig_AMF, j = c("AMF_F","AMF_P"), bold = TRUE, part = "body")
  if (length(sig_PAT) > 0) ft <- flextable::bold(ft, i = sig_PAT, j = c("Pathogen_F","Pathogen_P"), bold = TRUE, part = "body")
  if (length(sig_INT) > 0) ft <- flextable::bold(ft, i = sig_INT, j = c("Int_F","Int_P"), bold = TRUE, part = "body")
} else {
  if (length(sig_AMF) > 0) ft <- flextable::bold(ft, i = sig_AMF + 2, j = 3:4, bold = TRUE, part = "body")
  if (length(sig_PAT) > 0) ft <- flextable::bold(ft, i = sig_PAT + 2, j = 5:6, bold = TRUE, part = "body")
  if (length(sig_INT) > 0) ft <- flextable::bold(ft, i = sig_INT + 2, j = 7:8, bold = TRUE, part = "body")
}

footer_note <- paste0(
  "Notes: Post-inoculation only (1 WPI, 2 WPI). Communities only (Community I, Community II). ",
  "Per metric × harvest, models were fitted as Y ~ AMF × Pathogen and tested with Type-III ANOVA (car). ",
  if (isTRUE(USE_HC3) && isTRUE(HAS_SANDWICH)) "Inference used HC3-robust standard errors (sandwich::vcovHC, HC3). " else "Inference used conventional standard errors. ",
  "Colonisation percentages were computed from intersection counts as in the primary colonisation script."
)
ft <- flextable::add_footer_lines(ft, values = footer_note)
ft <- flextable::fontsize(ft, part = "footer", size = 9)
ft <- flextable::font(ft, part = "footer", fontname = "Times New Roman")

# ======================= 7) BUILD DOCX (Landscape) ============================
caption_text <- "Table Sx. Post-inoculation effects of pathogen and AM fungal community on root colonisation metrics."

ps <- officer::page_size(orient = "landscape", width = 11.69, height = 8.27)
sect_landscape <- officer::prop_section(page_size = ps)

doc <- officer::read_docx()
doc <- officer::body_set_default_section(doc, value = sect_landscape)

cap_fp <- officer::fp_text(font.size = 10.5, bold = TRUE, font.family = "Times New Roman")
doc <- officer::body_add_fpar(doc, officer::fpar(officer::ftext(caption_text, prop = cap_fp)))

doc <- flextable::body_add_flextable(doc, value = ft)

print(doc, target = OUT_DOCX)

cat("\nSaved Word table:", OUT_DOCX, "\n")
cat("Saved CSV table :", OUT_CSV, "\n")
