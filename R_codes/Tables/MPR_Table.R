###############################################################################
# Mycorrhizal Phosphorus Response (MPR) — TABLE ONLY (NO PLOTS)
# FINAL (aligned with your Colonisation/SES/MGR logic):
#
# 1) Compute MPR (%) using No-AMF baseline within each Harvest × Pathogen
# 2) Keep ONLY mycorrhizal plants (Community I, Community II) for inference
# 3) Per harvest (1 WPI and 2 WPI), fit:  lm(MPR ~ AMF * Pathogen)
# 4) Output TWO tables:
#    A) Type-III ANOVA wide table (AMF | Pathogen | AMF×Pathogen) with F(df1,df2) and P
#    B) Simple effects: Pathogen within each AMF community (Present − Absent)
#       - shows ΔMPR (%), SE, df, t, P  (uses same vcov as model: HC3 if available)
#
# Outputs:
#   results/Table_Sx_MPR_TypeIII_post.docx
#   results/Table_Sx_MPR_TypeIII_post.csv
#   results/Table_Sx_MPR_PathogenWithinAMF_post.docx
#   results/Table_Sx_MPR_PathogenWithinAMF_post.csv
###############################################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(stringr)
  library(car)
  library(emmeans)
  library(officer)
  library(flextable)
})

options(contrasts = c("contr.sum","contr.poly"))

# ======================= SETTINGS ============================================
XRF_FILE <- "XRF_data.xlsx"
OUT_DIR  <- "results"

OUT_DOCX_A <- file.path(OUT_DIR, "Table_Sx_MPR_TypeIII_post.docx")
OUT_CSV_A  <- file.path(OUT_DIR, "Table_Sx_MPR_TypeIII_post.csv")

OUT_DOCX_B <- file.path(OUT_DIR, "Table_Sx_MPR_PathogenWithinAMF_post.docx")
OUT_CSV_B  <- file.path(OUT_DIR, "Table_Sx_MPR_PathogenWithinAMF_post.csv")

drop_plants <- c("67","68")

POST_TIMEPOINTS <- c("1 week after", "2 week after")
tp_map <- c("1 week after" = "1 WPI", "2 week after" = "2 WPI")

wanted_timepoints <- c("Before Pathogen", "1 week after", "2 week after")

USE_HC3 <- TRUE
HAS_SANDWICH <- requireNamespace("sandwich", quietly = TRUE)
if (isTRUE(USE_HC3) && !HAS_SANDWICH) {
  message("NOTE: package 'sandwich' not installed -> HC3 disabled; using classical vcov().")
  USE_HC3 <- FALSE
}

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
if (!file.exists(XRF_FILE)) stop("Could not find: ", XRF_FILE)

# ======================= HELPERS =============================================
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

get_vcov_for <- function(m) {
  if (isTRUE(USE_HC3) && isTRUE(HAS_SANDWICH)) sandwich::vcovHC(m, type = "HC3") else vcov(m)
}

get_type3 <- function(m) {
  if (isTRUE(USE_HC3) && isTRUE(HAS_SANDWICH)) {
    V <- sandwich::vcovHC(m, type = "HC3")
    suppressMessages(car::Anova(m, type = 3, vcov. = V))
  } else {
    car::Anova(m, type = 3)
  }
}

# emmeans: p column differs across versions
pick_p_from_emm_summary <- function(sm_df) {
  candidates <- c("p.value", "p.value.", "p.value..", "Pr(>|t|)", "Pr(>|z|)", "pval", "p")
  hit <- intersect(candidates, names(sm_df))
  if (length(hit) > 0) return(as.numeric(sm_df[[hit[1]]]))
  rep(NA_real_, nrow(sm_df))
}

# ======================= 1) READ + CLEAN =====================================
xrf_raw <- readxl::read_excel(XRF_FILE)
names(xrf_raw) <- trimws(names(xrf_raw))
xrf_raw[] <- lapply(xrf_raw, function(x) if (is.character(x)) trimws(x) else x)

# ======================= 2) TIDY XRF DATA ====================================
mpr_all <- xrf_raw %>%
  dplyr::rename(
    Pathogen = Macrophomina,
    P_ppm    = `P   (ppm)`
  ) %>%
  dplyr::filter(!as.character(Plant_ID) %in% drop_plants) %>%
  dplyr::filter(Timepoint %in% wanted_timepoints) %>%
  dplyr::mutate(
    AMF = dplyr::recode(
      as.character(AMF),
      "No AMF"       = "No AM Fungi",
      "AM_1"         = "Community I",
      "AM_2"         = "Community II",
      "No AM Fungi"  = "No AM Fungi",
      "Community I"  = "Community I",
      "Community II" = "Community II",
      .default       = as.character(AMF)
    ),
    Pathogen  = factor(Pathogen, levels = c("Absent", "Present")),
    AMF       = factor(AMF, levels = c("No AM Fungi","Community I","Community II")),
    Timepoint = factor(Timepoint, levels = wanted_timepoints, ordered = TRUE),
    P_ppm     = as.numeric(P_ppm)
  )

# ======================= 3) COMPUTE MPR (uses No-AMF baseline) =================
mpr_all <- mpr_all %>%
  dplyr::group_by(Timepoint, Pathogen) %>%
  dplyr::mutate(
    mean_P_NoAM = mean(P_ppm[AMF == "No AM Fungi"], na.rm = TRUE),
    MPR = ifelse(is.finite(mean_P_NoAM) & mean_P_NoAM != 0,
                 (P_ppm - mean_P_NoAM) / mean_P_NoAM * 100,
                 NA_real_)
  ) %>%
  dplyr::ungroup()

mpr_df <- mpr_all %>%
  dplyr::filter(Timepoint %in% POST_TIMEPOINTS) %>%
  dplyr::filter(AMF %in% c("Community I","Community II")) %>%
  dplyr::filter(is.finite(MPR)) %>%
  droplevels()

cat("\n=== MPR dataset check (post only; communities only) ===\n")
print(with(mpr_df, table(Timepoint, AMF, Pathogen)))
cat("Rows:", nrow(mpr_df), "\n")
cat("HC3 enabled? ", if (isTRUE(USE_HC3)) "YES" else "NO", "\n\n")

# ======================= 4) TYPE-III TABLE (A) ================================
tidy_type3 <- function(m, harvest_label) {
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
      Harvest = harvest_label,
      Effect  = dplyr::recode(
        Effect,
        "AMF"          = "AMF (Community II vs I)",
        "Pathogen"     = "Pathogen (Present vs Absent)",
        "AMF:Pathogen" = "AMF x Pathogen"
      ),
      df1   = as.integer(Df),
      df2   = as.integer(df2),
      Stat  = as.numeric(.data[[stat_col]]),
      P_num = as.numeric(.data[[p_col]]),
      P     = vapply(P_num, p_fmt, character(1)),
      sig   = !is.na(P_num) & P_num < 0.05,
      F_txt = paste0(F_subscript(df1, df2), " = ", formatC(Stat, format = "f", digits = 2))
    ) %>%
    dplyr::select(Harvest, Effect, F_txt, P, sig, P_num)
}

fit_one_tp <- function(tp) {
  sub <- mpr_df %>% dplyr::filter(Timepoint == tp) %>% droplevels()
  if (nrow(sub) < 6) stop("Too few rows at: ", tp)
  if (dplyr::n_distinct(sub$AMF) < 2) stop("AMF has <2 levels at: ", tp)
  if (dplyr::n_distinct(sub$Pathogen) < 2) stop("Pathogen has <2 levels at: ", tp)
  lm(MPR ~ AMF * Pathogen, data = sub)
}

type3_tabs <- list()
fits <- list()

for (tp in POST_TIMEPOINTS) {
  m <- fit_one_tp(tp)
  fits[[tp]] <- m
  type3_tabs[[tp]] <- tidy_type3(m, tp_map[[tp]])
}

tableA_long <- dplyr::bind_rows(type3_tabs) %>%
  dplyr::mutate(
    Harvest = factor(Harvest, levels = c("1 WPI","2 WPI")),
    Effect  = factor(Effect, levels = c("AMF (Community II vs I)",
                                        "Pathogen (Present vs Absent)",
                                        "AMF x Pathogen"))
  ) %>%
  dplyr::arrange(Harvest, Effect) %>%
  dplyr::mutate(Harvest = as.character(Harvest), Effect = as.character(Effect))

# ---- Wide A (mask-safe: explicit dplyr::recode + dplyr::select) ----
wideA_disp <- tableA_long %>%
  dplyr::mutate(
    Effect_key = dplyr::recode(
      as.character(Effect),
      "AMF (Community II vs I)"      = "AMF",
      "Pathogen (Present vs Absent)" = "Pathogen",
      "AMF x Pathogen"               = "AMF_x_Pathogen"
    )
  ) %>%
  dplyr::select(Harvest, Effect_key, F_txt, P) %>%
  tidyr::pivot_wider(
    names_from  = Effect_key,
    values_from = c(F_txt, P),
    names_sep   = "__"
  )

wideA_pnum <- tableA_long %>%
  dplyr::mutate(
    Effect_key = dplyr::recode(
      as.character(Effect),
      "AMF (Community II vs I)"      = "AMF",
      "Pathogen (Present vs Absent)" = "Pathogen",
      "AMF x Pathogen"               = "AMF_x_Pathogen"
    )
  ) %>%
  dplyr::select(Harvest, Effect_key, P_num) %>%
  tidyr::pivot_wider(
    names_from   = Effect_key,
    values_from  = P_num,
    names_prefix = "Pnum__"
  )

wideA <- wideA_disp %>%
  dplyr::left_join(wideA_pnum, by = "Harvest") %>%
  tibble::as_tibble() %>%
  dplyr::select(
    Harvest,
    F_txt__AMF,            P__AMF,
    F_txt__Pathogen,       P__Pathogen,
    F_txt__AMF_x_Pathogen, P__AMF_x_Pathogen,
    Pnum__AMF, Pnum__Pathogen, Pnum__AMF_x_Pathogen
  )

# Save CSV A
utils::write.csv(
  wideA %>%
    dplyr::rename(
      AMF_F = F_txt__AMF, AMF_P = P__AMF,
      Pathogen_F = F_txt__Pathogen, Pathogen_P = P__Pathogen,
      `AMF×Pathogen_F` = F_txt__AMF_x_Pathogen, `AMF×Pathogen_P` = P__AMF_x_Pathogen
    ),
  OUT_CSV_A,
  row.names = FALSE
)

# Word A (use add_header_row — you have it working now in your newer scripts)
ftA_print <- wideA %>%
  dplyr::select(
    Harvest,
    F_txt__AMF,            P__AMF,
    F_txt__Pathogen,       P__Pathogen,
    F_txt__AMF_x_Pathogen, P__AMF_x_Pathogen
  ) %>%
  dplyr::rename(
    AMF_F = F_txt__AMF, AMF_P = P__AMF,
    Pathogen_F = F_txt__Pathogen, Pathogen_P = P__Pathogen,
    Int_F = F_txt__AMF_x_Pathogen, Int_P = P__AMF_x_Pathogen
  )

ftA <- flextable::flextable(ftA_print)

ftA <- flextable::add_header_row(
  ftA,
  values = c(" ", "AMF (Community II vs I)", "Pathogen (Present vs Absent)", "AMF x Pathogen"),
  colwidths = c(1, 2, 2, 2)
)

ftA <- flextable::set_header_labels(
  ftA,
  Harvest    = "Harvest",
  AMF_F      = "F(df1, df2)", AMF_P = "P",
  Pathogen_F = "F(df1, df2)", Pathogen_P = "P",
  Int_F      = "F(df1, df2)", Int_P = "P"
)

ftA <- ftA %>%
  flextable::theme_booktabs() %>%
  flextable::font(fontname = "Times New Roman", part = "all") %>%
  flextable::fontsize(size = 10.5, part = "all") %>%
  flextable::padding(padding = 3, part = "all") %>%
  flextable::valign(valign = "top", part = "all") %>%
  flextable::bold(part = "header", bold = TRUE) %>%
  flextable::italic(j = c("AMF_P","Pathogen_P","Int_P"), part = "header") %>%
  flextable::align(align = "left",  j = "Harvest", part = "all") %>%
  flextable::align(align = "center",
                   j = c("AMF_F","AMF_P","Pathogen_F","Pathogen_P","Int_F","Int_P"),
                   part = "all") %>%
  flextable::set_table_properties(layout = "fixed", width = 1)

ftA <- flextable::width(ftA, j = "Harvest", width = 0.9)
ftA <- flextable::width(ftA, j = c("AMF_F","Pathogen_F","Int_F"), width = 1.35)
ftA <- flextable::width(ftA, j = c("AMF_P","Pathogen_P","Int_P"), width = 0.75)

sigA_AMF <- which(!is.na(wideA$Pnum__AMF) & wideA$Pnum__AMF < 0.05)
sigA_PAT <- which(!is.na(wideA$Pnum__Pathogen) & wideA$Pnum__Pathogen < 0.05)
sigA_INT <- which(!is.na(wideA$Pnum__AMF_x_Pathogen) & wideA$Pnum__AMF_x_Pathogen < 0.05)

if (length(sigA_AMF) > 0) ftA <- flextable::bold(ftA, i = sigA_AMF, j = c("AMF_F","AMF_P"), bold = TRUE, part = "body")
if (length(sigA_PAT) > 0) ftA <- flextable::bold(ftA, i = sigA_PAT, j = c("Pathogen_F","Pathogen_P"), bold = TRUE, part = "body")
if (length(sigA_INT) > 0) ftA <- flextable::bold(ftA, i = sigA_INT, j = c("Int_F","Int_P"), bold = TRUE, part = "body")
ftA <- flextable::bold(ftA, j = "Harvest", bold = TRUE, part = "body")

footerA <- paste0(
  "Notes: Post-inoculation only (1 WPI, 2 WPI). Models were fitted per harvest as MPR ~ AMF × Pathogen using mycorrhizal plants only. ",
  "MPR was calculated relative to the No-AMF baseline within each harvest × pathogen combination. ",
  if (isTRUE(USE_HC3) && isTRUE(HAS_SANDWICH)) "Inference used HC3-robust standard errors (sandwich::vcovHC, HC3)." else "Inference used conventional standard errors."
)
ftA <- flextable::add_footer_lines(ftA, values = footerA)
ftA <- flextable::fontsize(ftA, part = "footer", size = 9)
ftA <- flextable::font(ftA, part = "footer", fontname = "Times New Roman")

captionA <- "Table Sx-A. Type-III ANOVA summary for mycorrhizal phosphorus response (MPR) at post-inoculation harvests."

ps <- officer::page_size(orient = "landscape", width = 11.69, height = 8.27)
sect_land <- officer::prop_section(page_size = ps)

docA <- officer::read_docx()
docA <- officer::body_set_default_section(docA, value = sect_land)

cap_fp <- officer::fp_text(font.size = 10.5, bold = TRUE, font.family = "Times New Roman")
docA <- officer::body_add_fpar(docA, officer::fpar(officer::ftext(captionA, prop = cap_fp)))
docA <- flextable::body_add_flextable(docA, value = ftA)

print(docA, target = OUT_DOCX_A)

# ======================= 5) SIMPLE EFFECTS TABLE (B) ==========================
simple_list <- list()

for (tp in POST_TIMEPOINTS) {
  m <- fits[[tp]]
  V <- get_vcov_for(m)
  
  emm <- suppressMessages(try(emmeans::emmeans(m, ~ Pathogen | AMF, vcov. = V), silent = TRUE))
  if (inherits(emm, "try-error")) emm <- emmeans::emmeans(m, ~ Pathogen | AMF)
  
  ctr <- emmeans::contrast(emm, method = "revpairwise")  # Present - Absent
  sm  <- as.data.frame(summary(ctr, infer = TRUE))
  sm$p_use <- pick_p_from_emm_summary(sm)
  
  out <- sm %>%
    transmute(
      Harvest = tp_map[[tp]],
      AMF = as.character(AMF),
      Contrast = as.character(contrast),
      delta_MPR = estimate,
      SE = SE,
      df = df,
      t = t.ratio,
      p = as.numeric(p_use),
      P = vapply(as.numeric(p_use), p_fmt, character(1))
    )
  
  simple_list[[tp]] <- out
}

tableB <- bind_rows(simple_list) %>%
  mutate(
    Harvest = factor(Harvest, levels = c("1 WPI","2 WPI")),
    AMF = factor(AMF, levels = c("Community I","Community II"))
  ) %>%
  arrange(Harvest, AMF) %>%
  mutate(Harvest = as.character(Harvest), AMF = as.character(AMF))

utils::write.csv(tableB, OUT_CSV_B, row.names = FALSE)

ftB_print <- tableB %>%
  mutate(
    delta_MPR = formatC(delta_MPR, format = "f", digits = 2),
    SE        = formatC(SE,        format = "f", digits = 2),
    t         = formatC(t,         format = "f", digits = 2),
    df        = ifelse(is.na(df), NA_character_, formatC(df, format = "f", digits = 1))
  ) %>%
  select(Harvest, AMF, Contrast, delta_MPR, SE, df, t, P) %>%
  rename(`ΔMPR (Present−Absent)` = delta_MPR)

ftB <- flextable::flextable(ftB_print) %>%
  flextable::theme_booktabs() %>%
  flextable::font(fontname = "Times New Roman", part = "all") %>%
  flextable::fontsize(size = 10.5, part = "all") %>%
  flextable::bold(part = "header", bold = TRUE) %>%
  flextable::padding(padding = 3, part = "all") %>%
  flextable::valign(valign = "top", part = "all") %>%
  flextable::align(align = "left",   j = c("Harvest","AMF","Contrast"), part = "all") %>%
  flextable::align(align = "center", j = c("ΔMPR (Present−Absent)","SE","df","t","P"), part = "all") %>%
  flextable::set_table_properties(layout = "fixed", width = 1)

sigB <- which(!is.na(tableB$p) & tableB$p < 0.05)
if (length(sigB) > 0) ftB <- flextable::bold(ftB, i = sigB, j = c("ΔMPR (Present−Absent)","P"), bold = TRUE, part = "body")

footerB <- paste0(
  "Notes: Simple effects derived from the same per-harvest interaction model (MPR ~ AMF × Pathogen). ",
  "Contrast is Present − Absent within each AMF community. ",
  if (isTRUE(USE_HC3) && isTRUE(HAS_SANDWICH)) "Standard errors used HC3 robust vcov." else "Standard errors used conventional vcov."
)
ftB <- flextable::add_footer_lines(ftB, values = footerB)
ftB <- flextable::fontsize(ftB, part = "footer", size = 9)
ftB <- flextable::font(ftB, part = "footer", fontname = "Times New Roman")

captionB <- "Table Sx-B. Pathogen effect on mycorrhizal phosphorus response (MPR) within each AMF community at post-inoculation harvests."

docB <- officer::read_docx()
docB <- officer::body_set_default_section(docB, value = sect_land)
docB <- officer::body_add_fpar(docB, officer::fpar(officer::ftext(captionB, prop = cap_fp)))
docB <- flextable::body_add_flextable(docB, value = ftB)

print(docB, target = OUT_DOCX_B)

cat("\nSaved:\n")
cat(" A) Type-III table DOCX:", OUT_DOCX_A, "\n")
cat(" A) Type-III table CSV :", OUT_CSV_A,  "\n")
cat(" B) Simple effects DOCX:", OUT_DOCX_B, "\n")
cat(" B) Simple effects CSV :", OUT_CSV_B,  "\n")
cat("HC3 used? ", if (isTRUE(USE_HC3)) "YES" else "NO", "\n")
