###############################################################################
# CROSS-VERIFY REPORTED AM ROOT COLONISATION NUMBERS (raw means + EMMs)
# FIXED: use dplyr::select explicitly (avoids masked select() error)
# EXTRA: suppress noisy numeric-coercion warnings + report NA counts
###############################################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(emmeans)
})

options(contrasts = c("contr.sum", "contr.poly"))

# ---------------------------- USER SETTINGS -----------------------------------
INFILE_OPTS <- c("AMF colonisation.xlsx", "AMF colonisation.xls", "AMF colonisation.csv")
TOL_1DP <- 0.05  # tolerance in percentage points AFTER rounding to 1 dp comparison

# ---------------------------- small helpers -----------------------------------
stop_if_missing <- function(x, msg) if (length(x) == 0 || is.na(x) || x == "") stop(msg, call. = FALSE)

pick_col <- function(nms, patterns) {
  for (p in patterns) {
    hit <- nms[stringr::str_detect(tolower(nms), tolower(p))]
    if (length(hit) > 0) return(hit[1])
  }
  return(NA_character_)
}

fmt1 <- function(x) ifelse(is.na(x), NA, round(x, 1))

get_mean <- function(df_sum, timepoint, amf, pathogen = NULL) {
  out <- dplyr::filter(df_sum, Timepoint == timepoint, AMF == amf)
  if (!is.null(pathogen)) out <- dplyr::filter(out, Pathogen == pathogen)
  if (nrow(out) == 0) return(NA_real_)
  out$mean_pct[1]
}

get_emm <- function(emm_df, timepoint, amf, pathogen = NULL) {
  out <- dplyr::filter(emm_df, Timepoint == timepoint, AMF == amf)
  if (!is.null(pathogen)) out <- dplyr::filter(out, Pathogen == pathogen)
  if (nrow(out) == 0) return(NA_real_)
  out$emmean[1]
}

check_one <- function(label, expected, raw, emm) {
  exp1 <- fmt1(expected)
  raw1 <- fmt1(raw)
  emm1 <- fmt1(emm)
  
  d_raw <- ifelse(is.na(raw1), NA, abs(raw1 - exp1))
  d_emm <- ifelse(is.na(emm1), NA, abs(emm1 - exp1))
  
  best <- ifelse(is.na(d_raw) & is.na(d_emm), "MISSING",
                 ifelse(is.na(d_emm) | (!is.na(d_raw) & d_raw <= d_emm), "RAW", "EMM"))
  best_d <- ifelse(best == "RAW", d_raw, ifelse(best == "EMM", d_emm, NA))
  
  pass <- !is.na(best_d) && best_d <= TOL_1DP
  
  cat("\n", strrep("-", 90), "\n", sep = "")
  cat(label, "\n", sep = "")
  cat(sprintf("Expected: %.1f\n", exp1))
  cat(sprintf("Observed (raw mean): %s\n", ifelse(is.na(raw1), "NA", sprintf("%.1f", raw1))))
  cat(sprintf("Observed (EMM):      %s\n", ifelse(is.na(emm1), "NA", sprintf("%.1f", emm1))))
  cat(sprintf("Closest: %s (|diff| = %s pp)  ==>  %s\n",
              best,
              ifelse(is.na(best_d), "NA", format(best_d, nsmall = 1)),
              ifelse(pass, "PASS", "FAIL")))
}

# ------------------------------ 1) Read file ---------------------------------
infile <- INFILE_OPTS[file.exists(INFILE_OPTS)][1]
stop_if_missing(infile, "Could not find input file. Put 'AMF colonisation.xlsx' in your working directory (or edit INFILE_OPTS).")

if (tolower(tools::file_ext(infile)) %in% c("xlsx","xls")) {
  raw <- readxl::read_excel(infile)
} else {
  raw <- read.csv(infile, check.names = FALSE)
}

nms <- names(raw)

# detect key columns robustly
col_amf  <- pick_col(nms, c("^amf$", "am fungi", "am_f"))
col_path <- pick_col(nms, c("macrophomina", "pathogen"))
col_time <- pick_col(nms, c("^timepoint$", "time point", "^time$"))

stop_if_missing(col_amf,  "Couldn't find AMF column (expected something like 'AMF').")
stop_if_missing(col_path, "Couldn't find pathogen column (expected 'Macrophomina' or similar).")
stop_if_missing(col_time, "Couldn't find Timepoint column (expected 'Timepoint').")

col_hy  <- pick_col(nms, c("just\\s*hypae", "just\\s*hyphae"))
col_arb <- pick_col(nms, c("^arbuscule$", "arbuscules?$"))
col_ves <- pick_col(nms, c("^vesicle$", "vesicles?$"))
col_av  <- pick_col(nms, c("arbuscule\\s*&\\s*vesicle", "arbuscule.*vesicle"))
col_abs <- pick_col(nms, c("amf\\s*absent", "am fungi\\s*absent"))

stop_if_missing(col_hy,  "Couldn't find 'Just Hypae/Hyphae' column.")
stop_if_missing(col_arb, "Couldn't find 'Arbuscule' column.")
stop_if_missing(col_ves, "Couldn't find 'Vesicle' column.")
stop_if_missing(col_av,  "Couldn't find 'Arbuscule & Vesicle' column.")
stop_if_missing(col_abs, "Couldn't find 'AMF Absent' column.")

# ------------------------------ 2) Recompute % -------------------------------
col <- raw %>%
  dplyr::rename(
    AMF_raw       = all_of(col_amf),
    Pathogen_raw  = all_of(col_path),
    Timepoint_raw = all_of(col_time),
    JustHypae     = all_of(col_hy),
    Arbuscule     = all_of(col_arb),
    Vesicle       = all_of(col_ves),
    ArbusculeVes  = all_of(col_av),
    AMFAbsent     = all_of(col_abs)
  ) %>%
  dplyr::mutate(
    AMF_raw       = as.character(AMF_raw),
    Pathogen_raw  = as.character(Pathogen_raw),
    Timepoint_raw = as.character(Timepoint_raw),
    
    AMF = dplyr::case_when(
      AMF_raw %in% c("AM_1","AM1","1","I","Community I","CommunityI") ~ "Community I",
      AMF_raw %in% c("AM_2","AM2","2","II","Community II","CommunityII") ~ "Community II",
      TRUE ~ AMF_raw
    ),
    AMF = factor(AMF, levels = c("Community I","Community II")),
    
    Pathogen = dplyr::case_when(
      str_to_lower(Pathogen_raw) %in% c("absent","no","0","false","none","control") ~ "Absent",
      str_to_lower(Pathogen_raw) %in% c("present","yes","1","true","inoculated","inoc") ~ "Present",
      TRUE ~ Pathogen_raw
    ),
    Pathogen = factor(Pathogen, levels = c("Absent","Present")),
    
    Timepoint = dplyr::case_when(
      str_detect(str_to_lower(Timepoint_raw), "before") ~ "Before Pathogen",
      str_detect(str_to_lower(Timepoint_raw), "(^|\\b)1\\s*week|1\\s*wpi|week\\s*1") ~ "1 week after",
      str_detect(str_to_lower(Timepoint_raw), "(^|\\b)2\\s*week|2\\s*wpi|week\\s*2") ~ "2 week after",
      TRUE ~ Timepoint_raw
    ),
    Timepoint = factor(Timepoint, levels = c("Before Pathogen","1 week after","2 week after"), ordered = TRUE),
    
    # numeric conversion (quiet) + NA audit later
    dplyr::across(c(JustHypae, Arbuscule, Vesicle, ArbusculeVes, AMFAbsent),
                  ~ suppressWarnings(as.numeric(.x))),
    
    total_intersections = JustHypae + Arbuscule + Vesicle + ArbusculeVes + AMFAbsent,
    pct_total_amf = ifelse(total_intersections > 0,
                           (JustHypae + Arbuscule + Vesicle + ArbusculeVes) / total_intersections * 100,
                           NA_real_)
  ) %>%
  dplyr::filter(AMF %in% c("Community I","Community II")) %>%
  dplyr::filter(!is.na(Timepoint), !is.na(Pathogen))

cat("\n==================== BASIC CHECKS ====================\n")
cat("File:", infile, "\n")
cat("Rows used (AM communities only):", nrow(col), "\n")
cat("Any total_intersections == 0? ", any(col$total_intersections == 0, na.rm = TRUE), "\n")
cat("Missing pct_total_amf? ", sum(is.na(col$pct_total_amf)), "\n")

# audit any NAs created in intersection columns
na_audit <- col %>%
  dplyr::summarise(
    NA_JustHypae    = sum(is.na(JustHypae)),
    NA_Arbuscule    = sum(is.na(Arbuscule)),
    NA_Vesicle      = sum(is.na(Vesicle)),
    NA_ArbusculeVes = sum(is.na(ArbusculeVes)),
    NA_AMFAbsent    = sum(is.na(AMFAbsent))
  )
cat("\n=== NA audit after numeric coercion (should usually be 0) ===\n")
print(na_audit)

# ------------------------------ 3) Raw summary table -------------------------
sum_tbl <- col %>%
  dplyr::group_by(Timepoint, AMF, Pathogen) %>%
  dplyr::summarise(
    n = sum(!is.na(pct_total_amf)),
    mean_pct = mean(pct_total_amf, na.rm = TRUE),
    sd = sd(pct_total_amf, na.rm = TRUE),
    se = sd / sqrt(n),
    .groups = "drop"
  ) %>%
  dplyr::arrange(Timepoint, AMF, Pathogen)

cat("\n==================== RAW MEANS (grouped) ====================\n")
print(
  sum_tbl %>%
    dplyr::mutate(mean_1dp = fmt1(mean_pct)) %>%
    dplyr::select(Timepoint, AMF, Pathogen, n, mean_pct, se, mean_1dp)
)

# ------------------------------ 4) EMM table (per-time models) ---------------
emm_week <- function(tp) {
  dat <- dplyr::filter(col, Timepoint == tp)
  m <- lm(pct_total_amf ~ AMF * Pathogen, data = dat)
  as.data.frame(emmeans(m, ~ AMF * Pathogen)) %>%
    dplyr::mutate(Timepoint = tp) %>%
    dplyr::select(Timepoint, AMF, Pathogen, emmean, SE, df)
}

emm_post <- dplyr::bind_rows(
  emm_week("1 week after"),
  emm_week("2 week after")
)

dat_b <- dplyr::filter(col, Timepoint == "Before Pathogen")
m_b <- lm(pct_total_amf ~ AMF, data = dat_b)
emm_b <- as.data.frame(emmeans(m_b, ~ AMF)) %>%
  dplyr::mutate(
    Timepoint = "Before Pathogen",
    Pathogen = if (nlevels(droplevels(dat_b$Pathogen)) == 1) levels(droplevels(dat_b$Pathogen))[1] else "Absent"
  ) %>%
  dplyr::select(Timepoint, AMF, Pathogen, emmean, SE, df)

emm_tbl <- dplyr::bind_rows(emm_b, emm_post) %>%
  dplyr::arrange(Timepoint, AMF, Pathogen)

cat("\n==================== EMMs (per-time models) ====================\n")
print(
  emm_tbl %>%
    dplyr::mutate(emm_1dp = fmt1(emmean)) %>%
    dplyr::select(Timepoint, AMF, Pathogen, emmean, SE, df, emm_1dp)
)

# ------------------------------ 5) Cross-verify your reported numbers --------
cat("\n",
    "============================================================================\n",
    "CROSS-VERIFICATION AGAINST YOUR TEXT (rounded to 1 decimal)\n",
    "============================================================================\n", sep = "")

claims <- tibble::tribble(
  ~label, ~Timepoint, ~AMF, ~Pathogen, ~expected,
  "Before pathogen: Community II = 70.6", "Before Pathogen", "Community II", NA, 70.6,
  "Before pathogen: Community I  = 51.0", "Before Pathogen", "Community I",  NA, 51.0,
  
  "1 WPI, Community I, pathogen-free (Absent) = 29.8", "1 week after", "Community I", "Absent", 29.8,
  "1 WPI, Community I, inoculated (Present)  = 55.9", "1 week after", "Community I", "Present",55.9,
  
  "2 WPI, Community I, pathogen-free (Absent) = 44.7", "2 week after", "Community I", "Absent", 44.7,
  "2 WPI, Community I, inoculated (Present)  = 47.8", "2 week after", "Community I", "Present",47.8,
  
  "1 WPI, Community II, pathogen-free (Absent) = 75.8", "1 week after", "Community II", "Absent", 75.8,
  "1 WPI, Community II, inoculated (Present)  = 57.4", "1 week after", "Community II", "Present",57.4,
  
  "2 WPI, Community II, pathogen-free (Absent) = 60.2", "2 week after", "Community II", "Absent", 60.2,
  "2 WPI, Community II, inoculated (Present)  = 33.5", "2 week after", "Community II", "Present",33.5
)

before_path_levels <- levels(droplevels(dat_b$Pathogen))
before_path_use <- if (length(before_path_levels) == 1) before_path_levels[1] else "Absent"

for (i in seq_len(nrow(claims))) {
  tp  <- claims$Timepoint[i]
  amf <- claims$AMF[i]
  pth <- claims$Pathogen[i]
  exp <- claims$expected[i]
  lab <- claims$label[i]
  
  if (tp == "Before Pathogen" && is.na(pth)) {
    raw_val <- get_mean(sum_tbl, tp, amf, pathogen = before_path_use)
    emm_val <- get_emm(emm_tbl, tp, amf, pathogen = before_path_use)
    lab2 <- paste0(lab, " (using Pathogen = ", before_path_use, " at Before Pathogen)")
    check_one(lab2, exp, raw_val, emm_val)
  } else {
    raw_val <- get_mean(sum_tbl, tp, amf, pathogen = pth)
    emm_val <- get_emm(emm_tbl, tp, amf, pathogen = pth)
    check_one(lab, exp, raw_val, emm_val)
  }
}

# ------------------------------ 6) Direction check ----------------------------
cat("\n",
    "============================================================================\n",
    "DIRECTION CHECK: Present - Absent (raw means; + = increase with pathogen)\n",
    "============================================================================\n", sep = "")

dir_tbl <- sum_tbl %>%
  dplyr::select(Timepoint, AMF, Pathogen, mean_pct) %>%
  tidyr::pivot_wider(names_from = Pathogen, values_from = mean_pct) %>%
  dplyr::mutate(delta_present_minus_absent = Present - Absent) %>%
  dplyr::arrange(Timepoint, AMF)

print(
  dir_tbl %>%
    dplyr::mutate(delta_1dp = fmt1(delta_present_minus_absent)) %>%
    dplyr::select(Timepoint, AMF, Absent, Present, delta_present_minus_absent, delta_1dp)
)

cat("\nDONE.\n")
