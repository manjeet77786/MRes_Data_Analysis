###############################################################################
# VERIFY MANUSCRIPT SENTENCE — BIOMASS (uses your results/*.csv outputs)
# Author: Manjeet
#
# What it checks (from EMMs):
#  1) Before pathogen (Absent): Community II vs Community I
#     - % more biomass
#     - fold-change
#  2) Post-inoculation: pathogen effect within each community (Present vs Absent)
#     - % change at 1 WPI and 2 WPI for Community II (should be -6.9, -13.3)
#     - % change at 1 WPI and 2 WPI for Community I  (should be +14.0, +8.4)
#  3) Also prints the (Present − Absent) g contrasts + p-values for context
#
# Run this AFTER the main script generates:
#   results/biomass_emm_by_stratum.csv
#   results/biomass_pathogen_contrasts_present_minus_absent_g.csv
###############################################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(tibble)
})

# --------------------------- user settings -----------------------------------
EMM_FILE   <- "results/biomass_emm_by_stratum.csv"
CON_G_FILE <- "results/biomass_pathogen_contrasts_present_minus_absent_g.csv"

# Your claimed numbers (from the sentence)
claimed <- list(
  before_pct_more = 305.7,
  before_fold     = 4.1,    # "~4.1 fold" (approx)
  commII_w1_pct   = -6.9,
  commII_w2_pct   = -13.3,
  commI_w1_pct    = 14.0,
  commI_w2_pct    = 8.4
)

# tolerances (adjust if you want stricter)
TOL_PCT  <- 0.15   # +/- 0.15 percentage points (rounding tolerance)
TOL_FOLD <- 0.10   # fold approx tolerance for "~4.1"

# --------------------------- helpers -----------------------------------------
stop_if_missing <- function(f) {
  if (!file.exists(f)) stop("Missing file: ", f, "\nRun your main results script first.")
}
stop_if_missing(EMM_FILE)

fmt1 <- function(x) sprintf("%.1f", as.numeric(x))
fmt3 <- function(x) sprintf("%.3f", as.numeric(x))

check_close <- function(value, target, tol, label) {
  ok <- isTRUE(all.equal(as.numeric(value), as.numeric(target), tolerance = tol))
  tibble::tibble(
    check = label,
    computed = as.numeric(value),
    claimed  = as.numeric(target),
    tol = tol,
    pass = ok,
    diff = as.numeric(value) - as.numeric(target)
  )
}

# --------------------------- load EMMs ---------------------------------------
emm <- readr::read_csv(EMM_FILE, show_col_types = FALSE) %>%
  dplyr::mutate(
    Timepoint = as.character(Timepoint),
    Pathogen  = as.character(Pathogen),
    AMF       = as.character(AMF),
    emmean    = as.numeric(emmean)
  )

need <- c("Timepoint","Pathogen","AMF","emmean")
miss <- setdiff(need, names(emm))
if (length(miss) > 0) stop("EMM file is missing columns: ", paste(miss, collapse = ", "))

# ---------------------- (1) Before pathogen: II vs I -------------------------
before <- emm %>%
  dplyr::filter(Timepoint == "Before Pathogen", Pathogen == "Absent",
                AMF %in% c("Community I","Community II")) %>%
  dplyr::select(AMF, emmean) %>%
  tidyr::pivot_wider(names_from = AMF, values_from = emmean)

if (nrow(before) != 1) stop("Unexpected rows for Before Pathogen × Absent. Check EMM file.")

I_mean  <- before$`Community I`
II_mean <- before$`Community II`

before_pct_more <- (II_mean - I_mean) / I_mean * 100
before_fold     <- II_mean / I_mean

# ---------------------- (2) Post: pathogen % change within AMF ----------------
post_pct <- emm %>%
  dplyr::filter(Timepoint %in% c("1 week after","2 week after"),
                AMF %in% c("Community I","Community II"),
                Pathogen %in% c("Absent","Present")) %>%
  dplyr::select(Timepoint, AMF, Pathogen, emmean) %>%
  tidyr::pivot_wider(names_from = Pathogen, values_from = emmean) %>%
  dplyr::mutate(pct_change = (Present - Absent) / Absent * 100)

get_pct <- function(tp, amf) {
  x <- post_pct %>% dplyr::filter(Timepoint == tp, AMF == amf) %>% dplyr::pull(pct_change)
  if (length(x) != 1) stop("Could not uniquely find pct_change for ", tp, " / ", amf)
  x
}

cII_w1 <- get_pct("1 week after", "Community II")
cII_w2 <- get_pct("2 week after", "Community II")
cI_w1  <- get_pct("1 week after", "Community I")
cI_w2  <- get_pct("2 week after", "Community I")

# ---------------------- build PASS/FAIL table --------------------------------
checks <- dplyr::bind_rows(
  check_close(before_pct_more, claimed$before_pct_more, TOL_PCT,
              "Before pathogen (Absent): Community II vs I (% more)"),
  check_close(before_fold, claimed$before_fold, TOL_FOLD,
              "Before pathogen (Absent): Community II vs I (fold-change ~)"),
  check_close(cII_w1, claimed$commII_w1_pct, TOL_PCT,
              "Community II: pathogen effect at 1 WPI (% change; Present vs Absent)"),
  check_close(cII_w2, claimed$commII_w2_pct, TOL_PCT,
              "Community II: pathogen effect at 2 WPI (% change; Present vs Absent)"),
  check_close(cI_w1, claimed$commI_w1_pct, TOL_PCT,
              "Community I: pathogen effect at 1 WPI (% change; Present vs Absent)"),
  check_close(cI_w2, claimed$commI_w2_pct, TOL_PCT,
              "Community I: pathogen effect at 2 WPI (% change; Present vs Absent)")
)

# ---------------------- optional: g contrasts + p-values ----------------------
contr_g <- NULL
if (file.exists(CON_G_FILE)) {
  contr_g <- readr::read_csv(CON_G_FILE, show_col_types = FALSE) %>%
    dplyr::mutate(
      Timepoint = as.character(Timepoint),
      AMF = as.character(AMF)
    ) %>%
    dplyr::filter(Timepoint %in% c("1 week after","2 week after"),
                  AMF %in% c("Community I","Community II"))
}

# ---------------------- console report ---------------------------------------
cat("\n================ BIOMASS SENTENCE VERIFICATION ================\n\n")

cat("1) Before pathogen inoculation (Absent):\n")
cat("   Community I  EMM =", fmt3(I_mean),  "g\n")
cat("   Community II EMM =", fmt3(II_mean), "g\n")
cat("   Computed: % more =", fmt1(before_pct_more), "%; fold =", fmt3(before_fold), "x\n\n")

cat("2) Post-inoculation pathogen effect (Present vs Absent):\n")
cat("   Community II: 1 WPI =", fmt1(cII_w1), "%; 2 WPI =", fmt1(cII_w2), "%\n")
cat("   Community I : 1 WPI =", fmt1(cI_w1),  "%; 2 WPI =", fmt1(cI_w2),  "%\n\n")

cat("3) PASS/FAIL against your sentence (tolerances: pct ±", TOL_PCT, ", fold ±", TOL_FOLD, "):\n")
print(checks %>% dplyr::mutate(computed = round(computed, 3),
                               claimed  = round(claimed, 3),
                               diff     = round(diff, 3)))

if (!is.null(contr_g)) {
  cat("\n4) Formal contrasts (Present − Absent) in grams + p-values (for evidence wording):\n")
  print(contr_g)
} else {
  cat("\n4) (Optional) No g-contrast file found: ", CON_G_FILE, "\n")
}

# ---------------------- write outputs ----------------------------------------
dir.create("results", showWarnings = FALSE, recursive = TRUE)
readr::write_csv(checks, "results/verify_biomass_sentence_checks.csv")

# A clean text summary you can keep
txt <- c(
  "BIOMASS SENTENCE VERIFICATION (from EMMs)",
  "----------------------------------------",
  paste0("Before pathogen (Absent): I=", fmt3(I_mean), " g; II=", fmt3(II_mean),
         " g; % more=", fmt1(before_pct_more), "%; fold=", fmt3(before_fold), "x"),
  paste0("Community II pathogen % change: 1WPI=", fmt1(cII_w1), "%; 2WPI=", fmt1(cII_w2), "%"),
  paste0("Community I  pathogen % change: 1WPI=", fmt1(cI_w1),  "%; 2WPI=", fmt1(cI_w2),  "%"),
  "",
  "Checks (PASS/FAIL):",
  paste(apply(checks, 1, function(r) {
    paste0(r[["pass"]], " | ", r[["check"]],
           " | computed=", fmt3(r[["computed"]]),
           " | claimed=", fmt3(r[["claimed"]]),
           " | diff=", fmt3(r[["diff"]]))
  }), collapse = "\n")
)
writeLines(txt, "results/verify_biomass_sentence_report.txt")

cat("\nWrote:\n  - results/verify_biomass_sentence_checks.csv\n  - results/verify_biomass_sentence_report.txt\n")
cat("==============================================================\n\n")
