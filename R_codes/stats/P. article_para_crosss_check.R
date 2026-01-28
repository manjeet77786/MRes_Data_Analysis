###############################################################################
# VERIFY TEXT CLAIMS — Foliar P MPR (vs No AM Fungi) + pathogen impact (1WPI/2WPI)
# Uses output from your script:
#   results/foliarP_MPR_by_timepoint_pathogen.csv
#
# Verifies (prints numbers + quick PASS/NOTE flags):
#  1) Baseline (Before pathogen, Absent): Community II ~25% vs Community I ~7%
#  2) 1WPI: pathogen "more than halved" MPR in both communities
#  3) 2WPI: effect persists; Community I modest drop; Community II ~3-fold drop
# Optional: if biomass MPR file exists, checks similarity with biomass.
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(readr)
})

mpr_file <- "results/foliarP_MPR_by_timepoint_pathogen.csv"
stopifnot(file.exists(mpr_file))

mpr <- readr::read_csv(mpr_file, show_col_types = FALSE) %>%
  dplyr::mutate(
    Timepoint = as.character(Timepoint),
    Pathogen  = as.character(Pathogen),
    Treatment = as.character(Treatment),
    MPR_pct   = as.numeric(MPR_pct)
  )

# ---------- helpers ----------
fmt1 <- function(x) ifelse(is.na(x), "NA", sprintf("%.1f", x))
fmt2 <- function(x) ifelse(is.na(x), "NA", sprintf("%.2f", x))

check_close <- function(x, target, tol = 2) {
  if (is.na(x)) return(FALSE)
  abs(x - target) <= tol
}

# ---------- 1) Baseline (Before pathogen, Absent) ----------
base <- mpr %>%
  dplyr::filter(
    Timepoint == "Before Pathogen",
    Pathogen  == "Absent",
    Treatment %in% c("Community I","Community II")
  ) %>%
  dplyr::select(Treatment, MPR_pct) %>%
  dplyr::arrange(match(Treatment, c("Community I","Community II")))

mpr_I0  <- base %>% dplyr::filter(Treatment == "Community I")  %>% dplyr::pull(MPR_pct) %>% .[1]
mpr_II0 <- base %>% dplyr::filter(Treatment == "Community II") %>% dplyr::pull(MPR_pct) %>% .[1]

cat("\n================ VERIFY: Baseline MPR (Before pathogen; Absent) ================\n")
cat("Community I  baseline MPR (%): ", fmt1(mpr_I0),  "\n", sep = "")
cat("Community II baseline MPR (%): ", fmt1(mpr_II0), "\n", sep = "")

cat("\nCheck vs your text targets (I ~7%, II ~25%; tol ±2%):\n")
cat("  Community I  ~7%  : ", ifelse(check_close(mpr_I0, 7, 2),  "PASS", "NOTE"), "\n", sep = "")
cat("  Community II ~25% : ", ifelse(check_close(mpr_II0, 25, 2), "PASS", "NOTE"), "\n", sep = "")
cat("===============================================================================\n")

# ---------- 2) & 3) Pathogen impact at 1WPI and 2WPI ----------
wk <- mpr %>%
  dplyr::filter(
    Timepoint %in% c("1 week after","2 week after"),
    Treatment %in% c("Community I","Community II"),
    Pathogen  %in% c("Absent","Present")
  ) %>%
  dplyr::select(Timepoint, Treatment, Pathogen, MPR_pct) %>%
  tidyr::pivot_wider(names_from = Pathogen, values_from = MPR_pct) %>%
  dplyr::mutate(
    # plain (signed) ratios
    ratio_present_to_absent = Present / Absent,
    pct_change = (Present - Absent) / Absent * 100,
    
    # safer “magnitude” ratios (for “halved/threefold” language)
    ratio_abs = abs(Present) / abs(Absent),             # <0.5 implies "more than halved" in magnitude
    fold_decrease_abs = abs(Absent) / abs(Present)      # ~3 implies "threefold decrease" in magnitude
    
    # NOTE: if any MPR is 0 or negative, fold language can be misleading;
    # the abs-based versions still show magnitude changes but interpret carefully.
  ) %>%
  dplyr::arrange(match(Timepoint, c("1 week after","2 week after")),
                 match(Treatment, c("Community I","Community II")))

cat("\n================ VERIFY: Pathogen impact on MPR (1WPI & 2WPI) =================\n")
for (tp in c("1 week after","2 week after")) {
  cat("\n", tp, "\n", strrep("-", nchar(tp)), "\n", sep = "")
  sub <- wk %>% dplyr::filter(Timepoint == tp)
  
  for (tr in c("Community I","Community II")) {
    rr <- sub %>% dplyr::filter(Treatment == tr)
    A  <- rr$Absent[1]
    P  <- rr$Present[1]
    
    cat(sprintf(
      "%s: Absent=%s%%; Present=%s%%; pct change=%s%%\n",
      tr, fmt1(A), fmt1(P), fmt1(rr$pct_change[1])
    ))
    
    # “More than halved” check (magnitude)
    if (is.finite(rr$ratio_abs[1])) {
      cat(sprintf("  Magnitude ratio |Present|/|Absent| = %s  -> %s\n",
                  fmt2(rr$ratio_abs[1]),
                  ifelse(rr$ratio_abs[1] < 0.5, "MORE THAN HALVED (YES)", "NOT > halved")))
    } else {
      cat("  Magnitude ratio |Present|/|Absent| = NA\n")
    }
    
    # fold decrease (magnitude)
    if (is.finite(rr$fold_decrease_abs[1])) {
      cat(sprintf("  Magnitude fold decrease |Absent|/|Present| = %s×\n",
                  fmt2(rr$fold_decrease_abs[1])))
    } else {
      cat("  Magnitude fold decrease |Absent|/|Present| = NA\n")
    }
  }
}
cat("===============================================================================\n")

# ---------- 3b) Specific checks for your wording ----------
# 1WPI: "more than halved" in both communities
wk1 <- wk %>% dplyr::filter(Timepoint == "1 week after")
halved_I  <- is.finite(wk1$ratio_abs[wk1$Treatment=="Community I"][1])  &&
  wk1$ratio_abs[wk1$Treatment=="Community I"][1] < 0.5
halved_II <- is.finite(wk1$ratio_abs[wk1$Treatment=="Community II"][1]) &&
  wk1$ratio_abs[wk1$Treatment=="Community II"][1] < 0.5

# 2WPI: "nearly threefold" drop in Community II (magnitude)
wk2 <- wk %>% dplyr::filter(Timepoint == "2 week after")
fold_II_2w <- wk2$fold_decrease_abs[wk2$Treatment=="Community II"][1]
near_threefold <- is.finite(fold_II_2w) && fold_II_2w >= 2.5 && fold_II_2w <= 3.5

cat("\n================ QUICK FLAGS (match your exact phrasing) =================\n")
cat("1WPI ‘more than halved’ (Community I):  ", ifelse(halved_I,  "YES", "NO/UNCLEAR"), "\n", sep = "")
cat("1WPI ‘more than halved’ (Community II): ", ifelse(halved_II, "YES", "NO/UNCLEAR"), "\n", sep = "")
cat("2WPI ‘nearly threefold’ (Community II):  ", ifelse(near_threefold, "YES (2.5–3.5×)", paste0("NO (", fmt2(fold_II_2w), "×)")), "\n", sep = "")
cat("NOTE: If any MPR values are ~0 or negative, fold language becomes fragile.\n")
cat("=========================================================================\n")

# ---------- Optional: compare with biomass MPR if you have it ----------
bio_file <- "results/biomass_MPR_by_timepoint_pathogen.csv"
if (file.exists(bio_file)) {
  bio <- readr::read_csv(bio_file, show_col_types = FALSE) %>%
    dplyr::mutate(
      Timepoint = as.character(Timepoint),
      Pathogen  = as.character(Pathogen),
      Treatment = as.character(Treatment),
      MPR_pct   = as.numeric(MPR_pct)
    ) %>%
    dplyr::rename(MPR_biomass = MPR_pct)
  
  join_chk <- mpr %>%
    dplyr::filter(Treatment %in% c("Community I","Community II")) %>%
    dplyr::select(Timepoint, Pathogen, Treatment, MPR_P = MPR_pct) %>%
    dplyr::inner_join(bio %>% dplyr::select(Timepoint, Pathogen, Treatment, MPR_biomass),
                      by = c("Timepoint","Pathogen","Treatment"))
  
  cat("\n================ OPTIONAL: ‘Similar to biomass’ check =================\n")
  if (nrow(join_chk) >= 3) {
    r <- suppressWarnings(cor(join_chk$MPR_P, join_chk$MPR_biomass, use = "pairwise.complete.obs"))
    cat("Correlation (Foliar P MPR vs Biomass MPR across strata) r = ", fmt2(r), "\n", sep = "")
    cat("If r is positive and reasonably large, it supports ‘similar pattern’.\n")
  } else {
    cat("Not enough matching strata between foliar P and biomass MPR files.\n")
  }
  cat("=========================================================================\n")
} else {
  cat("\n[Optional] Biomass MPR file not found: ", bio_file, "\n", sep = "")
}
