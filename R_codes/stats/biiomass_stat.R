###############################################################################
# FINAL RESULTS SCRIPT — BIOMASS + MGR (publication-ready text output)
# Author: Manjeet
#
# Goal (New Phytologist-style Results support):
#   Show (i) absolute performance (Biomass, g) AND (ii) mycorrhizal benefit/cost
#   relative to No AMF (MGR, %) + how pathogen changes each community’s outcome.
#
# Outputs (in /results):
#   1) biomass_emm_by_stratum.csv
#   2) biomass_pathogen_effect_pct.csv
#   3) biomass_pathogen_contrasts_present_minus_absent_g.csv
#   4) biomass_contrasts_amf_vs_noamf.csv              (Dunnett; % + (g))
#   5) biomass_contrasts_I_vs_II.csv
#   6) mgr_emm_by_stratum.csv
#   7) mgr_tests_vs0_by_stratum.csv
#   8) mgr_contrasts_I_vs_II_by_stratum.csv
#   9) mgr_pathogen_shift_in_benefit.csv               (ΔMGR = Present − Absent)
#  10) mgr_pathogen_contrasts_present_minus_absent_pp.csv
#  11) results_text_ready.txt                          <-- paste into manuscript
###############################################################################

rm(list = ls())

# ------------------------ Packages -------------------------------------------
pkgs <- c("readxl","dplyr","tidyr","stringr","tibble","purrr","readr","car","emmeans")
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install) > 0) install.packages(to_install, dependencies = TRUE)

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(tibble)
  library(purrr)
  library(readr)
  library(car)
  library(emmeans)
})

options(contrasts = c("contr.sum", "contr.poly"))

# ------------------------ USER SETTINGS --------------------------------------
BIO_FILE    <- "Biomass data.xlsx"
drop_plants <- c("67","68")
dir.create("results", showWarnings = FALSE, recursive = TRUE)

# ------------------------ Defensive helpers ----------------------------------
trim_names <- function(df) {
  names(df) <- trimws(names(df))
  df
}

trim_chars <- function(df) {
  df[] <- lapply(df, function(x) if (is.character(x)) trimws(x) else x)
  df
}

to_num <- function(x) suppressWarnings(as.numeric(x))

# Formatting helpers
fmt_p <- function(p) {
  p <- suppressWarnings(as.numeric(p))[1]
  if (is.na(p)) return(NA_character_)
  if (p < 0.001) "< 0.001" else sprintf("= %.3f", p)
}
fmt_num  <- function(x, d = 3) sprintf(paste0("%.", d, "f"), as.numeric(x))
fmt_pct1 <- function(x) sprintf("%.1f", as.numeric(x))
dir_word <- function(x) ifelse(as.numeric(x) < 0, "lower", "higher")

# Standardize emmeans/test/contrast outputs
standardize_tbl <- function(x) {
  x <- tibble::as_tibble(x)
  
  # estimate column can appear as "estimate" or "emmean"
  if (!"estimate" %in% names(x) && "emmean" %in% names(x)) x <- dplyr::rename(x, estimate = emmean)
  
  # t and p columns
  if ("t.ratio" %in% names(x) && !"t" %in% names(x)) x <- dplyr::rename(x, t = t.ratio)
  if ("p.value" %in% names(x) && !"p" %in% names(x)) x <- dplyr::rename(x, p = p.value)
  
  x
}

extract_anova_p <- function(fit) {
  tab <- car::Anova(fit, type = 3)
  out <- as.data.frame(tab)
  out$Term <- rownames(out)
  out <- out %>% dplyr::select(Term, `Pr(>F)`)
  names(out) <- c("Term","p")
  out
}

# ------------------------ Sentence builders ----------------------------------
# Biomass Dunnett with BOTH % (relative to No AMF) and g in brackets
stmt_biomass_dunnett <- function(Timepoint, Pathogen, contrast, diff_g, pct_vs_noamf, SE, df, t, p) {
  who <- str_trim(str_split_fixed(contrast, "-", 2)[,1])
  ref <- str_trim(str_split_fixed(contrast, "-", 2)[,2])
  
  sprintf(
    "%s (%s), %s was %s%% %s than %s (%s g) (EMM diff = %s g, SE = %s, df = %s, t = %s, p %s; Dunnett).",
    Timepoint, Pathogen, who,
    fmt_pct1(abs(pct_vs_noamf)), dir_word(pct_vs_noamf),
    ref, fmt_num(diff_g, 3),
    fmt_num(diff_g, 3), fmt_num(SE, 3), fmt_num(df, 0), fmt_num(t, 2), fmt_p(p)
  )
}

stmt_pathogen_pct <- function(Timepoint, AMF, Absent, Present, pct_change) {
  sprintf(
    "%s, pathogen exposure changed %s biomass by %s%% (Absent EMM = %s g; Present EMM = %s g).",
    Timepoint, AMF, fmt_pct1(pct_change), fmt_num(Absent, 3), fmt_num(Present, 3)
  )
}

stmt_pathogen_g <- function(Timepoint, AMF, estimate, SE, df, t, p) {
  sprintf(
    "%s, within %s, pathogen changed biomass by %s g (Present − Absent; SE = %s, df = %s, t = %s, p %s).",
    Timepoint, AMF, fmt_num(estimate, 3), fmt_num(SE, 3), fmt_num(df, 0), fmt_num(t, 2), fmt_p(p)
  )
}

stmt_mgr_vs0 <- function(Timepoint, Pathogen, AMF, estimate, SE, df, t, p) {
  sprintf(
    "%s (%s), %s had an estimated %s%% %s than the No AMF baseline (MGR EMM = %s, SE = %s, df = %s, t = %s, p %s; test vs 0).",
    Timepoint, Pathogen, AMF,
    fmt_pct1(abs(estimate)), dir_word(estimate),
    fmt_num(estimate, 3), fmt_num(SE, 3), fmt_num(df, 0), fmt_num(t, 2), fmt_p(p)
  )
}

stmt_mgr_I_vs_II <- function(Timepoint, Pathogen, diff, SE, df, t, p, mean_II) {
  rel <- (as.numeric(diff) / as.numeric(mean_II)) * 100
  sprintf(
    "%s (%s), Community I was %s%% %s than Community II (relative to Community II mean; EMM diff = %s, SE = %s, df = %s, t = %s, p %s).",
    Timepoint, Pathogen,
    fmt_pct1(abs(rel)), dir_word(rel),
    fmt_num(diff, 3), fmt_num(SE, 3), fmt_num(df, 0), fmt_num(t, 2), fmt_p(p)
  )
}

stmt_mgr_pathogen_shift <- function(Timepoint, AMF, Absent, Present, delta_MGR) {
  sprintf(
    "%s, pathogen shifted mycorrhizal benefit for %s by %s percentage points (Absent MGR = %s%%; Present MGR = %s%%).",
    Timepoint, AMF, fmt_num(delta_MGR, 1), fmt_num(Absent, 3), fmt_num(Present, 3)
  )
}

stmt_mgr_pathogen_pp <- function(Timepoint, AMF, estimate, SE, df, t, p) {
  sprintf(
    "%s, within %s, pathogen shifted MGR by %s percentage points (Present − Absent; SE = %s, df = %s, t = %s, p %s).",
    Timepoint, AMF, fmt_num(estimate, 3), fmt_num(SE, 3), fmt_num(df, 0), fmt_num(t, 2), fmt_p(p)
  )
}

# ============================ 1) READ + PREP =================================
stopifnot(file.exists(BIO_FILE))

bio_raw <- readxl::read_excel(BIO_FILE)
bio_raw <- bio_raw %>% trim_names() %>% trim_chars()

# Required columns check (adapt if your sheet uses slightly different names)
need_cols <- c("Plant_ID","Timepoint","AMF","Macrophomina","Root (g)","Leaf (g)","Shoot (g)","Panicle (g)")
missing_cols <- setdiff(need_cols, names(bio_raw))
if (length(missing_cols) > 0) {
  stop("Missing required columns in Biomass file: ", paste(missing_cols, collapse = ", "))
}

bio <- bio_raw %>%
  dplyr::rename(
    Pathogen = Macrophomina,
    Root     = `Root (g)`,
    Leaf     = `Leaf (g)`,
    Shoot    = `Shoot (g)`,
    Panicle  = `Panicle (g)`
  ) %>%
  dplyr::mutate(
    Plant_ID = as.character(Plant_ID),
    Root     = to_num(Root),
    Leaf     = to_num(Leaf),
    Shoot    = to_num(Shoot),
    Panicle  = to_num(Panicle)
  ) %>%
  dplyr::filter(!Plant_ID %in% drop_plants) %>%
  dplyr::filter(Timepoint %in% c("Before Pathogen","1 week after","2 week after")) %>%
  dplyr::mutate(
    AMF = factor(
      AMF,
      levels = c("No AMF","AM_1","AM_2"),
      labels = c("No AMF","Community I","Community II")
    ),
    Pathogen  = factor(Pathogen, levels = c("Absent","Present")),
    Timepoint = factor(Timepoint, levels = c("Before Pathogen","1 week after","2 week after"), ordered = TRUE),
    Biomass   = Root + Leaf + Shoot + Panicle
  )

# ============================ 2) COMPUTE MGR (same definition) =================
# Within each Timepoint × Pathogen:
#   MGR = (Biomass - mean(No AMF)) / mean(No AMF) * 100
bio <- bio %>%
  dplyr::arrange(Timepoint, Pathogen, AMF) %>%
  dplyr::group_by(Timepoint, Pathogen) %>%
  dplyr::mutate(
    mean_biomass_NoAM = mean(Biomass[AMF == "No AMF"], na.rm = TRUE),
    MGR = (Biomass - mean_biomass_NoAM) / mean_biomass_NoAM * 100
  ) %>%
  dplyr::ungroup()

mgr_df <- bio %>% dplyr::filter(AMF != "No AMF")

# ============================ 3) BIOMASS MODELS ===============================
bio_post <- bio %>% dplyr::filter(Timepoint != "Before Pathogen")
mod_bio  <- lm(Biomass ~ AMF * Pathogen * Timepoint, data = bio_post)

anova_bio_p <- extract_anova_p(mod_bio)

emm_bio_post <- emmeans(mod_bio, ~ AMF | Timepoint * Pathogen)
bio_emm_post <- summary(emm_bio_post) %>% tibble::as_tibble()

# Baseline (before pathogen; pathogen should be Absent)
bio_before <- bio %>% dplyr::filter(Timepoint == "Before Pathogen", Pathogen == "Absent")
mod_bio_before <- lm(Biomass ~ AMF, data = bio_before)
emm_bio_before <- emmeans(mod_bio_before, ~ AMF)
bio_emm_before <- summary(emm_bio_before) %>%
  tibble::as_tibble() %>%
  dplyr::mutate(Timepoint = "Before Pathogen", Pathogen = "Absent") %>%
  dplyr::select(Timepoint, Pathogen, AMF, emmean, SE, df, lower.CL, upper.CL)

bio_emm_all <- dplyr::bind_rows(
  bio_emm_before,
  bio_emm_post %>% dplyr::select(Timepoint, Pathogen, AMF, emmean, SE, df, lower.CL, upper.CL)
)
readr::write_csv(bio_emm_all, "results/biomass_emm_by_stratum.csv")

# (B1) Pathogen effect as % change within each AMF (post)
bio_pathogen_effect_pct <- bio_emm_post %>%
  dplyr::select(Timepoint, Pathogen, AMF, emmean) %>%
  tidyr::pivot_wider(names_from = Pathogen, values_from = emmean) %>%
  dplyr::mutate(pct_change = (Present - Absent) / Absent * 100)
readr::write_csv(bio_pathogen_effect_pct, "results/biomass_pathogen_effect_pct.csv")

# (B2) Formal pathogen contrast (Present − Absent) in BIOMASS with p-values (post)
emm_bio_path_within <- emmeans(mod_bio, ~ Pathogen | Timepoint * AMF)
bio_path_con <- contrast(emm_bio_path_within, method = "revpairwise", adjust = "none")  # Present - Absent
bio_path_con_tbl <- summary(bio_path_con, infer = TRUE) %>%
  tibble::as_tibble() %>%
  standardize_tbl() %>%
  dplyr::select(Timepoint, AMF, estimate, SE, df, t, p)
readr::write_csv(bio_path_con_tbl, "results/biomass_pathogen_contrasts_present_minus_absent_g.csv")

# (A) Dunnett: each AMF vs No AMF within strata
con_bio_before <- contrast(emm_bio_before, method = "trt.vs.ctrl", ref = 1, adjust = "dunnett")
con_bio_before_tbl <- summary(con_bio_before, infer = TRUE) %>%
  tibble::as_tibble() %>%
  dplyr::mutate(Timepoint = "Before Pathogen", Pathogen = "Absent") %>%
  dplyr::rename(diff_g = estimate, t = t.ratio, p = p.value) %>%
  dplyr::select(Timepoint, Pathogen, contrast, diff_g, SE, df, t, p)

con_bio_post <- contrast(emm_bio_post, method = "trt.vs.ctrl", ref = 1, adjust = "dunnett")
con_bio_post_tbl <- summary(con_bio_post, infer = TRUE) %>%
  tibble::as_tibble() %>%
  dplyr::rename(diff_g = estimate, t = t.ratio, p = p.value) %>%
  dplyr::select(Timepoint, Pathogen, contrast, diff_g, SE, df, t, p)

bio_contrasts_vs_noamf <- dplyr::bind_rows(con_bio_before_tbl, con_bio_post_tbl)

# add No AMF EMM per stratum to compute %
noamf_means <- bio_emm_all %>%
  dplyr::filter(AMF == "No AMF") %>%
  dplyr::select(Timepoint, Pathogen, noamf_emm = emmean)

bio_contrasts_vs_noamf <- bio_contrasts_vs_noamf %>%
  dplyr::left_join(noamf_means, by = c("Timepoint","Pathogen")) %>%
  dplyr::mutate(
    pct_vs_noamf = ifelse(is.na(noamf_emm) | noamf_emm == 0, NA_real_, (diff_g / noamf_emm) * 100)
  )

readr::write_csv(bio_contrasts_vs_noamf, "results/biomass_contrasts_amf_vs_noamf.csv")

# (A2) Community I vs II within strata (Biomass)
con_bio_IvsII_before <- contrast(emm_bio_before, method = list("Community I - Community II" = c(0, 1, -1)))
con_bio_IvsII_post   <- contrast(emm_bio_post,   method = list("Community I - Community II" = c(0, 1, -1)))

bio_IvsII_before_tbl <- summary(con_bio_IvsII_before, infer = TRUE) %>%
  tibble::as_tibble() %>%
  dplyr::mutate(Timepoint = "Before Pathogen", Pathogen = "Absent") %>%
  dplyr::rename(diff = estimate, t = t.ratio, p = p.value) %>%
  dplyr::select(Timepoint, Pathogen, contrast, diff, SE, df, t, p)

bio_IvsII_post_tbl <- summary(con_bio_IvsII_post, infer = TRUE) %>%
  tibble::as_tibble() %>%
  dplyr::rename(diff = estimate, t = t.ratio, p = p.value) %>%
  dplyr::select(Timepoint, Pathogen, contrast, diff, SE, df, t, p)

bio_IvsII_all <- dplyr::bind_rows(bio_IvsII_before_tbl, bio_IvsII_post_tbl)
readr::write_csv(bio_IvsII_all, "results/biomass_contrasts_I_vs_II.csv")

# ============================ 4) MGR MODELS ==================================
mgr_before <- mgr_df %>% dplyr::filter(Timepoint == "Before Pathogen", Pathogen == "Absent")
mod_mgr_before <- lm(MGR ~ AMF, data = mgr_before)

mgr_post <- mgr_df %>% dplyr::filter(Timepoint != "Before Pathogen")
mod_mgr_post <- lm(MGR ~ AMF * Pathogen * Timepoint, data = mgr_post)

anova_mgr_p <- extract_anova_p(mod_mgr_post)

emm_mgr_before <- emmeans(mod_mgr_before, ~ AMF)
emm_mgr_post   <- emmeans(mod_mgr_post, ~ AMF | Timepoint * Pathogen)

mgr_emm_before_tbl <- summary(emm_mgr_before) %>%
  tibble::as_tibble() %>%
  dplyr::mutate(Timepoint = "Before Pathogen", Pathogen = "Absent") %>%
  dplyr::select(Timepoint, Pathogen, AMF, emmean, SE, df, lower.CL, upper.CL)

mgr_emm_post_tbl <- summary(emm_mgr_post) %>%
  tibble::as_tibble() %>%
  dplyr::select(Timepoint, Pathogen, AMF, emmean, SE, df, lower.CL, upper.CL)

mgr_emm_all <- dplyr::bind_rows(mgr_emm_before_tbl, mgr_emm_post_tbl)
readr::write_csv(mgr_emm_all, "results/mgr_emm_by_stratum.csv")

# (C) Tests vs 0 baseline (MGR baseline = 0)
test_mgr_before <- summary(test(emm_mgr_before, null = 0)) %>%
  tibble::as_tibble() %>%
  standardize_tbl() %>%
  dplyr::mutate(Timepoint = "Before Pathogen", Pathogen = "Absent")

# ensure required columns exist robustly
need_cols2 <- c("AMF","estimate","SE","df","t","p","Timepoint","Pathogen")
for (cc in need_cols2) if (!cc %in% names(test_mgr_before)) test_mgr_before[[cc]] <- NA
test_mgr_before <- test_mgr_before %>% dplyr::select(Timepoint, Pathogen, AMF, estimate, SE, df, t, p)

test_mgr_post <- summary(test(emm_mgr_post, null = 0)) %>%
  tibble::as_tibble() %>%
  standardize_tbl()
for (cc in c("Timepoint","Pathogen","AMF","estimate","SE","df","t","p")) if (!cc %in% names(test_mgr_post)) test_mgr_post[[cc]] <- NA
test_mgr_post <- test_mgr_post %>% dplyr::select(Timepoint, Pathogen, AMF, estimate, SE, df, t, p)

mgr_tests_vs0_all <- dplyr::bind_rows(test_mgr_before, test_mgr_post) %>%
  dplyr::filter(!is.na(estimate))
readr::write_csv(mgr_tests_vs0_all, "results/mgr_tests_vs0_by_stratum.csv")

# (D) I vs II within strata (MGR)
con_mgr_before <- contrast(emm_mgr_before, method = list("Community I - Community II" = c(1, -1)))
con_mgr_post   <- contrast(emm_mgr_post,   method = list("Community I - Community II" = c(1, -1)))

mgr_IvsII_before_tbl <- summary(con_mgr_before, infer = TRUE) %>%
  tibble::as_tibble() %>%
  dplyr::mutate(Timepoint = "Before Pathogen", Pathogen = "Absent") %>%
  dplyr::rename(diff = estimate, t = t.ratio, p = p.value) %>%
  dplyr::select(Timepoint, Pathogen, contrast, diff, SE, df, t, p)

mgr_IvsII_post_tbl <- summary(con_mgr_post, infer = TRUE) %>%
  tibble::as_tibble() %>%
  dplyr::rename(diff = estimate, t = t.ratio, p = p.value) %>%
  dplyr::select(Timepoint, Pathogen, contrast, diff, SE, df, t, p)

mgr_IvsII_all <- dplyr::bind_rows(mgr_IvsII_before_tbl, mgr_IvsII_post_tbl)
readr::write_csv(mgr_IvsII_all, "results/mgr_contrasts_I_vs_II_by_stratum.csv")

# Need mean of Community II for “relative to Comm II mean”
mean_II_all <- mgr_emm_all %>%
  dplyr::filter(AMF == "Community II") %>%
  dplyr::select(Timepoint, Pathogen, mean_II = emmean)

mgr_IvsII_all2 <- mgr_IvsII_all %>%
  dplyr::left_join(mean_II_all, by = c("Timepoint","Pathogen"))

# (E1) ΔMGR (Present − Absent) computed from EMMs (post)
mgr_pathogen_shift <- mgr_emm_post_tbl %>%
  dplyr::select(Timepoint, Pathogen, AMF, emmean) %>%
  tidyr::pivot_wider(names_from = Pathogen, values_from = emmean) %>%
  dplyr::mutate(delta_MGR = Present - Absent)
readr::write_csv(mgr_pathogen_shift, "results/mgr_pathogen_shift_in_benefit.csv")

# (E2) Formal pathogen contrast (Present − Absent) on MGR with p-values
emm_mgr_path_within <- emmeans(mod_mgr_post, ~ Pathogen | Timepoint * AMF)
mgr_path_con <- contrast(emm_mgr_path_within, method = "revpairwise", adjust = "none")  # Present - Absent
mgr_path_con_tbl <- summary(mgr_path_con, infer = TRUE) %>%
  tibble::as_tibble() %>%
  standardize_tbl() %>%
  dplyr::select(Timepoint, AMF, estimate, SE, df, t, p)
readr::write_csv(mgr_path_con_tbl, "results/mgr_pathogen_contrasts_present_minus_absent_pp.csv")

# ============================ 5) BUILD TEXT ==================================
bio_p_line <- anova_bio_p %>% dplyr::mutate(txt = paste0(Term, " p ", fmt_p(p))) %>% dplyr::pull(txt)
mgr_p_line <- anova_mgr_p %>% dplyr::mutate(txt = paste0(Term, " p ", fmt_p(p))) %>% dplyr::pull(txt)

synthesis <- c(
  "How to interpret the two metrics:",
  "- Biomass (g) reports absolute plant performance (final size).",
  "- MGR (%) reports the AMF effect relative to the No AMF baseline within the same Timepoint × Pathogen stratum",
  "  (benefit if positive; cost if negative). This isolates mycorrhizal benefit/cost from background shifts in",
  "  overall growth caused by time or pathogen.",
  "",
  "Overall tests (post-inoculation factorial models):",
  paste0("Biomass model (post): AMF × Pathogen × Timepoint; Type-III ANOVA terms: ", paste(bio_p_line, collapse = "; "), "."),
  paste0("MGR model (post, mycorrhizal plants): AMF × Pathogen × Timepoint; Type-III ANOVA terms: ", paste(mgr_p_line, collapse = "; "), "."),
  ""
)

# A) Biomass Dunnett lines (% + (g))
sent_bio_dunnett <- bio_contrasts_vs_noamf %>%
  dplyr::arrange(Timepoint, Pathogen, contrast) %>%
  dplyr::mutate(sentence = purrr::pmap_chr(
    dplyr::select(., Timepoint, Pathogen, contrast, diff_g, pct_vs_noamf, SE, df, t, p),
    function(Timepoint, Pathogen, contrast, diff_g, pct_vs_noamf, SE, df, t, p) {
      stmt_biomass_dunnett(Timepoint, Pathogen, contrast, diff_g, pct_vs_noamf, SE, df, t, p)
    }
  )) %>%
  dplyr::pull(sentence)

# B) Biomass pathogen % change lines
sent_bio_pathogen_pct <- bio_pathogen_effect_pct %>%
  dplyr::arrange(Timepoint, AMF) %>%
  dplyr::mutate(sentence = purrr::pmap_chr(
    dplyr::select(., Timepoint, AMF, Absent, Present, pct_change),
    function(Timepoint, AMF, Absent, Present, pct_change) {
      stmt_pathogen_pct(Timepoint, AMF, Absent, Present, pct_change)
    }
  )) %>%
  dplyr::pull(sentence)

# B2) Biomass pathogen contrast lines (g + p)
sent_bio_pathogen_g <- bio_path_con_tbl %>%
  dplyr::arrange(Timepoint, AMF) %>%
  dplyr::mutate(sentence = purrr::pmap_chr(
    dplyr::select(., Timepoint, AMF, estimate, SE, df, t, p),
    function(Timepoint, AMF, estimate, SE, df, t, p) {
      stmt_pathogen_g(Timepoint, AMF, estimate, SE, df, t, p)
    }
  )) %>%
  dplyr::pull(sentence)

# C) MGR vs 0 lines
sent_mgr_vs0 <- mgr_tests_vs0_all %>%
  dplyr::arrange(Timepoint, Pathogen, AMF) %>%
  dplyr::mutate(sentence = purrr::pmap_chr(
    dplyr::select(., Timepoint, Pathogen, AMF, estimate, SE, df, t, p),
    function(Timepoint, Pathogen, AMF, estimate, SE, df, t, p) {
      stmt_mgr_vs0(Timepoint, Pathogen, AMF, estimate, SE, df, t, p)
    }
  )) %>%
  dplyr::pull(sentence)

# D) MGR I vs II lines (relative to Comm II mean)
sent_mgr_IvsII <- mgr_IvsII_all2 %>%
  dplyr::arrange(Timepoint, Pathogen) %>%
  dplyr::mutate(sentence = purrr::pmap_chr(
    dplyr::select(., Timepoint, Pathogen, diff, SE, df, t, p, mean_II),
    function(Timepoint, Pathogen, diff, SE, df, t, p, mean_II) {
      stmt_mgr_I_vs_II(Timepoint, Pathogen, diff, SE, df, t, p, mean_II)
    }
  )) %>%
  dplyr::pull(sentence)

# E1) ΔMGR lines (percentage points)
sent_mgr_shift <- mgr_pathogen_shift %>%
  dplyr::arrange(Timepoint, AMF) %>%
  dplyr::mutate(sentence = purrr::pmap_chr(
    dplyr::select(., Timepoint, AMF, Absent, Present, delta_MGR),
    function(Timepoint, AMF, Absent, Present, delta_MGR) {
      stmt_mgr_pathogen_shift(Timepoint, AMF, Absent, Present, delta_MGR)
    }
  )) %>%
  dplyr::pull(sentence)

# E2) Formal pathogen contrast on MGR (pp + p)
sent_mgr_path_pp <- mgr_path_con_tbl %>%
  dplyr::arrange(Timepoint, AMF) %>%
  dplyr::mutate(sentence = purrr::pmap_chr(
    dplyr::select(., Timepoint, AMF, estimate, SE, df, t, p),
    function(Timepoint, AMF, estimate, SE, df, t, p) {
      stmt_mgr_pathogen_pp(Timepoint, AMF, estimate, SE, df, t, p)
    }
  )) %>%
  dplyr::pull(sentence)

# Optional: a very short “editor-friendly” synthesis focusing on your exact story:
#   (Community II tends to give benefit; pathogen reduces its absolute biomass;
#    Community I shows weaker benefit/cost patterns; pathogen shifts benefit differently)
editor_takehome <- c(
  "Editor-style take-home (very short):",
  "-----------------------------------",
  "Biomass (g) shows absolute plant size, while MGR (%) shows how much each AMF community helps (or costs) the plant relative to No AMF under the same pathogen/time conditions.",
  "Use Biomass to claim 'which plants were bigger', and MGR/ΔMGR to claim 'which AMF delivered benefit and how pathogen altered that benefit'.",
  ""
)

# Write the text file
out_text <- c(
  "RESULTS (text-ready)",
  "=====================",
  "",
  synthesis,
  editor_takehome,
  "A) Absolute performance (Biomass): AMF effects relative to No AMF (Dunnett; % with g in brackets)",
  "------------------------------------------------------------",
  sent_bio_dunnett,
  "",
  "B) Pathogen sensitivity in absolute performance (Biomass): % change (Present vs Absent) within each AMF",
  "------------------------------------------------------------",
  sent_bio_pathogen_pct,
  "",
  "B2) Pathogen effect in biomass with p-values (Present − Absent; g)",
  "------------------------------------------------------------",
  sent_bio_pathogen_g,
  "",
  "C) AMF benefit/cost relative to No AMF baseline (MGR): tests vs 0",
  "------------------------------------------------------------",
  sent_mgr_vs0,
  "",
  "D) Direct comparison of AMF communities in MGR (Community I vs Community II)",
  "------------------------------------------------------------",
  sent_mgr_IvsII,
  "",
  "E) Pathogen shift in mycorrhizal benefit (ΔMGR = Present − Absent; percentage points)",
  "------------------------------------------------------------",
  sent_mgr_shift,
  "",
  "E2) Pathogen effect on MGR with p-values (Present − Absent; percentage points)",
  "------------------------------------------------------------",
  sent_mgr_path_pp
)

writeLines(out_text, "results/results_text_ready.txt")

cat("\nWrote: results/results_text_ready.txt\n")
cat("First ~40 lines preview:\n\n")
cat(paste(head(out_text, 40), collapse = "\n"), "\n")
###############################################################################
