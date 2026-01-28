###############################################################################
# Assumption checks for Foliar Phosphorus (ppm)
# Mirrors YOUR analysis structure:
#   - Before Pathogen:     Y ~ Treatment
#   - 1 WPI / 2 WPI:       Y ~ Treatment * Pathogen   (run separately per timepoint)
#
# Outputs:
#   results/assumption_checks_phosphorus/
#     diag_P_BeforePathogen.pdf, diag_P_BeforePathogen.txt
#     diag_P_1WPI.pdf,            diag_P_1WPI.txt
#     diag_P_2WPI.pdf,            diag_P_2WPI.txt
###############################################################################

rm(list = ls())
suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(car)
})

options(contrasts = c("contr.sum","contr.poly"))

# ------------------------ 0) USER SETTINGS -----------------------------------
XRF_FILE <- "XRF_data.xlsx"   # or "XRF_data.csv"
SHEET    <- 1                 # used only if Excel

wanted_levels <- c("Before Pathogen","1 week after","2 week after")
drop_plants <- c("67","68")

out_dir <- file.path("results", "assumption_checks_phosphorus")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------ helper: robust column detection ---------------------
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

# ------------------------ 1) READ + TIDY -------------------------------------
stopifnot(file.exists(XRF_FILE))

xrf_raw <- if (grepl("\\.csv$", XRF_FILE, ignore.case = TRUE)) {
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
    P_ppm    = as.numeric(.data[[col_p]])
  ) %>%
  filter(!as.character(Plant_ID) %in% drop_plants) %>%
  mutate(
    Timepoint = standardize_timepoint(as.character(Time_raw)),
    Treatment = dplyr::recode(
      as.character(AMF_raw),
      "No AMF"      = "No AM Fungi",
      "No AM Fungi" = "No AM Fungi",
      "AM_1"        = "Community I",
      "AM_2"        = "Community II",
      "Community I" = "Community I",
      "Community II"= "Community II",
      .default      = as.character(AMF_raw)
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
    Pathogen  = factor(Pathogen, levels = c("Absent","Present")),
    Timepoint = factor(Timepoint, levels = wanted_levels, ordered = TRUE),
    Y = P_ppm
  ) %>%
  filter(is.finite(Y)) %>%
  droplevels()

# ------------------------ 2) Diagnostics function ----------------------------
diag_lm <- function(mod, dat, group_var, tag) {
  
  txt_file <- file.path(out_dir, paste0("diag_", tag, ".txt"))
  pdf_file <- file.path(out_dir, paste0("diag_", tag, ".pdf"))
  
  # ---- text ----
  sink(txt_file)
  cat("MODEL TAG: ", tag, "\n\n", sep = "")
  cat("Formula:\n"); print(formula(mod)); cat("\n")
  cat("Summary:\n"); print(summary(mod)); cat("\n")
  
  cat("Type-III ANOVA (car::Anova):\n")
  print(car::Anova(mod, type = 3)); cat("\n")
  
  cat("Shapiro-Wilk test on residuals (sensitive with larger n):\n")
  print(shapiro.test(residuals(mod))); cat("\n")
  
  cat("Non-constant variance test (car::ncvTest):\n")
  print(car::ncvTest(mod)); cat("\n")
  
  cat("Outlier test (car::outlierTest):\n")
  ot <- try(car::outlierTest(mod), silent = TRUE)
  if (inherits(ot, "try-error")) {
    cat("outlierTest failed/NA for this model.\n\n")
  } else {
    print(ot); cat("\n")
  }
  
  cat("Cook's distance (top 10):\n")
  cd <- cooks.distance(mod)
  cd_ord <- order(cd, decreasing = TRUE)
  top_n <- min(10, length(cd_ord))
  top <- cd_ord[seq_len(top_n)]
  print(data.frame(
    row = top,
    CookD = unname(cd[top]),
    fitted = unname(fitted(mod)[top]),
    resid = unname(residuals(mod)[top])
  ))
  cat("\nRule of thumb CookD > 4/n:\n")
  thr <- 4 / nobs(mod)
  cat("Threshold:", thr, "\n")
  flag <- which(cd > thr)
  if (length(flag) == 0) {
    cat("No points above threshold.\n\n")
  } else {
    cat("Rows above threshold:\n"); print(flag); cat("\n")
  }
  
  # Levene on residuals by group (good for factor designs)
  cat("Levene test on residuals by group:\n")
  res <- residuals(mod)
  gv  <- dat[[group_var]]
  print(car::leveneTest(res ~ gv))
  sink()
  
  # ---- plots ----
  pdf(pdf_file, width = 11, height = 8.5)
  op <- par(no.readonly = TRUE)
  on.exit(par(op), add = TRUE)
  
  par(mfrow = c(2,2))
  plot(mod, which = 1)  # Residuals vs Fitted
  plot(mod, which = 2)  # QQ
  plot(mod, which = 3)  # Scale-Location
  plot(mod, which = 5)  # Residuals vs Leverage (Cook's)
  
  par(mfrow = c(2,2))
  hist(rstandard(mod),
       main = paste0(tag, ": Std residuals"),
       xlab = "Standardized residuals")
  boxplot(residuals(mod) ~ dat[[group_var]],
          main = paste0(tag, ": Residuals by group"),
          xlab = group_var, ylab = "Residuals", las = 2)
  plot(cooks.distance(mod), type = "h",
       main = paste0(tag, ": Cook's distance"),
       xlab = "Row", ylab = "Cook's D")
  abline(h = 4 / nobs(mod), lty = 2)
  car::qqPlot(mod, main = paste0(tag, ": car::qqPlot (studentized residuals)"))
  
  dev.off()
  
  cat("Saved diagnostics:\n  ", pdf_file, "\n  ", txt_file, "\n", sep = "")
}

# ------------------------ 3) Fit models exactly like your CLD workflow --------
# A) Before Pathogen
df0 <- df %>% filter(Timepoint == "Before Pathogen") %>%
  mutate(group = Treatment)

if (n_distinct(df0$Treatment) > 1) {
  m0 <- lm(Y ~ Treatment, data = df0)
  diag_lm(m0, df0, "group", "P_BeforePathogen")
} else {
  message("Before Pathogen: only one Treatment level found; skipping model.")
}

# B) Post timepoints separately
post_levels <- setdiff(levels(df$Timepoint), "Before Pathogen")

for (tp in post_levels) {
  dd <- df %>% filter(Timepoint == tp) %>% droplevels()
  
  # choose model form based on what exists
  if (n_distinct(dd$Treatment) <= 1) {
    message(tp, ": only one Treatment level found; skipping.")
    next
  }
  
  if (n_distinct(dd$Pathogen) > 1) {
    # your main post model per timepoint
    m <- lm(Y ~ Treatment * Pathogen, data = dd)
    dd <- dd %>% mutate(group = interaction(Treatment, Pathogen, drop = TRUE, sep = " | "))
  } else {
    # fallback if only one pathogen level exists
    m <- lm(Y ~ Treatment, data = dd)
    dd <- dd %>% mutate(group = Treatment)
  }
  
  tag <- if (tp == "1 week after") "P_1WPI" else if (tp == "2 week after") "P_2WPI" else paste0("P_", gsub("\\s+","",tp))
  diag_lm(m, dd, "group", tag)
}

# OPTIONAL (if you ever want an overall post-inoculation assumption check)
# df_post_all <- df %>% filter(Timepoint != "Before Pathogen")
# m_all <- lm(Y ~ Treatment * Pathogen * Timepoint, data = df_post_all)
# df_post_all <- df_post_all %>% mutate(group = interaction(Treatment, Pathogen, Timepoint, drop=TRUE, sep=" | "))
# diag_lm(m_all, df_post_all, "group", "P_PostOverall")
