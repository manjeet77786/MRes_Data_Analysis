###############################################################################
# SPAD — 
###############################################################################
suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(tidyr); library(stringr); library(purrr)
  library(ggplot2); library(ggtext); library(ggpubr)
  library(lme4); library(lmerTest); library(emmeans); library(multcomp); library(multcompView)
  library(car); library(scales); library(lubridate)
  library(rstatix); library(writexl); library(readr)
  suppressWarnings(suppressMessages(require(ARTool)))  # optional robust fallback
})
options(contrasts = c("contr.sum", "contr.poly"))

## 0) Paths & config -----------------------------------------------------------
data_dir <- "//ad.uws.edu.au/dfshare/HomesBLK$/90962809/My Documents/R_MRes/data"
infile   <- file.path(data_dir, "spad_readings.xlsx")
if (!file.exists(infile) && file.exists("/mnt/data/spad_readings.xlsx")) infile <- "/mnt/data/spad_readings.xlsx"
stopifnot(file.exists(infile))
out_dir <- dirname(infile)

# Sowing date to compute DAS when sheets are named by date
SOWING_DATE <- "2024-12-09"
sow <- lubridate::ymd(SOWING_DATE)

# AMF-specific pathogen inoculation days (same as height script)
inoc_day <- c(
  "No AM Fungi"            = 74,
  "Community I"  = 83,
  "Community II" = 68
)

# Optional: harvested plants to mask (per sheet name)
harvest_by_sheet <- list(
  "12-02-2025" = c(1:3, 18:20, 52:54, 69:71, 86:88),
  "12/02/2025" = c(1:3, 18:20, 52:54, 69:71, 86:88)
)

## 1) Helpers ------------------------------------------------------------------
norm_names <- function(x) {
  x |>
    str_replace_all("\u00A0", " ") |>
    str_replace_all("[^A-Za-z0-9_ ]+", "_") |>
    str_squish() |>
    str_replace_all("\\s+", "_")  # Fixed: \\s+ instead of \s+
}

find_first <- function(nms, ...) {
  pats <- c(...)
  for (p in pats) {
    hit <- grep(p, nms, ignore.case = TRUE, value = TRUE)
    if (length(hit)) return(hit[1])
  }
  NA_character_
}

spad_rep_cols <- function(nms) {
  reps <- grep("^SPAD(?:[_-]?R)?\\d+$|^SPAD\\s*\\d+$", nms, value = TRUE, ignore.case = TRUE)  # Fixed: \\d and \\s
  if (!length(reps)) reps <- grep("^SPAD$", nms, value = TRUE, ignore.case = TRUE)
  unique(reps)
}

canon_amf <- function(x) {
  x <- as.character(x)
  dplyr::case_when(
    is.na(x) ~ NA_character_,
    str_detect(x, regex("no\\s*am", TRUE)) ~ "No AM Fungi",  # Fixed: \\s
    str_detect(x, regex("(community\\s*i\\b|\\bam[_\\s-]?1\\b)", TRUE)) ~ "Community I",  # Fixed: \\s and \\b
    str_detect(x, regex("(community\\s*ii\\b|\\bam[_\\s-]?2\\b)", TRUE)) ~ "Community II",  # Fixed: \\s and \\b
    x %in% c("No AM Fungi","Community I","Community II") ~ x,
    TRUE ~ x
  )
}

canon_path <- function(x) {
  x <- as.character(x)
  dplyr::case_when(
    is.na(x) ~ NA_character_,
    str_detect(x, regex("^\\s*(absent|no|0|control)\\s*$", TRUE)) ~ "Absent",  # Fixed: \\s
    str_detect(x, regex("^\\s*(present|yes|1|\\+|infected)\\s*$", TRUE)) ~ "Present",  # Fixed: \\s and \\+
    str_detect(x, regex("absent", TRUE)) ~ "Absent",
    str_detect(x, regex("present|infected", TRUE)) ~ "Present",
    TRUE ~ NA_character_
  )
}

mean_se <- function(x, mult = 1) {
  x <- x[is.finite(x)]
  m <- mean(x); se <- stats::sd(x)/sqrt(length(x))
  data.frame(y = m, ymin = m - mult*se, ymax = m + mult*se)
}

## 2) Read ALL sheets -> tidy with DAS ----------------------------------------
sheets <- readxl::excel_sheets(infile)
stopifnot(length(sheets) > 0)

one_sheet <- function(sh) {
  df <- readxl::read_excel(infile, sheet = sh)
  names(df) <- norm_names(names(df))
  
  plant_col <- find_first(names(df), "^Plant[_ ]?ID$", "^ID$")
  amf_col   <- find_first(names(df), "^AMF$")
  path_col  <- find_first(names(df), "^Macrophomina\\b", "^Pathogen\\b")  # Fixed: \\b
  das_col   <- find_first(names(df), "^DAS\\b", "Days[_ ]?After[_ ]?Sowing")  # Fixed: \\b
  
  if (is.na(plant_col) || is.na(amf_col)) return(tibble())
  
  reps <- spad_rep_cols(names(df))
  if (!length(reps)) return(tibble())
  
  df <- df |>
    mutate(across(all_of(reps), ~ suppressWarnings(as.numeric(.)))) |>
    mutate(SPAD_Avg = rowMeans(across(all_of(reps)), na.rm = TRUE))
  
  visit_date <- suppressWarnings(parse_date_time(sh, orders = c("dmy","mdy","ymd")))
  
  out <- df |>
    transmute(
      Visit        = sh,
      VisitIndex   = match(sh, sheets),
      Date         = as.Date(visit_date),
      PlantID      = factor(.data[[plant_col]]),
      AMF          = canon_amf(.data[[amf_col]]),
      Pathogen_grp = factor(canon_path(if (!is.na(path_col)) .data[[path_col]] else NA_character_),
                            levels = c("Absent","Present")),
      # Prefer explicit DAS if present, else compute from SOWING_DATE
      DAS_sheet    = if (!is.na(das_col)) suppressWarnings(as.numeric(.data[[das_col]])) else NA_real_,
      DAS_calc     = if (!is.na(visit_date) && !is.na(sow)) as.numeric(as.Date(visit_date) - sow) else NA_real_,
      SPAD_Avg
    ) |>
    mutate(
      AMF = factor(AMF, levels = c("No AM Fungi","Community I","Community II")),
      DAS = dplyr::coalesce(DAS_sheet, DAS_calc)  # final DAS used everywhere
    )
  
  # Mask harvested plants for this sheet
  if (sh %in% names(harvest_by_sheet)) {
    kill_ids <- as.character(harvest_by_sheet[[sh]])
    out <- out |> mutate(SPAD_Avg = ifelse(as.character(PlantID) %in% kill_ids, NA_real_, SPAD_Avg))
  }
  
  out |> filter(!is.na(AMF), is.finite(SPAD_Avg), is.finite(DAS)) |> droplevels()
}

dat_all <- purrr::map_dfr(sheets, one_sheet)
stopifnot(nrow(dat_all) > 0)

## 3) Exposure: plant-level carry-forward + fixed inoculation days -------------
dat_all <- dat_all %>%
  arrange(AMF, PlantID, DAS) %>%                 # ensure time order for each plant
  group_by(AMF, PlantID) %>%
  mutate(
    Pathogen_grp_cf = as.character(Pathogen_grp) # carry recorded group within a plant
  ) %>%
  tidyr::fill(Pathogen_grp_cf, .direction = "downup") %>%
  ungroup() %>%
  mutate(
    Pathogen_grp_cf = factor(Pathogen_grp_cf, levels = c("Absent","Present")),
    Pathogen_exposure = case_when(
      DAS < inoc_day[as.character(AMF)] ~ "Absent",                   # before inoc → Absent
      TRUE ~ ifelse(is.na(Pathogen_grp_cf), "Absent",                 # on/after inoc → use CF; NA = control
                    as.character(Pathogen_grp_cf))
    ),
    Pathogen_exposure = factor(Pathogen_exposure, levels = c("Absent","Present"))
  )

## 4) Save tidy + summaries ----------------------------------------------------
by_visit <- dat_all |>
  group_by(Visit, AMF, Pathogen_exposure) |>
  summarise(n = n(), mean = mean(SPAD_Avg), sd = sd(SPAD_Avg), .groups = "drop") |>
  mutate(se = sd / sqrt(pmax(n, 1)))

readr::write_csv(dat_all, file.path(out_dir, "spad_long.csv"))
readr::write_csv(by_visit, file.path(out_dir, "spad_summary_by_visit.csv"))
writexl::write_xlsx(list(tidy = dat_all, by_visit = by_visit),
                    path = file.path(out_dir, "spad_outputs.xlsx"))

## 5) REFINED Trajectory plot (DAS on x-axis) - MATCHING HEIGHT STYLE ---------
# NEW COLOR SCHEME - Ash Grey, Sky Blue, Orange
pal_amf <- c(
  "No AM Fungi"            = "#8C8C8C",    # Ash Grey
  "Community I"  = "#00BFFF",    # Sky Blue
  "Community II" = "#E69F00"     # Orange
)

# Calculate group means with SE
means_df <- dat_all |>
  group_by(AMF, Pathogen_exposure, DAS) |>
  summarise(
    SPAD_mean = mean(SPAD_Avg, na.rm = TRUE),
    SPAD_se = sd(SPAD_Avg, na.rm = TRUE) / sqrt(n()),
    n_plants = n(),
    .groups = "drop"
  ) |>
  mutate(
    SPAD_lower = SPAD_mean - SPAD_se,
    SPAD_upper = SPAD_mean + SPAD_se
  )

# REFINED PLOT with new colors and tiny legend
set.seed(1)
p_traj <- ggplot() +
  # Very subtle individual trajectories
  geom_line(data = dat_all %>% filter(Pathogen_exposure == "Absent"),
            aes(x = DAS, y = SPAD_Avg, group = PlantID, color = AMF),
            alpha = 0.15, linewidth = 0.2, lineend = 'butt') +
  geom_line(data = dat_all %>% filter(Pathogen_exposure == "Present"),
            aes(x = DAS, y = SPAD_Avg, group = PlantID, color = AMF),
            alpha = 0.15, linewidth = 0.2, lineend = "butt") +
  
  # Thin confidence ribbons
  geom_ribbon(data = means_df %>% filter(Pathogen_exposure == "Absent"),
              aes(x = DAS, ymin = SPAD_lower, ymax = SPAD_upper, fill = AMF),
              alpha = 0.15, inherit.aes = FALSE) +
  geom_ribbon(data = means_df %>% filter(Pathogen_exposure == "Present"),
              aes(x = DAS, ymin = SPAD_lower, ymax = SPAD_upper, fill = AMF),
              alpha = 0.15, inherit.aes = FALSE) +
  
  # MAIN FEATURE: Bold trajectories with clear differentiation
  # No pathogen - solid thick lines
  geom_line(data = means_df %>% filter(Pathogen_exposure == "Absent"),
            aes(x = DAS, y = SPAD_mean, color = AMF),
            linewidth = 2.5, alpha = 1) +
  
  # With pathogen - distinctive dashed lines + larger points
  geom_line(data = means_df %>% filter(Pathogen_exposure == "Present"),
            aes(x = DAS, y = SPAD_mean, color = AMF),
            linewidth = 2.5, alpha = 1, linetype = "22") +
  geom_point(data = means_df %>% filter(Pathogen_exposure == "Present"),
             aes(x = DAS, y = SPAD_mean, color = AMF, fill = AMF),
             size = 2.5, shape = 21, stroke = 1.5, alpha = 1) +
  
  # Clean inoculation timing - dotted lines
  geom_vline(xintercept = c(68, 74, 83), color = "grey60", 
             linetype = "dotted", linewidth = 0.8, alpha = 0.7) +
  
  # SMALL DAS LABELS POSITIONED ABOVE the vertical lines
  annotate("text", x = 68, y = max(dat_all$SPAD_Avg, na.rm = TRUE) * 1.05, 
           label = "68 DAS", color = "#E69F00", size = 4) +
  annotate("text", x = 74, y = max(dat_all$SPAD_Avg, na.rm = TRUE) * 1.05, 
           label = "74 DAS", color = "#8C8C8C", size = 4) +
  annotate("text", x = 83, y = max(dat_all$SPAD_Avg, na.rm = TRUE) * 1.05, 
           label = "83 DAS", color = "#00BFFF", size = 4) +
  
  # New color scales
  scale_colour_manual(values = pal_amf, name = "Treatment") +
  scale_fill_manual(values = pal_amf, guide = "none") +
  
  scale_x_continuous(
    breaks = pretty(dat_all$DAS),
    expand = expansion(mult = c(0.02, 0.04))
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0.02, 0.08))
  ) +
  
  # Professional labels
  labs(
    title = NULL,
    x = "Days after sowing", 
    y = "SPAD index"
  ) +
  
  # SOPHISTICATED THEME with professional border and TINY LEGEND
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_markdown(size = 20, face = "bold", family = "Times", hjust = 0, margin = margin(b = 8)),
    axis.title = element_text(size = 19),
    axis.text = element_text(size = 15, color = "grey30"),
    
    # SOPHISTICATED BORDER - matching previous style
    panel.grid.major.y = element_line(color = "#F0F0F0", linewidth = 0.4),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray30", fill = NA, linewidth = 0.5),
    panel.background = element_rect(fill = "white", color = NA),
    
    # TINY LEGEND
    legend.position = c(0.02, 0.98),
    legend.justification = c(0, 1),
    legend.background = element_rect(fill = "white", color = "gray30", linewidth = 0.2),
    legend.margin = margin(7, 12, 7, 7),         # TINY margins
    legend.title = element_text(size = 18),     # Small title
    legend.text = element_text(size = 18),      # Small text  
    legend.key.size = unit(0.8, "cm"),         # Small keys
    legend.key.width = unit(0.6, "cm"),        # Narrow keys
    legend.spacing.y = unit(0.8, "cm"),        # Tight spacing
    
    # Professional margins
    plot.margin = margin(15, 15, 15, 15),
    
    # Clean background
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  
  # Enhanced legend with smaller lines
  guides(
    color = guide_legend(
      title = NULL,
      override.aes = list(linewidth = 2, alpha = 1)
    )
  )

print(p_traj)
ggsave(file.path(out_dir, "SPAD_trajectories_DAS.png"), p_traj, width = 12, height = 8, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "SPAD_trajectories_DAS.pdf"), p_traj, width = 12, height = 8)

## 7) LMM on DAS + diagnostics -------------------------------------------------
dat_all <- dat_all |> mutate(DAS_c = DAS - mean(DAS, na.rm = TRUE))

ctrl <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5))
m_try <- try(lmer(SPAD_Avg ~ AMF * Pathogen_exposure * DAS_c + (1 + DAS_c | PlantID),
                  data = dat_all, control = ctrl), silent = TRUE)

m_spad <- if (inherits(m_try, "try-error") || isSingular(m_try)) {
  lmer(SPAD_Avg ~ AMF * Pathogen_exposure * DAS_c + (1 | PlantID), data = dat_all, control = ctrl)
} else m_try

cat("\n=== LMM summary (AMF × exposure × DAS) ===\n"); print(summary(m_spad), corr = FALSE)
cat("\n=== Type-III ANOVA (Satterthwaite dfs) ===\n"); print(anova(m_spad, type = 3))

# Residual diagnostics
res <- resid(m_spad)
cat("\n--- Residual normality (Shapiro) ---\n")
if (length(res) > 5000) { set.seed(1); print(shapiro_test(sample(res, 5000))) } else { print(shapiro_test(res)) }

cat("\n--- Homogeneity (Levene on |residuals| by AMF×exposure) ---\n")
lev_dat <- dat_all |> mutate(resid = resid(m_spad, type = "pearson"))
print(leveneTest(abs(resid) ~ interaction(AMF, Pathogen_exposure), data = lev_dat))

# EMMs at final DAS
final_DAS <- max(dat_all$DAS, na.rm = TRUE)
emm_finalDAS <- emmeans(m_spad, ~ AMF * Pathogen_exposure,
                        at = list(DAS_c = final_DAS - mean(dat_all$DAS, na.rm = TRUE)))
cat("\n--- EMMs at final DAS ---\n"); print(summary(emm_finalDAS))

# Growth-rate contrasts (slope on DAS)
slp <- emtrends(m_spad, ~ AMF * Pathogen_exposure, var = "DAS_c")
cat("\n--- Growth-rate estimates (SPAD units per day) ---\n"); print(summary(slp))
cat("\n--- Pairwise slope tests (Tukey) ---\n"); print(pairs(slp, adjust = "tukey"))

## 8) Optional robust sensitivity (ART) ---------------------------------------
try({
  if ("ARTool" %in% rownames(installed.packages())) {
    tb <- pretty(dat_all$DAS, n = 3)
    dat_art <- dat_all |> mutate(DAS_bin = cut(DAS, breaks = unique(tb), include.lowest = TRUE, ordered_result = TRUE))
    artm <- ARTool::art(SPAD_Avg ~ AMF * Pathogen_exposure * DAS_bin, data = dat_art)
    cat("\n=== Robust ART ANOVA (sensitivity) ===\n"); print(anova(artm))
  }
}, silent = TRUE)

## 9) Optional sanity checks (quiet) -------------------------------------------
# 1) dashed "Present" should begin only at/after inoculation DAS:
suppressWarnings({
  chk1 <- dat_all %>%
    group_by(AMF, Pathogen_exposure) %>%
    summarise(min_DAS_present =
                if (any(Pathogen_exposure == "Present"))
                  min(DAS[Pathogen_exposure == "Present"], na.rm = TRUE) else Inf,
              .groups = "drop")
  print(chk1)
})

# 2) each PlantID should have a single exposure category after inoculation:
chk2 <- dat_all %>%
  filter(DAS >= inoc_day[as.character(AMF)]) %>%
  count(PlantID, AMF, Pathogen_exposure) %>%
  count(PlantID, AMF) %>%
  filter(n > 1)

if (nrow(chk2) == 0) message("Per-plant exposure is stable post-inoculation ✔") else print(chk2)

## 10) Console summary ---------------------------------------------------------
cat("\nSheets read:", paste(sheets, collapse = ", "), "\n")
cat("Tidy rows:", nrow(dat_all), "   Unique plants:", dplyr::n_distinct(dat_all$PlantID), "\n")
cat("Saved:\n  -", file.path(out_dir, "spad_long.csv"),
    "\n  -", file.path(out_dir, "spad_summary_by_visit.csv"),
    "\n  -", file.path(out_dir, "spad_outputs.xlsx"),
    "\n  -", file.path(out_dir, "SPAD_trajectories_DAS.png / .pdf"), "\n")

