################################################################################
# Foliar XRF Elements — Si, Mn, Cu, Fe, Ca, K, Mg, Na, Al, Cl, S, Zn

################################################################################

# 0) Clear workspace & load libraries -----------------------------------------
rm(list = ls())

suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(stringr); library(tidyr); library(purrr)
  library(ggplot2); library(ggtext); library(ggpubr)
  library(emmeans); library(multcomp); library(multcompView)
  library(car)       # Anova(type = 3)
  library(scales)
})

# Use sum-to-zero contrasts for valid Type III tests
options(contrasts = c("contr.sum", "contr.poly"))

# 1) User settings -------------------------------------------------------------
xlsx_path  <- "~/R_MRes/data/XRF_data.xlsx"
sheet_name <- "Manjeet_sorghum_leaf_XRF."
elements   <- c("P","Si","Mn","Cu","Fe","Ca","K","Mg","Na","Al","Cl","S","Zn")

# Per-element minimum visible ranges (in ORIGINAL unit)
min_range_overrides <- c(
  P=10, Fe = 0.3, Cu = 5, Mn = 5, Zn = 5, Na = 10, Mg = 10, Al = 10,
  Cl = 10, S = 10, K = 50, Ca = 50, Si = 0.10
)

# Headroom multipliers (your settings preserved)
axis_pad_default  <- 1.18
axis_pad_override <- c(Cu = 1.28, Mn = 1.28, Ca = 1.28,
                       Zn = 1.28, Cl = 1.28, Al = 1.28, Na = 1.28)

# Biomass-style look -----------------------------------------------------------
fill_pal   <- c(Absent = "#2C3E50", Present = "#E74C3C")
shape_vals <- c(Absent = 21,        Present = 22)

BASE      <- 15 * 1.61
AXIS_TEXT <- 13.5 * 1.61
AXIS_TIT  <- 15   * 1.61
STRIP_TXT <- 15   * 1.61
TITLE_SZ  <- 20   * 1.61
LEG_TIT   <- 13   * 1.61
LEG_TXT   <- 12.5 * 1.61

# Place CLD letters just below padded cap to avoid cropping
LETTER_FRAC <- 0.96

# 2) Read sheet + tidy names ---------------------------------------------------
raw0 <- read_excel(xlsx_path, sheet = sheet_name)
names(raw0) <- names(raw0) |>
  stringr::str_replace_all("\u00A0", " ") |>
  stringr::str_replace_all("\\s+", " ")  |>
  stringr::str_trim()

# 3) Standardise key columns ---------------------------------------------------
mac_idx <- which(stringr::str_detect(names(raw0), "^Macrophomina\\s*$"))
if (length(mac_idx) != 1) stop("Couldn't uniquely identify 'Macrophomina' after cleaning.")
if (!"AMF" %in% names(raw0)) stop("Expected an 'AMF' column for treatment but did not find it.")

raw <- raw0 %>%
  dplyr::rename(Pathogen = !!names(raw0)[mac_idx], Treatment = AMF) %>%
  dplyr::mutate(Timepoint = stringr::str_trim(Timepoint),
                Pathogen  = stringr::str_trim(as.character(Pathogen)))

# 4) Factors (biomass labels + nicer time labels for facets) ------------------
wanted_levels <- c("Before Pathogen", "1 week after", "2 week after")
time_labels   <- c("Before Pathogen" = "Before pathogen inoculation",
                   "1 week after"    = "1 week post-inoculation",
                   "2 week after"    = "2 weeks post-inoculation")

factorize_common <- function(df) {
  df %>%
    dplyr::filter(Timepoint %in% wanted_levels) %>%
    dplyr::mutate(
      Treatment = factor(Treatment,
                         levels = c("No AMF","AM_1","AM_2"),
                         labels = c("No AM Fungi",
                                    "AM fungal community I",
                                    "AM fungal community II")),
      Pathogen  = factor(Pathogen, levels = c("Absent","Present")),
      Timepoint = factor(Timepoint, levels = wanted_levels)
    )
}

# 5) Helpers -------------------------------------------------------------------
find_element_col <- function(df, element_symbol) {
  nms <- names(df); clean <- gsub("\\s+", " ", trimws(nms))
  patterns <- list(
    paste0("^", element_symbol, "\\s*\\(\\s*ppm\\s*\\)$"),
    paste0("^", element_symbol, "\\s*\\(\\s*%\\s*\\)$"),
    paste0("^", element_symbol, "O2\\s*\\(\\s*%\\s*\\)$")
  )
  for (rx in patterns) {
    hit <- which(grepl(rx, clean)); if (length(hit)) {
      col <- nms[hit[1]]; unit <- if (grepl("%", clean[hit[1]])) "%" else "ppm"
      return(list(col = col, unit = unit))
    }
  }
  loose <- which(grepl(paste0("\\b", element_symbol, "\\b.*\\("), clean, ignore.case = TRUE))
  if (length(loose)) {
    col <- nms[loose[1]]; unit <- if (grepl("%", clean[loose[1]])) "%" else "ppm"
    return(list(col = col, unit = unit))
  }
  stop("Couldn't find a column for element: ", element_symbol, ".")
}

axis_pad_for <- function(elem) {
  if (elem %in% names(axis_pad_override)) axis_pad_override[[elem]] else axis_pad_default
}

# Type III ANOVA + CLDs
run_type3_and_cld <- function(formula, data, specs, labels, note = NULL) {
  m  <- lm(formula, data = data)
  cat("\n--- Type III ANOVA", if (!is.null(note)) paste0(" (", note, ")"), " ---\n")
  print(car::Anova(m, type = 3))  # Type III table
  em <- emmeans::emmeans(m, specs)
  cl <- multcomp::cld(em, adjust = "tukey", Letters = letters)
  as.data.frame(cl) %>% dplyr::rename(Signif = .group) %>% dplyr::mutate(!!!labels)
}

# 6) One-element analysis + biomass-styled plot -------------------------------
analyze_element <- function(element_symbol) {
  info <- find_element_col(raw, element_symbol)
  ycol <- info$col; unit <- info$unit; pad <- axis_pad_for(element_symbol)
  
  xf <- raw %>% dplyr::rename(Y = !!ycol) %>% factorize_common()
  
  # === Baseline (Before Pathogen): one-way Type III on Treatment ===
  base_dat <- dplyr::filter(xf, Timepoint == "Before Pathogen")
  if (nrow(base_dat) < 2 || dplyr::n_distinct(base_dat$Treatment) < 2) {
    warning("Not enough baseline data for ", element_symbol, " — skipping baseline CLD.")
    cld0 <- tibble::tibble()
  } else {
    cld0 <- run_type3_and_cld(
      Y ~ Treatment, base_dat,
      specs  = ~ Treatment,
      labels = list(Pathogen = "Absent", Timepoint = "Before Pathogen"),
      note   = paste(element_symbol, "- baseline")
    )
  }
  
  # === Post-inoculation: two-way Type III (Treatment × Pathogen) per tp ===
  post_lvls <- setdiff(levels(xf$Timepoint), "Before Pathogen")
  cld_post <- lapply(post_lvls, function(tp) {
    dd <- dplyr::filter(xf, Timepoint == tp)
    t_levels <- dplyr::n_distinct(dd$Treatment)
    p_levels <- dplyr::n_distinct(dd$Pathogen)
    if (t_levels >= 2 && p_levels >= 2) {
      run_type3_and_cld(
        Y ~ Treatment * Pathogen, dd,
        specs  = ~ Treatment * Pathogen,
        labels = list(Timepoint = tp),
        note   = paste(element_symbol, "-", tp)
      )
    } else if (t_levels >= 2) {
      # Fallback: one-way Type III on Treatment
      run_type3_and_cld(
        Y ~ Treatment, dd,
        specs  = ~ Treatment,
        labels = list(Pathogen = unique(dd$Pathogen), Timepoint = tp),
        note   = paste(element_symbol, "-", tp, "(Treatment only)")
      )
    } else {
      message(tp, ": insufficient factor levels for ", element_symbol, " — skipping CLD.")
      NULL
    }
  }) %>% purrr::compact() %>% dplyr::bind_rows()
  
  cld_all <- dplyr::bind_rows(cld0, cld_post)
  
  # Axis limits & CLD label positions
  xf_plot <- dplyr::filter(xf, is.finite(Y), !is.na(Treatment), !is.na(Pathogen), !is.na(Timepoint))
  y_min <- suppressWarnings(min(xf_plot$Y, na.rm = TRUE)); if (!is.finite(y_min)) y_min <- 0
  y_max <- suppressWarnings(max(xf_plot$Y, na.rm = TRUE)); if (!is.finite(y_max)) y_max <- 1
  lower_nat <- min(0, y_min)
  upper_nat <- y_max * pad
  min_range <- if (element_symbol %in% names(min_range_overrides)) min_range_overrides[[element_symbol]] else 0
  lower <- lower_nat
  upper <- max(upper_nat, lower + min_range)
  
  
  # Special case: tighten lower limit for Mg to remove extra space under boxes
  if (element_symbol == "Mg") {
    lower <- min(xf_plot$Y, na.rm = TRUE) * 0.98
  }
  
  
  pos_df <- xf_plot %>%
    dplyr::group_by(Timepoint, Treatment, Pathogen) %>%
    dplyr::summarise(y_pos = max(Y, na.rm = TRUE) * pad * LETTER_FRAC, .groups = "drop")
  
  cld_plot_df <- dplyr::left_join(cld_all, pos_df,
                                  by = c("Timepoint","Treatment","Pathogen"))
  
  # Biomass-styled plot
  p <- ggplot2::ggplot(xf_plot, aes(Treatment, Y, fill = Pathogen)) +
    geom_boxplot(width = 0.28, position = position_dodge(0.65), colour = "black",
                 outlier.shape = NA, alpha = 0.78, linewidth = 0.65) +
    geom_jitter(aes(shape = Pathogen),
                position = position_jitterdodge(jitter.width = 0.10, dodge.width = 0.65),
                size = 1.2 * 1.61, colour = "black", alpha = 0.5, stroke = 0.2, show.legend = FALSE) +
    geom_text(data = cld_plot_df,
              aes(label = Signif, y = y_pos, group = Pathogen),
              position = position_dodge2(width = 0.65, preserve = "single"),
              vjust = -0.2, size = 5.3 * 1.61, fontface = "bold", family = "Times") +
    facet_wrap(~ factor(Timepoint, levels = wanted_levels, labels = time_labels), nrow = 1, scales = "fixed") +
    scale_y_continuous(limits = c(lower, upper), breaks = pretty_breaks(6), expand = c(0, 0)) +
    scale_fill_manual(values = fill_pal, name = "Pathogen",
                      guide = guide_legend(override.aes = list(alpha = 1, size = 2.5 * 1.61))) +
    scale_shape_manual(values = shape_vals, name = "Pathogen") +
    scale_x_discrete(labels = c(
      "No AM Fungi"            = "No AM Fungi",
      "AM fungal community I"  = "AM fungal community I",
      "AM fungal community II" = "AM fungal community II"
    )) +
    labs(title = paste0("**Foliar ", element_symbol, " (", unit, ")**"),
         x = "",
         y = bquote(.(element_symbol)~"(" * .(unit) * ")")) +
    theme_pubr(base_size = BASE, base_family = "Times", border = TRUE) +
    theme(
      plot.title         = element_markdown(size = TITLE_SZ, face = "bold", family = "Times"),
      axis.text.x        = element_text(angle = 38, hjust = 1, size = AXIS_TEXT, family = "Times"),
      axis.text.y        = element_text(size = AXIS_TEXT, family = "Times"),
      axis.title         = element_text(size = AXIS_TIT,  family = "Times", margin = margin(r = 10)),
      strip.text         = element_text(face = "bold", size = STRIP_TXT, family = "Times"),
      legend.position    = "bottom",
      legend.title       = element_text(face = "bold", family = "Times", size = LEG_TIT),
      legend.text        = element_text(size = LEG_TXT, family = "Times"),
      panel.grid.major.y = element_line(colour = "#EEEEEE", linetype = "dotted"),
      panel.grid.major.x = element_blank()
    )
  
  print(p)
  invisible(list(element = element_symbol, unit = unit, plot = p))
}

# 7) Run for all elements ------------------------------------------------------
results <- purrr::map(elements, analyze_element)
