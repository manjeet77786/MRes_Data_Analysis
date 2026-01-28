###############################################################################
# Lesion Severity — SAME stats/calculations as your script
# ONLY change: plot STYLE to match Shannon code (theme_minimal + grey strip bg,
#              bold strip text, legend top, x text angle 45, minimal borders)
###############################################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(ggtext)
  library(ggpubr)
  library(scales)
  library(car)
  library(emmeans)
  library(multcomp)
})

# -------------------- 0) File settings --------------------
LESION_FILE <- "lesion length.xlsx"  # or "lesion length.csv"
SHEET       <- 1                     # used only if Excel

# Timepoints to keep
keep_timepoints <- c("1 week after", "2 week after")

# >>> ONLY NEW LINE(S): plants to drop <<<
drop_plants <- c("67", "68")

# Treatment mapping (robust to your common labels)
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

# Standardise timepoint strings (matches your pattern)
fix_timepoint <- function(x) {
  x <- trimws(as.character(x))
  dplyr::recode(
    x,
    "2 weeks after" = "2 week after",
    "1 weeks after" = "1 week after",
    .default = x
  )
}

# -------------------- 1) Read --------------------
stopifnot(file.exists(LESION_FILE))

raw <- if (grepl("\\.csv$", LESION_FILE, ignore.case = TRUE)) {
  readr::read_csv(LESION_FILE, show_col_types = FALSE)
} else {
  readxl::read_excel(LESION_FILE, sheet = SHEET)
}

names(raw) <- trimws(names(raw))
raw <- raw %>% mutate(across(where(is.character), ~ trimws(.x)))

# Detect columns (so you’re not locked to exact headers)
nms <- names(raw)

pick_first <- function(nms, candidates) {
  hit <- candidates[candidates %in% nms]
  if (length(hit) == 0) NA_character_ else hit[1]
}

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
    "  Lesion (cm)   = ", col_les, "\n\n",
    "Fix your column names OR update the candidate lists in the script."
  )
}

# -------------------- 2) Preprocess (UNCHANGED logic) --------------------
les <- raw %>%
  transmute(
    Plant_ID  = if (!is.na(col_pid)) .data[[col_pid]] else row_number(),
    Treatment = map_treatment(.data[[col_amf]]),
    Timepoint = fix_timepoint(.data[[col_tp]]),
    Pathogen  = trimws(as.character(.data[[col_path]])),
    lesion_cm = as.numeric(.data[[col_les]])
  ) %>%
  # >>> ONLY NEW FILTER: drop Plant_ID 67 & 68 from everything <<<
  filter(!as.character(Plant_ID) %in% drop_plants) %>%
  filter(
    Timepoint %in% keep_timepoints,
    Pathogen == "Present"
  ) %>%
  mutate(
    Treatment = factor(
      Treatment,
      levels = c("No AM Fungi", "Community I", "Community II")
    ),
    Timepoint = factor(Timepoint, levels = keep_timepoints)
  )

# log requires > 0
if (any(!is.finite(les$lesion_cm)) || any(les$lesion_cm <= 0, na.rm = TRUE)) {
  stop("Some lesion_cm are <= 0 or NA after filtering (Pathogen=Present, post timepoints). Fix those values first.")
}
les <- les %>% mutate(log_lesion = log(lesion_cm))

# -------------------- 3) Statistical analysis (SAME AS YOUR SCRIPT) ----------
options(contrasts = c("contr.treatment", "contr.treatment"))

models <- split(les, les$Timepoint) %>%
  purrr::map(~ lm(log_lesion ~ Treatment, data = .x))

results <- purrr::imap(models, function(mod, tp) {
  a3 <- car::Anova(mod, type = "III")
  list(F = a3$`F value`["Treatment"], p = a3$`Pr(>F)`["Treatment"])
})

emm <- purrr::map(models, emmeans, specs = ~ Treatment, type = "response")

cld_df <- purrr::imap_dfr(emm, \(em, tp) {
  as.data.frame(suppressMessages(multcomp::cld(em, Letters = letters, adjust = "tukey"))) %>%
    mutate(Timepoint = tp)
}) %>%
  rename(Signif = .group) %>%
  mutate(Signif = stringr::str_trim(Signif))

# -------------------- 4) Plot summaries (for mean ± SE) ----------------------
plot_sum <- les %>%
  group_by(Timepoint, Treatment) %>%
  summarise(
    n        = dplyr::n(),
    mean_log = mean(log_lesion, na.rm = TRUE),
    se_log   = sd(log_lesion, na.rm = TRUE) / sqrt(n),
    .groups  = "drop"
  )

# Timepoint-specific offsets so letters don’t collide with error bars
tp_offset <- les %>%
  group_by(Timepoint) %>%
  summarise(rng = max(log_lesion, na.rm = TRUE) - min(log_lesion, na.rm = TRUE), .groups = "drop") %>%
  mutate(offset = pmax(0.18, 0.08 * rng))

cld_plot <- cld_df %>%
  left_join(plot_sum, by = c("Timepoint", "Treatment")) %>%
  left_join(tp_offset, by = "Timepoint") %>%
  mutate(y_pos = mean_log + se_log + offset)

# -------------------- 5) Style (same palette as your file) -------------------
pal_colors <- c(
  "No AM Fungi"  = "#8C8C8C",
  "Community I"  = "steelblue2",
  "Community II" = "orange"
)

time_labels <- c(
  "1 week after" = "1 WPI",
  "2 week after" = "2 WPI"
)

# -------------------- 6) Plot (STYLE CHANGED to match Shannon) ---------------
set.seed(1)

p <- ggplot() +
  geom_point(
    data = les,
    aes(x = Treatment, y = log_lesion, fill = Treatment, colour = Treatment),
    position = position_jitter(width = 0.10, height = 0),
    shape = 21, colour = "black",
    size = 2.4, alpha = 0.60, stroke = 0.35,
    show.legend = FALSE
  ) +
  geom_errorbar(
    data = plot_sum,
    aes(x = Treatment, ymin = mean_log - se_log, ymax = mean_log + se_log),
    width = 0.20, linewidth = 0.85, colour = "black"
  ) +
  geom_point(
    data = plot_sum,
    aes(x = Treatment, y = mean_log, fill = Treatment),
    shape = 21, size = 4.0, colour = "black", stroke = 0.9,
    show.legend = TRUE
  ) +
  geom_text(
    data = cld_plot,
    aes(x = Treatment, y = y_pos, label = Signif),
    size = 5, fontface = "bold", colour = "gray30", family = "Times"
  ) +
  facet_wrap(
    ~ Timepoint, nrow = 1,
    labeller = labeller(Timepoint = time_labels)
  ) +
  scale_fill_manual(values = pal_colors, name = NULL) +
  scale_colour_manual(values = pal_colors, guide = "none") +
  scale_y_continuous(
    name = "log<sub>e</sub>(Lesion length, cm)",
    breaks = pretty_breaks(6),
    expand = expansion(mult = c(0.02, 0.18))
  ) +
  labs(x = NULL, title = NULL, subtitle = NULL) +
  coord_cartesian(clip = "off") +
  theme_minimal(base_size = 13) +
  theme(
    legend.position  = "none",
    legend.direction = "horizontal",
    
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, family = "Times"),
    axis.text.y = element_text(family = "Times"),
    axis.title.y = element_markdown(family = "Times"),
    
    # Shannon-like strip styling
    strip.background = element_rect(fill = "grey90", colour = NA),
    strip.text       = element_text(face = "bold", family = "Times"),
    
    # keep clean/minimal look
    panel.grid.major.y = element_line(colour = "#DDDDDD"),
    panel.grid.major.x = element_line(colour = "#DDDDDD"),
    panel.grid.minor   = element_blank(),
    plot.margin        = margin(t = 10, r = 10, b = 10, l = 10)
  )

print(p)

# -------------------- 7) Optional save (uncomment) ---------------------------
# if (requireNamespace("ragg", quietly = TRUE)) {
#   ggsave("lesion_points_SE_CLD.png", p, device = ragg::agg_png,
#          width = 12, height = 6.2, dpi = 400, bg = "white")
# } else {
#   ggsave("lesion_points_SE_CLD.png", p, width = 12, height = 6.2, dpi = 400, bg = "white")
# }

# -------------------- 8) Print stats summary (same as your script) -----------
F1 <- results[["1 week after"]]$F
p1 <- results[["1 week after"]]$p
F2 <- results[["2 week after"]]$F
p2 <- results[["2 week after"]]$p

cat("\n=== STATISTICAL SUMMARY ===\n")
cat("1 week post-inoculation: F =", round(F1, 2), ", p =", signif(p1, 3), "\n")
cat("2 weeks post-inoculation: F =", round(F2, 2), ", p =", signif(p2, 3), "\n")

cat("\nCLD Letters:\n")
print(dplyr::select(cld_df, Timepoint, Treatment, Signif))
