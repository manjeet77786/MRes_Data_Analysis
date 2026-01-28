###############################################################################
# Lesion Severity – Relative to No AM Fungi (Control removed from plot)
# KEEP EVERYTHING SAME (data + stats + calculations)
# ONLY CHANGE: plot style to match your Shannon plot
#  - theme_minimal()
#  - vertical + horizontal major grid lines
#  - grey strip background + bold strip text
#  - short facet labels: 1 WPI, 2 WPI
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

# -------------------- 0) File --------------------
LESION_FILE <- "lesion length.xlsx"

# -------------------- 1) Read + clean --------------------
lesion_length <- read_excel(LESION_FILE)
names(lesion_length) <- trimws(names(lesion_length))
lesion_length <- lesion_length %>% mutate(across(where(is.character), ~ trimws(.x)))

# -------------------- 2) Preprocess --------------------
les <- lesion_length %>%
  rename(
    Treatment = AMF,
    Pathogen  = Macrophomina,
    lesion_cm = `Lesion length (cm)`
  ) %>%
  mutate(
    Treatment = trimws(as.character(Treatment)),
    Pathogen  = trimws(as.character(Pathogen)),
    Timepoint = trimws(as.character(Timepoint)),
    Timepoint = dplyr::recode(
      Timepoint,
      "2 weeks after" = "2 week after",
      "1 weeks after" = "1 week after",
      .default = Timepoint
    ),
    lesion_cm = as.numeric(lesion_cm)
  ) %>%
  filter(
    Timepoint %in% c("1 week after", "2 week after"),
    Pathogen == "Present"
  ) %>%
  mutate(
    Treatment = factor(
      Treatment,
      levels = c("No AMF", "AM_1", "AM_2"),
      labels = c("No AM Fungi", "Community I", "Community II")
    ),
    Timepoint = factor(Timepoint, levels = c("1 week after", "2 week after"))
  )

# log requires >0
if (any(!is.finite(les$lesion_cm)) || any(les$lesion_cm <= 0, na.rm = TRUE)) {
  stop("Some lesion_cm are <= 0 or NA after filtering (Pathogen=Present, post timepoints). Fix those values first.")
}
les <- les %>% mutate(log_lesion = log(lesion_cm))

# -------------------- 3) Stats (UNCHANGED: includes control) --------------------
options(contrasts = c("contr.treatment", "contr.treatment"))

models <- split(les, les$Timepoint) %>%
  map(~ lm(log_lesion ~ Treatment, data = .x))

results <- imap(models, function(mod, tp) {
  a3 <- car::Anova(mod, type = "III")
  list(F = a3$`F value`["Treatment"], p = a3$`Pr(>F)`["Treatment"])
})

emm <- map(models, emmeans, specs = ~ Treatment)

cld_df <- imap_dfr(emm, \(em, tp) {
  as.data.frame(suppressMessages(multcomp::cld(em, Letters = letters, adjust = "tukey"))) %>%
    mutate(Timepoint = tp)
}) %>%
  rename(Signif = .group) %>%
  mutate(Signif = stringr::str_trim(Signif))

# -------------------- 4) Relative-to-control dataset for plotting --------------------
control_means <- les %>%
  filter(Treatment == "No AM Fungi") %>%
  group_by(Timepoint) %>%
  summarise(control_mean = mean(log_lesion), .groups = "drop")

les_rel <- les %>%
  filter(Treatment != "No AM Fungi") %>%
  left_join(control_means, by = "Timepoint") %>%
  mutate(log_diff = log_lesion - control_mean)

# mean ± SE for plot
plot_sum <- les_rel %>%
  group_by(Timepoint, Treatment) %>%
  summarise(
    mean_logdiff = mean(log_diff, na.rm = TRUE),
    se_logdiff   = sd(log_diff, na.rm = TRUE) / sqrt(dplyr::n()),
    .groups = "drop"
  )

# CLD letters positioned above mean+SE
cld_plot <- cld_df %>%
  filter(Treatment != "No AM Fungi") %>%
  left_join(plot_sum, by = c("Timepoint", "Treatment")) %>%
  mutate(y_pos = mean_logdiff + se_logdiff + 0.25)

# -------------------- 5) Plot settings --------------------
pal_treat <- c("Community I" = "steelblue2", "Community II" = "orange")

# SHORT facet labels (your preference: "1 WPI", "2 WPI")
time_labels <- c(
  "1 week after" = "1 WPI",
  "2 week after" = "2 WPI"
)

# -------------------- 6) Final plot (ONLY STYLE CHANGED) --------------------
p_enhanced <- ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed",
             colour = "grey40", linewidth = 0.7, alpha = 0.35) +
  
  geom_point(
    data = les_rel,
    aes(x = Treatment, y = log_diff, fill = Treatment),
    position = position_jitter(width = 0.10, height = 0, seed = 1),
    shape = 21, colour = "black",
    size = 2.4, alpha = 0.50, stroke = 0.35,
    show.legend = FALSE
  ) +
  
  geom_errorbar(
    data = plot_sum,
    aes(x = Treatment, ymin = mean_logdiff - se_logdiff, ymax = mean_logdiff + se_logdiff),
    width = 0.20, linewidth = 0.85, colour = "black"
  ) +
  
  geom_point(
    data = plot_sum,
    aes(x = Treatment, y = mean_logdiff, fill = Treatment),
    shape = 21, size = 3.8, colour = "black", stroke = 0.9
  ) +
  
  geom_text(
    data = cld_plot,
    aes(x = Treatment, y = y_pos, label = Signif),
    size = 6, fontface = "bold", color = "black", family = "Times"
  ) +
  
  facet_wrap(
    ~ Timepoint, nrow = 1,
    labeller = labeller(Timepoint = time_labels)
  ) +
  
  scale_fill_manual(values = pal_treat, guide = "none") +
  scale_y_continuous(
    name = "Difference in log<sub>e</sub>(Lesion length, cm)<br>relative to No AM Fungi",
    breaks = pretty_breaks(6),
    expand = expansion(mult = c(0.06, 0.20))
  ) +
  labs(x = NULL, title = "", subtitle = "") +
  
  # --------- SHANNON-LIKE THEME ----------
theme_minimal(base_size = 13, base_family = "Times") +
  theme(
    axis.title.y = element_markdown(size = 15),
    axis.text.x  = element_text(size = 14, angle = 45, hjust = 1, vjust = 1),
    axis.text.y  = element_text(size = 14),
    
    # grey strip background like Shannon
    strip.background = element_rect(fill = "grey90", colour = NA),
    strip.text       = element_text(face = "bold", size = 14),
    
    # show BOTH vertical + horizontal major grid lines
    panel.grid.major.x = element_line(colour = "grey85"),
    panel.grid.major.y = element_line(colour = "grey85"),
    panel.grid.minor   = element_blank(),
    
    legend.position = "none",
    plot.margin     = margin(t = 10, r = 10, b = 10, l = 10)
  ) +
  coord_cartesian(clip = "off")

print(p_enhanced)

# -------------------- 8) Print stats summary --------------------
F1 <- results[["1 week after"]]$F
p1 <- results[["1 week after"]]$p
F2 <- results[["2 week after"]]$F
p2 <- results[["2 week after"]]$p

cat("\n=== STATISTICAL SUMMARY ===\n")
cat("1 week post-inoculation: F =", round(F1, 2), ", p =", signif(p1, 3), "\n")
cat("2 weeks post-inoculation: F =", round(F2, 2), ", p =", signif(p2, 3), "\n")

cat("\nCLD Letters (based on full model incl. control):\n")
print(dplyr::select(cld_df, Timepoint, Treatment, Signif))
