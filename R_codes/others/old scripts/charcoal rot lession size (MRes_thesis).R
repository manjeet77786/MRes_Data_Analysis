###############################################################################
# Lesion severity on Sorghum bicolor stems inoculated with Macrophomina phaseolina
###############################################################################

## 0) Packages & contrasts -----------------------------------------------------
suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(ggplot2)
  library(ggtext)     # element_markdown()
  library(car)
  library(emmeans)
  library(multcomp)
  library(purrr)
  library(rstatix)    # Levene test
})

options(contrasts = c("contr.treatment", "contr.treatment"))

## 1) Data import & preprocessing ---------------------------------------------
les <- read_excel(path.expand("~/R_MRes/data/lesion length.xlsx")) %>%
  rename(
    Treatment = AMF,
    Pathogen  = Macrophomina,
    lesion_cm = `Lesion length (cm)`
  ) %>%
  filter(
    Timepoint %in% c("1 week after", "2 week after"),
    Pathogen  == "Present"
  ) %>%
  mutate(
    Treatment = factor(
      Treatment,
      levels = c("No AMF", "AM_1", "AM_2"),
      labels = c("No AM Fungi",
                 "AM fungal community I",
                 "AM fungal community II")
    ),
    Timepoint  = factor(Timepoint,
                        levels = c("1 week after", "2 week after")),
    log_lesion = log(lesion_cm)
  )

## 2) One linear model per time-point -----------------------------------------
models <- split(les, les$Timepoint) %>%
  map(~lm(log_lesion ~ Treatment, data = .x))

## 3) Assumption checks & Type-III ANOVA --------------------------------------
results <- imap(models, function(mod, tp) {
  cat("\n---", tp, "---\n")
  df <- les[les$Timepoint == tp, ]
  
  print(shapiro.test(residuals(mod)))
  print(leveneTest(log_lesion ~ Treatment, data = df))
  
  a3 <- Anova(mod, type = "III")
  print(a3)
  
  list(F = a3$`F value`["Treatment"],
       p = a3$`Pr(>F)`["Treatment"])
})

## 4) EMMs (response scale) & Tukey letters -----------------------------------
emm  <- map(models, emmeans, specs = ~Treatment, type = "response")

cld_df <- imap_dfr(emm, \(em, tp) {
  as.data.frame(
    suppressMessages(
      cld(em, Letters = letters, adjust = "tukey")
    )
  ) |>
    mutate(Timepoint = tp)
}) |> 
  rename(Signif = .group)

## 5) Auxiliary summaries ------------------------------------------------------
letter_pos <- les %>%
  group_by(Timepoint, Treatment) %>%
  summarise(
    y = max(log_lesion) * 1.05,
    n = n(),
    .groups = "drop"
  )

cld_df <- left_join(cld_df, letter_pos, by = c("Timepoint", "Treatment"))

summaries <- imap(models, \(mod, tp) {
  g <- emmeans(mod, ~Treatment, type = "response") |>
    as.data.frame() |>
    left_join(filter(cld_df, Timepoint == tp) |> 
                select(Treatment, Signif),
              by = "Treatment") |>
    left_join(letter_pos |> 
                filter(Timepoint == tp) |> 
                select(Treatment, n),
              by = "Treatment")
  
  base <- g$emmean[g$Treatment == "No AM Fungi"]
  
  g %>%
    transmute(
      Treatment,
      n,
      mean_se       = sprintf("%.2f ± %.2f%s", emmean, SE, Signif),
      pct_reduction = round(100 * (1 - emmean / base), 1)
    )
})

summary_table <- bind_rows(
  `1 week` = summaries[["1 week after"]],
  `2 week` = summaries[["2 week after"]],
  .id = "Timepoint"
)

cat("\nCombined lesion-length summary:\n")
print(summary_table)

F1 <- results[["1 week after"]]$F
p1 <- results[["1 week after"]]$p
F2 <- results[["2 week after"]]$F
p2 <- results[["2 week after"]]$p

## 6) Mean ± SE on log scale for plot ------------------------------------------
mean_df <- les %>%
  group_by(Timepoint, Treatment) %>%
  summarise(
    m  = mean(log_lesion),
    se = sd(log_lesion) / sqrt(n()),
    .groups = "drop"
  )

## 7) Plot ---------------------------------------------------------------------
pal <- c(
  "No AM Fungi"            = scales::alpha("grey60", 0.3),
  "AM fungal community I"  = "#0072B2",
  "AM fungal community II" = "#E69F00"
)

theme_np_final <- function(base_size = 15 * 1.61) {
  theme_minimal(base_size = base_size, base_family = "Times") %+replace%
    theme(
      plot.title.position = "plot",
      plot.title          = element_markdown(face = "bold",
                                             size = 20 * 1.61,
                                             colour = "black",
                                             hjust = 0),
      plot.subtitle       = element_text(size = 16 * 1.61,
                                         margin = margin(t = 6, b = 24)),
      plot.caption        = element_text(size = base_size * 0.55,
                                         hjust = 1,
                                         margin = margin(t = 6)),
      axis.title          = element_text(face = "bold",
                                         size = 15 * 1.61),
      axis.text           = element_text(size = 13.5 * 1.61,
                                         colour = "grey20"),
      axis.line           = element_line(colour = "grey50"),
      panel.grid.major.x  = element_blank(),
      panel.grid.major.y  = element_line(colour = "#DDDDDD",
                                         linetype = "dashed"),
      panel.grid.minor    = element_blank(),
      strip.background    = element_rect(fill = "grey80",
                                         colour = NA),
      strip.text          = element_text(face = "bold",
                                         size = 15 * 1.61,
                                         margin = margin(t = 6, b = 6)),
      legend.title        = element_text(face = "bold",
                                         size = 13 * 1.61),
      legend.text         = element_text(size = 12.5 * 1.61),
      panel.spacing.x     = unit(3, "lines"),
      plot.margin         = margin(12, 12, 12, 12)
    )
}

p <- ggplot(les, aes(x = Treatment, y = log_lesion, shape = Treatment)) +
  geom_boxplot(aes(fill = Treatment),
               colour = "grey40",
               width  = 0.5,
               size   = 0.6,
               alpha  = 0.4,
               position = position_dodge(0.8),
               outlier.shape = NA) +
  stat_summary(fun = median,
               geom = "crossbar",
               width = 0.4,
               fatten = 1.5,
               colour = "black",
               position = position_dodge(0.8)) +
  geom_point(aes(fill = Treatment),
             size  = 3,
             alpha = 0.9,
             position = position_jitterdodge(jitter.width = 0.15,
                                             dodge.width  = 0.8),
             show.legend = FALSE) +
  geom_errorbar(data = mean_df,
                aes(x = Treatment, ymin = m - se, ymax = m + se),
                width = 0.2,
                size  = 0.8,
                colour = "black",
                position = position_dodge(0.8),
                inherit.aes = FALSE) +
  geom_point(data = mean_df,
             aes(x = Treatment, y = m, fill = Treatment),
             shape = 23,
             size  = 4,
             colour = "black",
             position = position_dodge(0.8),
             inherit.aes = FALSE) +
  geom_text(data = cld_df,
            aes(x = Treatment, y = y, label = Signif),
            size = 5.3 * 1.61,
            colour = "black",
            position = position_dodge(0.8),
            inherit.aes = FALSE) +
  geom_text(data = cld_df,
            aes(x = Treatment,
                y = min(les$log_lesion) - 0.12,
                label = paste0("n=", n)),
            size = 4.4 * 1.61,
            colour = "grey50",
            position = position_dodge(0.8),
            inherit.aes = FALSE) +
  facet_wrap(~ Timepoint, nrow = 1, scales = "fixed",
             labeller = labeller(Timepoint = c(
               "1 week after" = "1 week post-inoculation",
               "2 week after" = "2 weeks post-inoculation"
             ))) +
  scale_fill_manual(values = pal) +
  scale_shape_manual(values = c(21, 22, 23)) +
  scale_y_continuous(name   = "log\u2091(Lesion length, cm)",
                     breaks = seq(0, 3, 0.5),
                     expand = expansion(add = c(0.2, 0.2))) +
  labs(
    title    = "Charcoal rot lesion severity",
    subtitle = "log\u2091-transformed lesion length (cm)",
    x        = NULL
    
  ) +
  theme_np_final() +
  theme(legend.position = "bottom",
        plot.background = element_blank())

print(p)
