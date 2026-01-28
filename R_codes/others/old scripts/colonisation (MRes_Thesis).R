###############################################################################
# AMF Colonisation - plots and tables 
###############################################################################

## 0) Libraries
suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggtext)
  library(multcomp)
  library(car)
  library(emmeans)
  library(broom)
  library(extrafont)  # ensure Times is available
})
# Load Windows fonts quietly (skip safely if already loaded)
try(extrafont::loadfonts(device = "win", quiet = TRUE), silent = TRUE)

options(contrasts = c("contr.sum", "contr.poly"))

## 1) Import & Tidy Data
col <- read_excel(
  "\\\\ad.uws.edu.au\\dfshare\\HomesBLK$\\90962809\\My Documents\\R_MRes\\data\\AMF colonisation.xlsx"
) %>%
  filter(AMF %in% c("AM_1","AM_2")) %>%
  rename(
    JustHypae    = `Just Hypae`,
    Vesicle      = Vesicle,
    Arbuscule    = Arbuscule,
    ArbusculeVes = `Arbuscule & Vesicle`,
    AMFAbsent    = `AMF Absent`
  ) %>%
  mutate(
    AMF       = factor(AMF, levels = c("AM_1", "AM_2"),
                       labels = c("AM fungal community I", "AM fungal community II")),
    Pathogen  = factor(Macrophomina, levels = c("Absent", "Present")),
    Timepoint = factor(Timepoint, levels = c("Before Pathogen", "1 week after", "2 week after"))
  ) %>%
  mutate(
    total_intersections = JustHypae + Arbuscule + Vesicle + ArbusculeVes + AMFAbsent,
    pct_hyphae    = (JustHypae + Arbuscule + Vesicle + ArbusculeVes) / total_intersections * 100,
    pct_arbuscule = (Arbuscule + ArbusculeVes) / total_intersections * 100,
    pct_vesicle   = (Vesicle + ArbusculeVes) / total_intersections * 100,
    pct_total_amf = (JustHypae + Arbuscule + Vesicle + ArbusculeVes) / total_intersections * 100
  )

## 2) Diagnostics
mod_global <- lm(pct_total_amf ~ AMF * Pathogen * Timepoint, data = col)
par(mfrow = c(2, 2)); plot(mod_global, which = c(1, 2, 3, 5), id.n = 0); par(mfrow = c(1, 1))
print(shapiro.test(residuals(mod_global)))
print(leveneTest(pct_total_amf ~ AMF * Pathogen * Timepoint, data = col))

## 3) Type III ANOVA (post-inoculation only)
col_post <- filter(col, Timepoint != "Before Pathogen")
anova3 <- Anova(lm(pct_total_amf ~ AMF * Pathogen * Timepoint, data = col_post), type = "III")
cat("=== Type III ANOVA (post-inoculation only) ===\n")
print(anova3)

## 4) Week Summaries (Tables)
wk_summary <- function(df){
  df %>%
    group_by(AMF, Pathogen) %>%
    summarise(mean_pct = mean(pct_total_amf, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = Pathogen, values_from = mean_pct, names_prefix = "mean_") %>%
    rename(pathogen_free = mean_Absent, pathogen_inoculated = mean_Present) %>%
    mutate(percent_change = round((pathogen_free - pathogen_inoculated)/pathogen_free*100, 1))
}
cat("\n=== Week 1 Summary Table ===\n"); print(wk_summary(filter(col_post, Timepoint == "1 week after")))
cat("\n=== Week 2 Summary Table ===\n"); print(wk_summary(filter(col_post, Timepoint == "2 week after")))

## 5) Tukey HSD for Week 1 (Table)
mod_wk1 <- lm(pct_total_amf ~ Pathogen * AMF, data = filter(col_post, Timepoint == "1 week after"))
cat("\n=== Tukey HSD for Week 1 (emmeans) ===\n")
print(emmeans(mod_wk1, ~ Pathogen | AMF) %>% pairs(adjust = "tukey"))

## 6) Structure Table (for each Structure and Timepoint)
structure_table <- col %>%
  pivot_longer(cols = c(pct_hyphae, pct_arbuscule, pct_vesicle),
               names_to = "Structure", values_to = "Percent") %>%
  mutate(Structure = recode_factor(Structure,
                                   pct_hyphae    = "Hyphae",
                                   pct_arbuscule = "Arbuscules",
                                   pct_vesicle   = "Vesicles")) %>%
  group_by(Timepoint, Structure, AMF) %>%
  summarise(mean = mean(Percent, na.rm = TRUE), .groups = "drop")
cat("\n=== Structure × Timepoint × AMF Table ===\n")
print(structure_table)

## 7) Table: AMF × Pathogen interaction means (all timepoints)
interaction_table <- col %>%
  group_by(Timepoint, AMF, Pathogen) %>%
  summarise(mean_total = mean(pct_total_amf, na.rm = TRUE), .groups = "drop")
cat("\n=== AMF × Pathogen interaction (all timepoints) ===\n")
print(interaction_table)

## 8) Color palettes 
pal_amf  <- c("AM fungal community I"  = "#0072B2",  # Blue
              "AM fungal community II" = "#E69F00")  # Orange (colorblind safe)
pal_path <- c(Absent = "#2C3E50", Present = "#E74C3C")  # Green, Vermillion

time_labels <- c("Before Pathogen" = "Before pathogen inoculation",
                 "1 week after"    = "1 week post-inoculation",
                 "2 week after"    = "2 weeks post-inoculation")

## ---- Font/style to match biomass script (Times + 1.61 scaling)
facet_theme <- theme(
  plot.title         = element_markdown(size = 18 * 1.61, family = "Times", face = "bold", margin = margin(b = 12)),
  strip.background   = element_rect(fill = "#F6F6F6", colour = "#B0B0B0", linewidth = 1.2),
  strip.text         = element_text(face = "bold", size = 15 * 1.61, family = "Times", colour = "#444444"),
  axis.text          = element_text(size = 13 * 1.61, family = "Times", colour = "#343434"),
  axis.title         = element_text(size = 14 * 1.61, family = "Times", face = "bold"),
  panel.grid.major.y = element_line(colour = "#EEEEEE", linetype = "dotted"),
  panel.grid.major.x = element_blank(),
  panel.spacing      = unit(1.2, "lines"),
  legend.title       = element_text(face = "bold", size = 13 * 1.61, family = "Times"),
  legend.text        = element_text(size = 12 * 1.61, family = "Times"),
  legend.key         = element_rect(fill = NA, colour = NA),
  panel.border       = element_rect(colour = "#999999", fill = NA, linewidth = 1.0)
)

## 9) AM fungal community × Pathogen effect on AMF structures (per Structure × Timepoint)
col_long <- col %>%
  pivot_longer(cols = c(pct_hyphae, pct_arbuscule, pct_vesicle),
               names_to  = "Structure", values_to = "Percent") %>%
  mutate(Structure = recode_factor(Structure,
                                   pct_hyphae    = "Hyphae",
                                   pct_arbuscule = "Arbuscules",
                                   pct_vesicle   = "Vesicles"))

# Tukey letters for AMF × Pathogen within each Structure × Timepoint
cld_struct_amf_path <- col_long %>%
  group_by(Timepoint, Structure) %>%
  group_modify(~{
    df <- .x
    df$G <- interaction(df$AMF, df$Pathogen, sep = " × ")
    m <- aov(Percent ~ G, data = df)
    Ls <- tryCatch(
      multcomp::cld(multcomp::glht(m, linfct = multcomp::mcp(G = "Tukey")),
                    adjust = "tukey")$mcletters$Letters,
      error = function(e) setNames(rep(NA, nlevels(df$G)), levels(df$G))
    )
    tibble(G = names(Ls), Signif = unname(Ls), y_pos = max(df$Percent, na.rm = TRUE) * 1.07)
  }) %>%
  tidyr::separate(G, into = c("AMF","Pathogen"), sep = " × ")

# Plot with Pathogen dodged, like total-AMF plot
p_struct_amf <- ggplot(col_long, aes(AMF, Percent, fill = Pathogen)) +
  geom_boxplot(width = 0.48, outlier.shape = NA, alpha = 0.82, colour = "grey30",
               linewidth = 1.2, position = position_dodge(0.8)) +
  geom_jitter(aes(colour = Pathogen),
              position = position_jitterdodge(jitter.width = 0.14, dodge.width = 0.8),
              size = 1.5, alpha = 0.33) +
  geom_text(data = cld_struct_amf_path,
            aes(y = y_pos, label = Signif, colour = Pathogen),
            position = position_dodge(0.8),
            size = 5.2 * 1.61, family = "Times", fontface = "bold") +
  facet_grid(Structure ~ Timepoint, labeller = labeller(Timepoint = time_labels)) +
  scale_fill_manual(values = pal_path, name = "Pathogen") +
  scale_colour_manual(values = pal_path, name = "Pathogen") +
  coord_cartesian(ylim = c(0, 100)) +
  scale_y_continuous(breaks = seq(0, 100, 20), expand = c(0,0)) +
  scale_x_discrete(expand = expansion(add = 0.6)) +  # keep AMF labels spaced
  labs(title = "**Percent AMF structures colonisation by AM fungal community & Pathogen**",
       x = "AM fungal community", y = "Percent intersections") +
  theme_minimal(base_size = 15 * 1.61, base_family = "Times") +
  facet_theme +
  theme(legend.position = "bottom")
print(p_struct_amf)

## 10) Pathogen effect on AMF structures (post-inoc only)
cld_struct_path <- col_long %>%
  filter(Timepoint != "Before Pathogen") %>%
  group_by(Timepoint, Structure) %>%
  group_modify(~{
    pval <- t.test(Percent ~ Pathogen, data = .x)$p.value
    yp   <- max(.x$Percent) * 1.07
    tibble(Pathogen = levels(col$Pathogen), Signif = if(pval < 0.05) c("a","b") else c("a","a"), y_pos = yp)
  })
p_struct_path <- ggplot(filter(col_long, Timepoint != "Before Pathogen"),
                        aes(Pathogen, Percent, fill = Pathogen)) +
  geom_boxplot(width = 0.48, outlier.shape = NA, alpha = 0.82, colour = "grey30", linewidth = 1.2) +
  geom_jitter(aes(colour = Pathogen), position = position_jitter(width = 0.14),
              size = 1.5, alpha = 0.33) +
  geom_text(data = cld_struct_path, aes(label = Signif, y = y_pos), size = 5.2 * 1.61, family = "Times", fontface = "bold") +
  facet_grid(Structure ~ Timepoint, labeller = labeller(Timepoint = time_labels)) +
  scale_fill_manual(values = pal_path, name = "Pathogen") +
  scale_colour_manual(values = pal_path, name = "Pathogen") +
  coord_cartesian(ylim = c(0, 100)) +
  scale_y_continuous(breaks = seq(0, 100, 20), expand = c(0,0)) +
  labs(title = "**Percent AMF structures colonisation by Pathogen presence**",
       x = "Pathogen", y = "Percent intersections") +
  theme_minimal(base_size = 15 * 1.61, base_family = "Times") +
  facet_theme +
  theme(legend.position = "bottom")
print(p_struct_path)

## 11) Pathogen effect on TOTAL AMF (post-inoc only)
cld_total_path <- col %>%
  filter(Timepoint != "Before Pathogen") %>%
  group_by(Timepoint) %>%
  group_modify(~{
    pval <- t.test(pct_total_amf ~ Pathogen, data = .x)$p.value
    yp   <- max(.x$pct_total_amf) * 1.07
    tibble(Pathogen = levels(col$Pathogen), Signif = if(pval < 0.05) c("a","b") else c("a","a"), y_pos = yp)
  }) %>% ungroup()
p_total_path <- ggplot(filter(col, Timepoint != "Before Pathogen"),
                       aes(Pathogen, pct_total_amf, fill = Pathogen)) +
  geom_boxplot(width = 0.48, outlier.shape = NA, alpha = 0.82, colour = "grey30", linewidth = 1.2) +
  geom_jitter(aes(colour = Pathogen), position = position_jitter(width = 0.14),
              size = 1.5, alpha = 0.33) +
  geom_text(data = cld_total_path, aes(label = Signif, y = y_pos), size = 5.2 * 1.61, family = "Times", fontface = "bold") +
  facet_wrap(~ Timepoint, nrow = 1, labeller = labeller(Timepoint = time_labels)) +
  scale_fill_manual(values = pal_path, name = "Pathogen") +
  scale_colour_manual(values = pal_path, name = "Pathogen") +
  coord_cartesian(ylim = c(0, 100)) +
  scale_y_continuous(breaks = seq(0, 100, 20), expand = c(0,0)) +
  labs(title = "**Percent Total AMF colonisation by Pathogen presence**",
       x = "Pathogen", y = "Percent total AMF") +
  theme_minimal(base_size = 15 * 1.61, base_family = "Times") +
  facet_theme +
  theme(legend.position = "bottom")
print(p_total_path)

## 12) AM fungal community × Pathogen interaction (WITH baseline facet)
cld_inter_all <- col %>%
  group_by(Timepoint) %>%
  group_modify(~{
    df  <- .x
    mod <- aov(pct_total_amf ~ interaction(AMF, Pathogen), data = df)
    g   <- glht(mod, linfct = mcp(`interaction(AMF, Pathogen)` = "Tukey"))
    cl  <- cld(g, adjust = "tukey", type = "response")
    letters <- cl$mcletters$Letters
    tibble(
      AMF      = sub("\\..*$","", names(letters)),
      Pathogen = sub("^.*\\.","", names(letters)),
      Signif   = unname(letters),
      y_pos    = max(df$pct_total_amf, na.rm = TRUE) * 1.07
    )
  }) %>% ungroup()

p_interaction_all <- ggplot(col,
                            aes(AMF, pct_total_amf, fill = Pathogen)) +
  geom_boxplot(width = 0.48, outlier.shape = NA, alpha = 0.82, colour = "grey30", linewidth = 1.2,
               position = position_dodge(0.8)) +
  geom_jitter(aes(colour = Pathogen),
              position = position_jitterdodge(0.14, 0.8),
              size = 1.5, alpha = 0.33) +
  geom_text(data = cld_inter_all, aes(label = Signif, y = y_pos, colour = Pathogen),
            size = 5.2 * 1.61, position = position_dodge(0.8),
            family = "Times", fontface = "bold") +
  facet_wrap(~ Timepoint, nrow = 1, labeller = labeller(Timepoint = time_labels)) +
  scale_fill_manual(name = "Pathogen", values = pal_path) +
  scale_colour_manual(name = "Pathogen", values = pal_path) +
  coord_cartesian(ylim = c(0, 100)) +
  scale_y_continuous(breaks = seq(0, 100, 20), expand = c(0,0)) +
  scale_x_discrete(expand = expansion(add = 0.6)) +   # spacing for AMF labels
  labs(title = "**Interaction: Percent Total AMF colonisation by AM fungal community & Pathogen**",
       x = "AM fungal community", y = "Percent total AMF") +
  theme_minimal(base_size = 15 * 1.61, base_family = "Times") +
  facet_theme +
  theme(legend.position = "bottom")
print(p_interaction_all)

## 13) AM fungal community effect on TOTAL AMF (all timepoints)
cld_total_amf <- col %>%
  group_by(Timepoint) %>%
  group_modify(~{
    pval <- t.test(pct_total_amf ~ AMF, data = .x)$p.value
    yp   <- max(.x$pct_total_amf, na.rm = TRUE) * 1.07
    tibble(
      AMF      = factor(c("AM fungal community I","AM fungal community II"),
                        levels = c("AM fungal community I","AM fungal community II")),
      Signif   = if(pval < 0.05) c("a","b") else c("a","a"),
      y_pos    = yp
    )
  }) %>% ungroup()

p_total_amf_amf <- ggplot(col, aes(AMF, pct_total_amf, fill = AMF)) +
  geom_boxplot(width = 0.48, outlier.shape = NA, alpha = 0.82, colour = "grey30", linewidth = 1.2,
               position = position_dodge(0.8)) +
  geom_jitter(aes(colour = AMF), position = position_jitterdodge(0.14, 0.8),
              size = 1.5, alpha = 0.33, show.legend = FALSE) +
  geom_text(data = cld_total_amf, aes(label = Signif, y = y_pos),
            size = 5.2 * 1.61, position = position_dodge(0.8), family = "Times", fontface = "bold") +
  facet_wrap(~ Timepoint, nrow = 1, labeller = labeller(Timepoint = time_labels)) +
  scale_fill_manual(values = pal_amf, name = "AM fungal community") +
  scale_colour_manual(values = pal_amf, name = "AM fungal community") +
  coord_cartesian(ylim = c(0, 100)) +
  scale_y_continuous(breaks = seq(0, 100, 20), expand = c(0,0)) +
  scale_x_discrete(expand = expansion(add = 0.6)) +   # spacing for AMF labels
  labs(title = "",
       x = "AM fungal community", y = "Percent total AMF") +
  theme_minimal(base_size = 15 * 1.61, base_family = "Times") +
  facet_theme +
  theme(legend.position = "bottom")
print(p_total_amf_amf)
