###############################################################################
# AMF colonisation 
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
  library(tibble)
  library(stringr)
  library(rlang)
})
try(extrafont::loadfonts(device = "win", quiet = TRUE), silent = TRUE)
options(contrasts = c("contr.sum", "contr.poly"))

## 1) Import & Tidy Data -------------------------------------------------------
infile_opts <- c(
  "\\\\ad.uws.edu.au\\dfshare\\HomesBLK$\\90962809\\My Documents\\R_MRes\\data\\AMF colonisation.xlsx",
  "~/R_MRes/data/AMF colonisation.xlsx",
  "/mnt/data/AMF colonisation.xlsx"
)
infile <- infile_opts[file.exists(infile_opts)][1]
if (is.na(infile)) stop("Could not find 'AMF colonisation.xlsx'. Update 'infile_opts'.")

col <- read_excel(infile) %>%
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
                       labels = c("community I", "community II")),
    Pathogen  = factor(Macrophomina, levels = c("Absent", "Present")),
    Timepoint = factor(Timepoint, levels = c("Before Pathogen", "1 week after", "2 week after")),
    total_intersections = JustHypae + Arbuscule + Vesicle + ArbusculeVes + AMFAbsent,
    pct_hyphae    = (JustHypae + Arbuscule + Vesicle + ArbusculeVes) / total_intersections * 100,
    pct_arbuscule = (Arbuscule + ArbusculeVes) / total_intersections * 100,
    pct_vesicle   = (Vesicle + ArbusculeVes) / total_intersections * 100,
    pct_total_amf = (JustHypae + Arbuscule + Vesicle + ArbusculeVes) / total_intersections * 100
  )

## 2) Diagnostics --------------------------------------------------------------
mod_global <- lm(pct_total_amf ~ AMF * Pathogen * Timepoint, data = col)
par(mfrow = c(2, 2)); plot(mod_global, which = c(1, 2, 3, 5), id.n = 0); par(mfrow = c(1, 1))
cat("\n=== Shapiro-Wilk (residuals of global model) ===\n"); print(shapiro.test(residuals(mod_global)))
cat("\n=== Levene's test (pct_total_amf by AMF * Pathogen * Timepoint) ===\n")
print(leveneTest(pct_total_amf ~ AMF * Pathogen * Timepoint, data = col))

## 3) Type III ANOVA (post-inoculation only) ----------------------------------
col_post <- filter(col, Timepoint != "Before Pathogen")
anova3 <- Anova(lm(pct_total_amf ~ AMF * Pathogen * Timepoint, data = col_post), type = "III")
cat("\n=== Type III ANOVA (post-inoculation only) ===\n"); print(anova3)

## 4) Week Summaries (Tables) --------------------------------------------------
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

## 5) Tukey HSD for Week 1 (Table) --------------------------------------------
mod_wk1 <- lm(pct_total_amf ~ Pathogen * AMF, data = filter(col_post, Timepoint == "1 week after"))
cat("\n=== Tukey HSD for Week 1 (emmeans) ===\n")
print(emmeans(mod_wk1, ~ Pathogen | AMF) %>% pairs(adjust = "tukey"))

## 6) Structure Table (for each Structure and Timepoint) -----------------------
structure_table <- col %>%
  pivot_longer(cols = c(pct_hyphae, pct_arbuscule, pct_vesicle),
               names_to = "Structure", values_to = "Percent") %>%
  mutate(Structure = dplyr::recode(Structure,
                                   "pct_hyphae"    = "Hyphae",
                                   "pct_arbuscule" = "Arbuscules",
                                   "pct_vesicle"   = "Vesicles",
                                   .default = Structure)) %>%
  group_by(Timepoint, Structure, AMF) %>%
  summarise(mean = round(mean(Percent, na.rm = TRUE), 1), .groups = "drop")
cat("\n=== Structure × Timepoint × AMF Table ===\n"); print(structure_table)

## 7) Interaction means (all timepoints) ---------------------------------------
interaction_table <- col %>%
  group_by(Timepoint, AMF, Pathogen) %>%
  summarise(mean_total = round(mean(pct_total_amf, na.rm = TRUE), 1), .groups = "drop")
cat("\n=== AMF × Pathogen interaction (all timepoints) ===\n"); print(interaction_table)

## 8) Palettes & facet theme ---------------------------------------------------
pal_amf  <- c("community I"  = "#0072B2",
              "community II" = "#E69F00")
pal_path <- c(Absent = "#B8E186", Present = "chocolate4")

time_labels <- c("Before Pathogen" = "Before pathogen inoculation",
                 "1 week after"    = "1 week post-inoculation",
                 "2 week after"    = "2 weeks post-inoculation")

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

## 9) Long data for structures + base plot -------------------------------------
col_long <- col %>%
  pivot_longer(cols = c(pct_hyphae, pct_arbuscule, pct_vesicle),
               names_to  = "Structure", values_to = "Percent") %>%
  mutate(Structure = dplyr::recode(Structure,
                                   "pct_hyphae"    = "Hyphae",
                                   "pct_arbuscule" = "Arbuscules",
                                   "pct_vesicle"   = "Vesicles",
                                   .default = Structure))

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
  }) %>% tidyr::separate(G, into = c("AMF","Pathogen"), sep = " × ")

# Base structured plot (your style)
p_struct_amf <- ggplot(col_long, aes(AMF, Percent, fill = Pathogen)) +
  geom_boxplot(width = 0.48, outlier.shape = NA, alpha = 0.82, colour = "grey30",
               linewidth = 1.2, position = position_dodge(0.8)) +
  geom_jitter(aes(colour = Pathogen),
              position = position_jitterdodge(jitter.width = 0.14, dodge.width = 0.8),
              size = 1.5, alpha = 0.33) +
  geom_text(data = cld_struct_amf_path,
            aes(y = y_pos, label = Signif, colour = Pathogen),
            position = position_dodge(0.8),
            size = 5.2 * 1.61, family = "Times", fontface = "bold", na.rm = TRUE) +
  facet_grid(Structure ~ Timepoint, labeller = labeller(Timepoint = time_labels)) +
  scale_fill_manual(values = pal_path, name = "Pathogen") +
  scale_colour_manual(values = pal_path, name = "Pathogen") +
  coord_cartesian(ylim = c(0, 100)) +
  scale_y_continuous(breaks = seq(0, 100, 20), expand = c(0,0)) +
  scale_x_discrete(expand = expansion(add = 0.6)) +
  labs(title = "",
       x = "community", y = "Percentage colonisation") +
  theme_minimal(base_size = 15 * 1.61, base_family = "Times") +
  facet_theme +
  theme(legend.position = "bottom")

## 10) Overlay exact AMF marginal means (±95% CI) — .env fix -------------------
emm_marg <- col_long %>%
  group_by(Timepoint, Structure) %>%
  group_modify(~{
    df <- droplevels(.x)
    form <- if (nlevels(df$Pathogen) >= 2) Percent ~ AMF + Pathogen else Percent ~ AMF
    m <- lm(form, data = df)
    ci <- as_tibble(confint(emmeans(m, ~ AMF)))
    tp <- unique(df$Timepoint); st <- unique(df$Structure)
    ci %>% transmute(Timepoint = .env$tp, Structure = .env$st,
                     AMF, mean = emmean, lower = lower.CL, upper = upper.CL)
  }) %>% ungroup()

p_struct_amf_over <- p_struct_amf +
  geom_pointrange(data = emm_marg,
                  aes(AMF, mean, ymin = lower, ymax = upper),
                  inherit.aes = FALSE, shape = 18, size = 0.7, stroke = 0.9, colour = "black")
print(p_struct_amf_over)

## 11) Other plots (unchanged) -------------------------------------------------
# Pathogen effect on structures (post-inoc only)
cld_struct_path <- col_long %>%
  filter(Timepoint != "Before Pathogen") %>%
  group_by(Timepoint, Structure) %>%
  group_modify(~{
    pval <- t.test(Percent ~ Pathogen, data = .x)$p.value
    yp   <- max(.x$Percent) * 1.07
    tibble(Pathogen = levels(col$Pathogen),
           Signif = if(pval < 0.05) c("a","b") else c("a","a"),
           y_pos = yp)
  })
p_struct_path <- ggplot(filter(col_long, Timepoint != "Before Pathogen"),
                        aes(Pathogen, Percent, fill = Pathogen)) +
  geom_boxplot(width = 0.48, outlier.shape = NA, alpha = 0.82, colour = "grey30", linewidth = 1.2) +
  geom_jitter(aes(colour = Pathogen), position = position_jitter(width = 0.14),
              size = 1.5, alpha = 0.33) +
  geom_text(data = cld_struct_path, aes(label = Signif, y = y_pos),
            size = 5.2 * 1.61, family = "Times", fontface = "bold") +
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

# Pathogen effect on total AMF (post-inoc only)
cld_total_path <- col %>%
  filter(Timepoint != "Before Pathogen") %>%
  group_by(Timepoint) %>%
  group_modify(~{
    pval <- t.test(pct_total_amf ~ Pathogen, data = .x)$p.value
    yp   <- max(.x$pct_total_amf) * 1.07
    tibble(Pathogen = levels(col$Pathogen),
           Signif = if(pval < 0.05) c("a","b") else c("a","a"),
           y_pos = yp)
  }) %>% ungroup()
p_total_path <- ggplot(filter(col, Timepoint != "Before Pathogen"),
                       aes(Pathogen, pct_total_amf, fill = Pathogen)) +
  geom_boxplot(width = 0.48, outlier.shape = NA, alpha = 0.82, colour = "grey30", linewidth = 1.2) +
  geom_jitter(aes(colour = Pathogen), position = position_jitter(width = 0.14),
              size = 1.5, alpha = 0.33) +
  geom_text(data = cld_total_path, aes(label = Signif, y = y_pos),
            size = 5.2 * 1.61, family = "Times", fontface = "bold") +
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

# AMF × Pathogen interaction (all timepoints, incl. baseline facet)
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
  scale_x_discrete(expand = expansion(add = 0.6)) +
  labs(title = "",
       x = "AM fungal community", y = "Percentage colonisation") +
  theme_minimal(base_size = 15 * 1.61, base_family = "Times") +
  facet_theme +
  theme(legend.position = "bottom")
print(p_interaction_all)

## 12) EXACT CROSS-CHECKS FOR YOUR THREE PARAGRAPHS ----------------------------

# Helper: EMMs of total AMF by AMF within each Timepoint (Pathogen averaged when present)
emm_total_by_tp <- col %>%
  group_by(Timepoint) %>%
  group_modify(~{
    df <- droplevels(.x)
    form <- if (nlevels(df$Pathogen) >= 2) pct_total_amf ~ AMF + Pathogen else pct_total_amf ~ AMF
    m <- lm(form, data = df)
    em <- as_tibble(emmeans(m, ~ AMF))
    # single AMF contrast p-value per timepoint (Tukey)
    ct <- as_tibble(summary(pairs(emmeans(m, ~ AMF), adjust = "tukey")))
    pval <- ct$p.value[1]
    tp <- unique(df$Timepoint)
    em %>% transmute(Timepoint = .env$tp, AMF, emmean, lower.CL, upper.CL, p_contrast = .env$pval)
  }) %>% ungroup()

cat("\n=== EMMs of total AMF by AMF within each Timepoint (with AMF contrast p) ===\n")
print(emm_total_by_tp %>%
        mutate(emmean = round(emmean, 1),
               lower.CL = round(lower.CL, 1),
               upper.CL = round(upper.CL, 1)),
      n = 30, digits = 4)

# ---- A) Temporal variation in total AMF colonisation -------------------------
claims_A <- tribble(
  ~Timepoint,        ~AMF,                       ~mean_claim, ~p_text,
  "Before Pathogen", "AM fungal community II",    70.6,        "P < 0.05",
  "Before Pathogen", "AM fungal community I",     51.0,        NA,
  "1 week after",    "AM fungal community II",    66.6,        "P < 0.001",
  "1 week after",    "AM fungal community I",     42.8,        NA,
  "2 week after",    "AM fungal community I",     46.2,        "P = 0.93",
  "2 week after",    "AM fungal community II",    46.9,        NA
)

chk_A <- emm_total_by_tp %>%
  select(Timepoint, AMF, emmean, p_contrast) %>%
  mutate(mean_round1 = round(emmean, 1)) %>%
  right_join(claims_A, by = c("Timepoint","AMF")) %>%
  mutate(match_exact = !is.na(mean_claim) & (mean_round1 == mean_claim),
         diff = round(mean_round1 - mean_claim, 2))
cat("\n=== CHECK A: Temporal variation in total AMF colonisation ===\n")
print(chk_A, n = 30, digits = 4)

# ---- B) The Impact of M. phaseolina on AM fungal colonisation ----------------
a3_df <- as.data.frame(anova3); a3_df$Term <- rownames(a3_df); rownames(a3_df) <- NULL
cat("\n=== CHECK B1: Type III ANOVA terms actually obtained (post-inoc) ===\n")
print(a3_df %>% select(Term, `F value`, `Pr(>F)`), row.names = FALSE)

# Claimed ANOVA numbers (edit here if your paragraph changes)
claim_pathogen_main <- list(F = 15.84, p = 0.000232)
claim_interaction   <- list(F = 22.99, p = 1.617e-05)

got_pathogen <- a3_df %>% filter(Term == "Pathogen") %>% slice(1)
got_interact <- a3_df %>% filter(Term == "AMF:Pathogen") %>% slice(1)

cat("\n=== CHECK B2: Compare claimed vs actual ANOVA numbers ===\n")
cat(sprintf("Claim (Pathogen main): F=%.2f, p=%.6f  |  Got: F=%.4f, p=%.6f\n",
            claim_pathogen_main$F, claim_pathogen_main$p, got_pathogen$`F value`, got_pathogen$`Pr(>F)`))
cat(sprintf("Claim (AMF×Pathogen): F=%.2f, p=%.6f  |  Got: F=%.4f, p=%.6f\n",
            claim_interaction$F, claim_interaction$p, got_interact$`F value`, got_interact$`Pr(>F)`))

# Week-specific within-AMF pathogen contrasts & % changes
wk_contr <- function(tp) {
  m <- lm(pct_total_amf ~ AMF * Pathogen, data = filter(col, Timepoint == tp))
  pairs(emmeans(m, ~ Pathogen | AMF), adjust = "tukey") %>% broom::tidy() %>%
    transmute(AMF, Timepoint = tp, estimate, std.error, df, statistic, p.value)
}
wk1_con <- wk_contr("1 week after"); wk2_con <- wk_contr("2 week after")

wk1_tab <- wk_summary(filter(col, Timepoint == "1 week after")) %>%
  left_join(wk1_con, by = "AMF") %>% mutate(direction = ifelse(percent_change>0,"decline","rise"))
wk2_tab <- wk_summary(filter(col, Timepoint == "2 week after")) %>%
  left_join(wk2_con, by = "AMF") %>% mutate(direction = ifelse(percent_change>0,"decline","rise"))

cat("\n=== CHECK B3: Week 1 pathogen effects within AMF (means, %% change, Tukey p) ===\n")
print(wk1_tab %>% transmute(
  AMF,
  pathogen_free       = round(pathogen_free, 1),
  pathogen_inoculated = round(pathogen_inoculated, 1),
  percent_change, direction, p_wk1 = signif(p.value, 3)
), row.names = FALSE)

cat("\n=== CHECK B4: Week 2 pathogen effects within AMF (means, %% change, Tukey p) ===\n")
print(wk2_tab %>% transmute(
  AMF,
  pathogen_free       = round(pathogen_free, 1),
  pathogen_inoculated = round(pathogen_inoculated, 1),
  percent_change, direction, p_wk2 = signif(p.value, 3)
), row.names = FALSE)

# ---- C) Temporal variation in AM fungal structures ---------------------------
pv_struct <- col_long %>%
  group_by(Timepoint, Structure) %>%
  group_modify(~{
    df <- droplevels(.x)
    form <- if (nlevels(df$Pathogen) >= 2) Percent ~ AMF + Pathogen else Percent ~ AMF
    m <- lm(form, data = df)
    as_tibble(contrast(emmeans(m, ~ AMF), method = "revpairwise", adjust = "tukey"))
  }) %>%
  ungroup() %>%
  mutate(contrast = paste(Timepoint, Structure, contrast, sep = " | ")) %>%
  select(contrast, estimate, SE, df, t.ratio, p.value)

cat("\n=== CHECK C1: AMF II – AMF I per structure × timepoint (Tukey p) ===\n")
print(pv_struct, n = 30, digits = 6)

structure_means <- col %>%
  pivot_longer(c(pct_hyphae, pct_arbuscule, pct_vesicle),
               names_to = "Structure", values_to = "Percent") %>%
  mutate(Structure = dplyr::recode(Structure,
                                   "pct_hyphae"    = "Hyphae",
                                   "pct_arbuscule" = "Arbuscules",
                                   "pct_vesicle"   = "Vesicles",
                                   .default = Structure)) %>%
  group_by(Timepoint, AMF, Structure) %>%
  summarise(mean = round(mean(Percent, na.rm = TRUE), 1), .groups = "drop") %>%
  arrange(Timepoint, Structure, AMF)

cat("\n=== CHECK C2: Means per structure × timepoint × AMF (1 d.p.) ===\n")
print(structure_means, n = 30)

claims_C <- tribble(
  ~Timepoint,        ~Structure,   ~I_mean, ~II_mean, ~p_text,
  "Before Pathogen", "Hyphae",      51.0,    70.6,     "P = 0.029",
  "Before Pathogen", "Arbuscules",  26.8,    32.7,     "P = 0.552",
  "Before Pathogen", "Vesicles",    30.8,    42.7,     "P = 0.135",
  "1 week after",    "Hyphae",      42.9,    66.6,     "P < 0.001",
  "1 week after",    "Arbuscules",  21.0,    29.9,     "P = 0.063",
  "1 week after",    "Vesicles",    23.2,    36.6,     "P = 0.014",
  "2 week after",    "Hyphae",      46.2,    46.9,     "P = 0.93",
  "2 week after",    "Arbuscules",  26.9,    12.5,     "P = 0.010",
  "2 week after",    "Vesicles",    19.3,    18.0,     "P = 0.77"
)

means_wide <- structure_means %>% pivot_wider(names_from = AMF, values_from = mean)
chk_C <- means_wide %>%
  left_join(claims_C, by = c("Timepoint","Structure"), multiple = "all") %>%
  mutate(
    diff_I  = `AM fungal community I`  - I_mean,
    diff_II = `AM fungal community II` - II_mean
  )

cat("\n=== CHECK C3: Differences between claimed and computed means (should be 0) ===\n")
print(chk_C %>% select(Timepoint, Structure, diff_I, diff_II), n = 30, digits = 3)

###############################################################################
# End
###############################################################################
