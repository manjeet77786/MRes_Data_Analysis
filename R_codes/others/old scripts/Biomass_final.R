###############################################################################
# Biomass — Tables & Figures 
###############################################################################

## 0) Libraries & Type III Contrasts -----------------------------------------
suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggtext)
  library(multcomp)
  library(ggpubr)
  library(car)
  library(rstatix)
  library(broom)
  library(knitr)
  library(scales)
  library(extrafont)
  library(emmeans)
})

# Correct contrasts for Type-III BEFORE fitting any models
options(contrasts = c("contr.sum", "contr.poly"))

# Helper for stat_summary (keeps your plot look identical)
mean_se <- function(x) {
  m <- mean(x, na.rm = TRUE)
  s <- sd(x, na.rm = TRUE)
  n <- sum(is.finite(x))
  data.frame(y = m, ymin = m - s/sqrt(n), ymax = m + s/sqrt(n))
}

## Constants for safe label placement
CAP   <- 1.30  # panel cap = 130% of data max
LABEL <- 0.83  # letters at 83% of cap (~8% above data max)

## 1) Read & preprocess data -------------------------------------------------
bio <- read_excel("~/R_MRes/data/Biomass data.xlsx") %>%
  rename(
    Pathogen = Macrophomina,
    Root      = `Root (g)`,
    Leaf      = `Leaf (g)`,
    Shoot     = `Shoot (g)`,
    Panicle   = `Panicle (g)`
  ) %>%
  filter(Timepoint %in% c("1 week after","2 week after")) %>%
  mutate(
    Pathogen  = factor(Pathogen, levels = c("Absent","Present")),
    AMF       = factor(AMF,
                       levels = c("No AMF","AM_1","AM_2"),
                       labels = c("No AM Fungi","AM fungal community I","AM fungal community II")),
    Timepoint = factor(Timepoint, levels = c("1 week after","2 week after")),
    total     = Root + Leaf + Shoot + Panicle,
    RSratio   = Root / Shoot
  )

# Aesthetic/plotting parameters
y_max     <- max(bio$total, na.rm = TRUE) * CAP
tp_labels <- c(
  "1 week after" = "1 week post-inoculation",
  "2 week after" = "2 weeks post-inoculation"
)
fill_pal   <- c(Absent = "#2C3E50", Present = "#E74C3C")
shape_vals <- c(Absent = 21, Present = 22)

## 2) ANOVA & Diagnostics ----------------------------------------------------
mod_full    <- lm(total ~ AMF * Pathogen * Timepoint, data = bio)
shapiro_res <- stats::shapiro.test(residuals(mod_full))
levene_res  <- car::leveneTest(total ~ AMF * Pathogen * Timepoint, data = bio)
anova3      <- car::Anova(mod_full, type = 3)

## 3) Print ANOVA table for total biomass ------------------------------------
cat("\nTable: Three-way Type-III ANOVA (total biomass)\n")
anova3 %>%
  broom::tidy() %>%
  filter(term %in% c('AMF','Pathogen','Timepoint','AMF:Pathogen','AMF:Timepoint','Pathogen:Timepoint','AMF:Pathogen:Timepoint')) %>%
  transmute(
    Effect    = term,
    Df        = df,
    `F value` = round(statistic,2),
    `Pr(>F)`  = signif(p.value,3)
  ) %>%
  kable(format = 'markdown') %>% print()

## 4) Biomass summary with Tukey CLDs ----------------------------------------
cld_all <- bio %>%
  group_by(Timepoint) %>%
  do({
    df <- .; df$G <- interaction(df$AMF, df$Pathogen, sep = " × ");
    m  <- aov(total ~ G, data = df)
    Ls <- tryCatch(cld(glht(m, linfct = mcp(G = "Tukey")), adjust = "tukey")$mcletters$Letters,
                   error = function(e) setNames(rep(NA, nlevels(df$G)), levels(df$G)))
    tibble(G = names(Ls), Signif = unname(Ls))
  }) %>%
  separate(G, into = c("AMF","Pathogen"), sep = " × ") %>%
  left_join(
    bio %>%
      group_by(Timepoint, AMF, Pathogen) %>%
      summarise(y_pos = max(total, na.rm = TRUE) * CAP * LABEL, .groups='drop'),
    by = c("Timepoint","AMF","Pathogen")
  )

cat("\nBiomass summary (mean ± SE + Tukey CLDs)\n")
bio %>%
  group_by(Timepoint, AMF, Pathogen) %>%
  summarise(n = n(), mean = mean(total), se = sd(total)/sqrt(n()), .groups='drop') %>%
  left_join(cld_all, by = c('Timepoint','AMF','Pathogen')) %>%
  mutate(mean_se = sprintf('%0.1f ± %0.1f%s', mean, se, ifelse(is.na(Signif), "", Signif))) %>%
  dplyr::select(Timepoint, AMF, Pathogen, n, mean_se) %>%
  kable(format='markdown') %>% print()

## 4b) emmeans: AMF comparisons within Pathogen × Timepoint (console output) --
cat("\n=== EMMEANS — AMF | Pathogen × Timepoint (total) ===\n")
emm_ctx <- emmeans(mod_full, ~ AMF | Pathogen * Timepoint)
print(emm_ctx)
cat("\nTukey-adjusted pairwise comparisons:\n")
print(pairs(emm_ctx, adjust = "tukey"))
cat("\nCLD within each Pathogen × Timepoint:\n")
suppressWarnings(print(cld(emm_ctx, Letters = letters, adjust = "tukey")))

## 5) Wide ANOVA table for all responses -------------------------------------
run_anova <- function(var) {
  fit <- lm(as.formula(paste(var, '~ AMF * Pathogen * Timepoint')), data = bio)
  tab <- car::Anova(fit, type = 3)
  broom::tidy(tab) %>%
    filter(term %in% c('AMF','Pathogen','Timepoint','AMF:Pathogen','AMF:Timepoint','Pathogen:Timepoint','AMF:Pathogen:Timepoint')) %>%
    transmute(
      Effect   = term,
      cell     = ifelse(p.value < 0.05,
                        sprintf('%.2f<br>**%s**', statistic, format.pval(p.value, digits = 3)),
                        sprintf('%.2f<br>%s', statistic, format.pval(p.value, digits = 3))),
      Variable = var
    )
}
cat("\nTable: Three-way Type-III ANOVA (all responses)\n")
bind_rows(lapply(c('total','Panicle','Root','Leaf','Shoot','RSratio'), run_anova)) %>%
  pivot_wider(names_from = Variable, values_from = cell) %>%
  kable(format='markdown', escape=FALSE,
        col.names=c('Effect','Total','Panicle','Root','Leaf','Shoot','R/S')) %>% print()

## 5b) emmeans for each response (console output) -----------------------------
for (resp in c('total','Panicle','Root','Leaf','Shoot','RSratio')) {
  cat(paste0("\n=== EMMEANS — ", resp, " : AMF | Pathogen × Timepoint ===\n"))
  fit <- lm(as.formula(paste(resp, '~ AMF * Pathogen * Timepoint')), data = bio)
  emm <- emmeans(fit, ~ AMF | Pathogen * Timepoint)
  print(emm)
  cat("\nTukey-adjusted pairwise comparisons:\n")
  print(pairs(emm, adjust = "tukey"))
  cat("\nCLD within each Pathogen × Timepoint:\n")
  suppressWarnings(print(cld(emm, Letters = letters, adjust = "tukey")))
}

## 6) Plots ------------------------------------------------
# (Kept identical in look & layout to your script)

# Main Total Biomass Panel
p_total <- ggplot(bio, aes(AMF, total, fill = Pathogen)) +
  geom_boxplot(width = 0.28, position = position_dodge(0.65), colour = 'black',
               outlier.shape = NA, alpha = 0.78, linewidth = 0.65) +
  geom_jitter(aes(shape = Pathogen),
              position = position_jitterdodge(jitter.width = 0.10, dodge.width = 0.65),
              size = 1.2 * 1.61, colour = 'black', alpha = 0.5, stroke = 0.2) +
  stat_summary(fun.data = mean_se, geom = 'errorbar', width = 0.10,
               position = position_dodge(0.65), size = 0.9 * 1.61, colour = "black") +
  stat_summary(fun = mean, geom = 'point', shape = 21, size = 2.2 * 1.61,
               fill = "white", stroke = 0.65, position = position_dodge(0.65)) +
  geom_text(data = cld_all, aes(AMF, y_pos, label = Signif, group = Pathogen),
            position = position_dodge2(width = 0.65, preserve = "single"),
            vjust = -0.2, size = 5.3 * 1.61, fontface = "bold", family = 'Times') +
  facet_wrap(~Timepoint, nrow = 1, labeller = labeller(Timepoint = tp_labels)) +
  scale_fill_manual(values = fill_pal, name = 'Pathogen',
                    guide = guide_legend(override.aes = list(alpha = 1, size = 2.5 * 1.61))) +
  scale_shape_manual(values = shape_vals, name = 'Pathogen') +
  scale_y_continuous(breaks = scales::pretty_breaks(6), limits = c(0, y_max), expand = c(0, 0)) +
  labs(title = '**Total biomass**',
       x = NULL, y = 'Total biomass (g)') +
  theme_pubr(base_size = 15 * 1.61, base_family = 'Times', border = TRUE) +
  theme(
    plot.title = element_markdown(size = 20 * 1.61, face = 'bold', family = 'Times'),
    axis.text  = element_text(size = 13.5 * 1.61, family = 'Times'),
    axis.title = element_text(size = 15 * 1.61, family = 'Times', margin = margin(r = 10)),
    strip.text = element_text(face = 'bold', size = 15 * 1.61, family = 'Times'),
    legend.position = 'bottom',
    legend.title = element_text(face = 'bold', family = 'Times', size = 13 * 1.61),
    legend.text = element_text(size = 12.5 * 1.61, family = 'Times'),
    panel.grid.major.y = element_line(colour = "#EEEEEE", linetype = "dotted"),
    panel.grid.major.x = element_blank()
  )
print(p_total)

# Organ-specific Panels
source_vars <- c('Root','Leaf','Shoot','Panicle')
for(org in source_vars) {
  df_o <- bio %>% pivot_longer(source_vars, names_to='Organ', values_to='Biomass') %>% filter(Organ==org)
  ycap <- max(df_o$Biomass, na.rm=TRUE) * CAP
  cld_o <- df_o %>%
    group_by(Timepoint) %>%
    do({
      d2 <- .; d2$G <- interaction(d2$AMF, d2$Pathogen, sep=' × ');
      m <- aov(Biomass~G, data=d2)
      Ls <- tryCatch(cld(glht(m, linfct=mcp(G='Tukey')), adjust='tukey')$mcletters$Letters,
                     error = function(e) setNames(rep(NA, nlevels(d2$G)), levels(d2$G)))
      tibble(G = names(Ls), Signif = unname(Ls))
    }) %>%
    separate(G, into=c('AMF','Pathogen'), sep=' × ') %>%
    left_join(
      df_o %>% group_by(Timepoint,AMF,Pathogen) %>%
        summarise(y_pos=max(Biomass, na.rm = TRUE)*CAP*LABEL, .groups='drop'),
      by=c('Timepoint','AMF','Pathogen'))
  
  p_org <- ggplot(df_o, aes(AMF, Biomass, fill=Pathogen)) +
    geom_boxplot(width=0.25, position=position_dodge(0.60), colour='black',
                 outlier.shape=NA, alpha=0.78, linewidth=0.6) +
    geom_jitter(aes(shape=Pathogen),
                position=position_jitterdodge(jitter.width=0.08, dodge.width=0.60),
                size=1.1 * 1.61, colour='black', alpha=0.5, stroke=0.2) +
    stat_summary(fun.data=mean_se, geom='errorbar', width=0.08,
                 position=position_dodge(0.60), size=0.8 * 1.61) +
    stat_summary(fun=mean, geom='point', shape=21, size=1.9 * 1.61, stroke=0.6,
                 fill="white", position=position_dodge(0.60)) +
    geom_text(data=cld_o, aes(AMF, y_pos, label=Signif, group = Pathogen),
              position=position_dodge2(width=0.60, preserve="single"),
              vjust=-0.2, size=4.4 * 1.61, fontface="bold", family='Times') +
    facet_wrap(~Timepoint, nrow=1, labeller=labeller(Timepoint=tp_labels)) +
    scale_fill_manual(values = fill_pal, name = "Pathogen") +
    scale_shape_manual(values = shape_vals, name = "Pathogen") +
    guides(
      fill  = guide_legend(override.aes = list(alpha = 1, shape = 22, size = 3 * 1.61)),
      shape = guide_legend(override.aes = list(size = 3 * 1.61))
    ) +
    scale_y_continuous(breaks=scales::pretty_breaks(6), limits=c(0, ycap), expand=c(0,0)) +
    labs(title=paste0('**', org,' biomass**'), x=NULL, y='Biomass (g)') +
    theme_pubr(base_size=15 * 1.61, base_family='Times', border=TRUE) +
    theme(
      plot.title = element_markdown(size=16 * 1.61, face='bold', family='Times'),
      strip.text = element_text(face='bold', size=13 * 1.61, family='Times'),
      axis.text  = element_text(size=12 * 1.61, family='Times'),
      legend.position = 'bottom',
      legend.title = element_text(face='bold', family='Times', size = 13 * 1.61),
      legend.text = element_text(size = 12.5 * 1.61, family = 'Times'),
      panel.grid.major.y = element_line(colour = "#EEEEEE", linetype = "dotted"),
      panel.grid.major.x = element_blank()
    )
  print(p_org)
}

# Root:Shoot Ratio Panel
ratio_df <- bio %>%
  select(AMF, Pathogen, Timepoint, Root, Shoot) %>%
  mutate(R_S = Root / Shoot) %>%
  filter(is.finite(R_S))

if(nrow(ratio_df)) {
  rc <- ratio_df %>% group_by(Timepoint) %>% do({
    d2 <- .; d2$G <- interaction(d2$AMF,d2$Pathogen,sep=' × ');
    m <- aov(R_S~G,data=d2)
    Ls <- tryCatch(cld(glht(m,linfct=mcp(G='Tukey')),adjust='tukey')$mcletters$Letters,
                   error=function(e)setNames(rep(NA,nlevels(d2$G)),levels(d2$G)))
    tibble(G=names(Ls), Signif=unname(Ls))
  }) %>%
    separate(G, into=c('AMF','Pathogen'), sep=' × ') %>%
    left_join(
      ratio_df %>% group_by(Timepoint,AMF,Pathogen) %>%
        summarise(y_pos=max(R_S, na.rm = TRUE)*CAP*LABEL,.groups='drop'),
      by=c('Timepoint','AMF','Pathogen'))
  
  r_max <- max(ratio_df$R_S, na.rm = TRUE)
  ycap_rs <- r_max * CAP
  
  p_rs <- ggplot(ratio_df, aes(AMF, R_S, fill=Pathogen)) +
    geom_boxplot(width=0.26, position=position_dodge(0.62), colour='black',
                 outlier.shape=NA, alpha=0.77, linewidth=0.6) +
    geom_jitter(aes(shape=Pathogen),
                position=position_jitterdodge(jitter.width=0.07, dodge.width=0.62),
                size=1.0 * 1.61, colour='black', alpha=0.5, stroke=0.2) +
    stat_summary(fun.data=mean_se, geom='errorbar', width=0.08,
                 position=position_dodge(0.62), size=0.8 * 1.61) +
    stat_summary(fun=mean, geom='point', shape=21, size=1.7 * 1.61, stroke=0.55,
                 fill="white", position=position_dodge(0.62)) +
    geom_text(data=rc, aes(AMF, y_pos, label=Signif, group = Pathogen),
              position=position_dodge2(width=0.62, preserve="single"),
              vjust=-0.2, size=4.4 * 1.61, fontface="bold", family='Times') +
    facet_wrap(~Timepoint, nrow=1, labeller=labeller(Timepoint=tp_labels)) +
    scale_fill_manual(values = fill_pal, name = "Pathogen") +
    scale_shape_manual(values = shape_vals, name = "Pathogen") +
    guides(
      fill  = guide_legend(override.aes = list(alpha = 1, shape = 22, size = 3 * 1.61)),
      shape = guide_legend(override.aes = list(size = 3 * 1.61))
    ) +
    scale_y_continuous(limits = c(0, ycap_rs), labels=label_number(accuracy=0.1), expand=c(0,0)) +
    labs(title='**Root:Shoot ratio**', x=NULL, y='Root:Shoot ratio') +
    theme_pubr(base_size=15 * 1.61, base_family='Times', border=TRUE) +
    theme(
      plot.title = element_markdown(size=16 * 1.61, face='bold', family='Times'),
      strip.text = element_text(face='bold', size=13 * 1.61, family='Times'),
      axis.text  = element_text(size=12 * 1.61, family='Times'),
      legend.position = 'bottom',
      legend.title = element_text(face='bold', family='Times', size = 13 * 1.61),
      legend.text = element_text(size = 12.5 * 1.61, family = 'Times'),
      panel.grid.major.y = element_line(colour = "#EEEEEE", linetype = "dotted"),
      panel.grid.major.x = element_blank()
    )
  print(p_rs)
}
