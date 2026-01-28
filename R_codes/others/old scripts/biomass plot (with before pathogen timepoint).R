###############################################################################
# Biomass — Tables & Figures (safe Tukey letters + legends on all panels)
# Includes "Before Pathogen" baseline in plots; avoids aliasing in ANOVA
# All text size increased by 61% (previously 40%, now +15% on top of that)
###############################################################################

## 0) Libraries & Type III Contrasts -----------------------------------------
suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggtext)
  library(multcomp)   # glht(), mcp(), cld()
  library(ggpubr)     # theme_pubr()
  library(car)        # Anova(), leveneTest()
  library(rstatix)    # shapiro_test()
  library(broom)      # tidy()
  library(knitr)      # kable()
  library(scales)     # pretty_breaks(), label_number()
  library(extrafont)  # optional Times font
})

# Use sum-to-zero contrasts for valid Type-III tests
options(contrasts = c("contr.sum", "contr.poly"))

# Helper for stat_summary (mean ± SE)
mean_se <- function(x) {
  x <- x[is.finite(x)]
  m  <- mean(x, na.rm = TRUE)
  se <- sd(x,  na.rm = TRUE) / sqrt(length(x))
  data.frame(y = m, ymin = m - se, ymax = m + se)
}

## Constants for safe label placement
CAP   <- 1.30  # panel cap = 130% of data max
LABEL <- 0.83  # letters at 83% of cap (safe headroom)

## 1) Read & preprocess data -------------------------------------------------
# Exact baseline label in your sheet:
tp0 <- "Before Pathogen"

# If you prefer your UNC path, replace with:
# bio_raw <- read_excel("\\\\ad.uws.edu.au\\dfshare\\HomesBLK$\\90962809\\My Documents\\R_MRes\\data\\Biomass data.xlsx")
bio_raw <- read_excel("~/R_MRes/data/Biomass data.xlsx")

# Trim header whitespace so "Macrophomina " -> "Macrophomina"
names(bio_raw) <- gsub("\\s+", " ", trimws(names(bio_raw)))

bio <- bio_raw %>%
  # Tidy column names used below
  rename(
    Pathogen  = Macrophomina,
    Root      = `Root (g)`,
    Leaf      = `Leaf (g)`,
    Shoot     = `Shoot (g)`,
    Panicle   = `Panicle (g)`
  ) %>%
  # Clean Timepoint strings (trim spaces)
  mutate(Timepoint = trimws(as.character(Timepoint))) %>%
  # Keep baseline + post-inoculation timepoints
  filter(Timepoint %in% c(tp0, "1 week after", "2 week after")) %>%
  # Ensure baseline is coded as Pathogen Absent
  mutate(
    Pathogen  = ifelse(Timepoint == tp0, "Absent", as.character(Pathogen)),
    Pathogen  = factor(Pathogen, levels = c("Absent","Present")),
    AMF       = factor(AMF,
                       levels = c("No AMF","AM_1","AM_2"),
                       labels = c("No AM Fungi","AM fungal community I","AM fungal community II")),
    # Order facets with baseline first
    Timepoint = factor(Timepoint, levels = c(tp0, "1 week after", "2 week after")),
    total     = Root + Leaf + Shoot + Panicle,
    RSratio   = Root / Shoot
  )

# Aesthetic/plotting parameters
y_max     <- max(bio$total, na.rm = TRUE) * CAP
tp_labels <- c(
  setNames("Before pathogen", tp0),
  "1 week after" = "1 week post-inoculation",
  "2 week after" = "2 weeks post-inoculation"
)
fill_pal   <- c(Absent = "#2C3E50", Present = "#E74C3C")
shape_vals <- c(Absent = 21, Present = 22)

## 2) ANOVA & Diagnostics (post-inoc only to avoid aliasing) ------------------
# Remove baseline for the full 3-way factorial ANOVA (baseline lacks Present)
bio_anova <- droplevels(dplyr::filter(bio, Timepoint != tp0))
stopifnot(nlevels(bio_anova$Pathogen) == 2)

mod_full    <- aov(total ~ AMF * Pathogen * Timepoint, data = bio_anova)
shapiro_res <- rstatix::shapiro_test(residuals(mod_full))
levene_res  <- car::leveneTest(total ~ AMF * Pathogen * Timepoint, data = bio_anova)
anova3      <- car::Anova(mod_full, type = "III")

## 3) Print ANOVA table for total biomass (post-inoculation only) ------------
cat("\nTable: Three-way Type-III ANOVA (total biomass, post-inoculation only)\n")
anova3 %>%
  broom::tidy() %>%
  dplyr::filter(term %in% c('AMF','Pathogen','Timepoint',
                            'AMF:Pathogen','AMF:Timepoint','Pathogen:Timepoint',
                            'AMF:Pathogen:Timepoint')) %>%
  dplyr::transmute(
    Effect    = term,
    Df        = df,
    `F value` = round(statistic,2),
    `Pr(>F)`  = signif(p.value,3)
  ) %>%
  knitr::kable(format = 'markdown') %>% print()

## 3b) Optional: Baseline one-way ANOVA by AMF --------------------------------
if (any(bio$Timepoint == tp0)) {
  mod_base   <- aov(total ~ AMF, data = dplyr::filter(bio, Timepoint == tp0))
  anova_base <- car::Anova(mod_base, type = "III")
  cat("\nTable: One-way Type-III ANOVA at baseline (Before Pathogen): total ~ AMF\n")
  anova_base %>%
    broom::tidy() %>%
    dplyr::transmute(
      Effect    = term,
      Df        = df,
      `F value` = round(statistic, 2),
      `Pr(>F)`  = signif(p.value, 3)
    ) %>%
    knitr::kable(format = 'markdown') %>% print()
}

## 4) Biomass summary with Tukey CLDs (per timepoint, includes baseline) ------
cld_all <- bio %>%
  dplyr::group_by(Timepoint) %>%
  dplyr::do({
    df <- .
    df$G <- interaction(df$AMF, df$Pathogen, sep = " × ")
    m  <- aov(total ~ G, data = df)
    Ls <- tryCatch(
      multcomp::cld(multcomp::glht(m, linfct = multcomp::mcp(G = "Tukey")),
                    adjust = "tukey")$mcletters$Letters,
      error = function(e) setNames(rep(NA, nlevels(df$G)), levels(df$G))
    )
    tibble::tibble(G = names(Ls), Signif = unname(Ls))
  }) %>%
  tidyr::separate(G, into = c("AMF","Pathogen"), sep = " × ") %>%
  dplyr::left_join(
    bio %>%
      dplyr::group_by(Timepoint, AMF, Pathogen) %>%
      dplyr::summarise(y_pos = max(total, na.rm = TRUE) * CAP * LABEL, .groups='drop'),
    by = c("Timepoint","AMF","Pathogen")
  )

cat("\nBiomass summary (mean ± SE + Tukey CLDs)\n")
bio %>%
  dplyr::group_by(Timepoint, AMF, Pathogen) %>%
  dplyr::summarise(n = n(), mean = mean(total), se = sd(total)/sqrt(n()), .groups='drop') %>%
  dplyr::left_join(cld_all, by = c('Timepoint','AMF','Pathogen')) %>%
  dplyr::mutate(mean_se = sprintf('%0.1f ± %0.1f%s', mean, se, ifelse(is.na(Signif), "", Signif))) %>%
  dplyr::select(Timepoint, AMF, Pathogen, n, mean_se) %>%
  knitr::kable(format='markdown') %>% print()

## 5) Wide ANOVA table for all responses (post-inoc only) ---------------------
run_anova <- function(var) {
  tab <- car::Anova(aov(as.formula(paste(var, '~ AMF * Pathogen * Timepoint')),
                        data = bio_anova),
                    type = 'III')
  broom::tidy(tab) %>%
    dplyr::filter(term %in% c('AMF','Pathogen','Timepoint',
                              'AMF:Pathogen','AMF:Timepoint','Pathogen:Timepoint',
                              'AMF:Pathogen:Timepoint')) %>%
    dplyr::transmute(
      Effect   = term,
      cell     = ifelse(p.value < 0.05,
                        sprintf('%.2f<br>**%s**', statistic, format.pval(p.value, digits = 3)),
                        sprintf('%.2f<br>%s', statistic, format.pval(p.value, digits = 3))),
      Variable = var
    )
}
cat("\nTable: Three-way Type-III ANOVA (post-inoc only) — all responses\n")
dplyr::bind_rows(lapply(c('total','Panicle','Root','Leaf','Shoot','RSratio'), run_anova)) %>%
  tidyr::pivot_wider(names_from = Variable, values_from = cell) %>%
  knitr::kable(format='markdown', escape=FALSE,
               col.names=c('Effect','Total','Panicle','Root','Leaf','Shoot','R/S')) %>% print()

## 6) Plots -------------------------------------------------------------------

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
for (org in source_vars) {
  df_o <- bio %>%
    tidyr::pivot_longer(source_vars, names_to='Organ', values_to='Biomass') %>%
    dplyr::filter(Organ == org)
  
  ycap <- max(df_o$Biomass, na.rm=TRUE) * CAP
  
  cld_o <- df_o %>%
    dplyr::group_by(Timepoint) %>%
    dplyr::do({
      d2 <- .
      d2$G <- interaction(d2$AMF, d2$Pathogen, sep=' × ')
      m <- aov(Biomass ~ G, data = d2)
      Ls <- tryCatch(
        multcomp::cld(multcomp::glht(m, linfct = multcomp::mcp(G = 'Tukey')), adjust='tukey')$mcletters$Letters,
        error = function(e) setNames(rep(NA, nlevels(d2$G)), levels(d2$G))
      )
      tibble::tibble(G = names(Ls), Signif = unname(Ls))
    }) %>%
    tidyr::separate(G, into=c('AMF','Pathogen'), sep=' × ') %>%
    dplyr::left_join(
      df_o %>% dplyr::group_by(Timepoint,AMF,Pathogen) %>%
        dplyr::summarise(y_pos = max(Biomass, na.rm = TRUE)*CAP*LABEL, .groups='drop'),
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
  dplyr::select(AMF, Pathogen, Timepoint, Root, Shoot) %>%
  dplyr::mutate(R_S = Root / Shoot) %>%
  dplyr::filter(is.finite(R_S))

if (nrow(ratio_df)) {
  rc <- ratio_df %>% dplyr::group_by(Timepoint) %>% dplyr::do({
    d2 <- .
    d2$G <- interaction(d2$AMF,d2$Pathogen,sep=' × ')
    m <- aov(R_S ~ G, data = d2)
    Ls <- tryCatch(
      multcomp::cld(multcomp::glht(m,linfct=multcomp::mcp(G='Tukey')),adjust='tukey')$mcletters$Letters,
      error=function(e) setNames(rep(NA,nlevels(d2$G)),levels(d2$G))
    )
    tibble::tibble(G=names(Ls), Signif=unname(Ls))
  }) %>%
    tidyr::separate(G, into=c('AMF','Pathogen'), sep=' × ') %>%
    dplyr::left_join(
      ratio_df %>% dplyr::group_by(Timepoint,AMF,Pathogen) %>%
        dplyr::summarise(y_pos = max(R_S, na.rm = TRUE)*CAP*LABEL, .groups='drop'),
      by=c('Timepoint','AMF','Pathogen'))
  
  r_max   <- max(ratio_df$R_S, na.rm = TRUE)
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

## 7) Quick checks (optional) -------------------------------------------------
cat("\nTimepoint counts:\n"); print(table(bio$Timepoint))
cat("\nShapiro–Wilk (residuals; post-inoc only):\n"); print(shapiro_res)
cat("\nLevene's test (homogeneity; post-inoc only):\n"); print(levene_res)
