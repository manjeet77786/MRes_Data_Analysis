###############################################################################
#  XRF Element Type III ANOVA Table

###############################################################################

## 0) Clear workspace & libraries ---------------------------------------------
rm(list = ls())

suppressPackageStartupMessages({
  library(readxl)       # read_excel()
  library(dplyr)        # data manipulation
  library(stringr)      # str_trim()
  library(tidyr)        # pivot_wider()
  library(ggplot2)      # plotting
  library(car)          # Anova(type = 3), leveneTest()
  library(emmeans)      # emmeans()
  library(multcomp)     # cld()
  library(rstatix)      # shapiro_test()
  library(broom)        # tidy()
  library(knitr)        # kable()
})

## 1) Read & preprocess raw data ----------------------------------------------
data_dir <- "//ad.uws.edu.au/dfshare/HomesBLK$/90962809/My Documents/R_MRes/data"
raw <- read_excel(file.path(data_dir, "XRF_data.xlsx")) %>%
  dplyr::rename(
    Pathogen  = Macrophomina,
    AM_fungi  = AMF,
    P_ppm     = `P   (ppm)`
  ) %>%
  dplyr::mutate(Timepoint = stringr::str_trim(Timepoint))

## 2) Filter & factorize -------------------------------------------------------
wanted <- c("Before Pathogen", "1 week after", "2 week after")
xf <- raw %>%
  dplyr::filter(Timepoint %in% wanted) %>%
  dplyr::mutate(
    AM_fungi  = factor(AM_fungi, levels = c("No AMF", "AM_1", "AM_2"),
                       labels = c("No AM fungi", "AM fungi I", "AM fungi II")),
    Pathogen  = factor(Pathogen,  levels = c("Absent", "Present")),
    Timepoint = factor(Timepoint, levels = wanted)
  )

## 3) Assumption checks for P_ppm (Part A) ------------------------------------
cat("\n==== Assumption Checks for P_ppm (RAW) ====\n")
mod_test <- aov(P_ppm ~ AM_fungi * Pathogen * Timepoint, data = xf)

# Shapiro–Wilk on residuals
shapiro_res <- shapiro.test(residuals(mod_test))
cat("Shapiro–Wilk (residuals) p =", signif(shapiro_res$p.value, 3), "\n")
if (shapiro_res$p.value < 0.05) cat("  >> Warning: Residuals may not be normal.\n")

# Levene’s test for homogeneity
levene_res <- car::leveneTest(P_ppm ~ AM_fungi * Pathogen * Timepoint, data = xf)
cat("Levene’s Test p =", signif(levene_res$`Pr(>F)`[1], 3), "\n")
if (levene_res$`Pr(>F)`[1] < 0.05) cat("  >> Warning: Variances may not be equal.\n")
cat("===========================================\n\n")

## 4) Helper for CLDs (multcomp::cld) -----------------------------------------
options(contrasts = c("contr.sum", "contr.poly"))
run_cld <- function(model, specs, labels) {
  em <- emmeans(model, specs)
  cl <- multcomp::cld(em, adjust = "tukey", Letters = letters)  # key fix
  as.data.frame(cl) %>%
    dplyr::rename(Signif = .group) %>%
    dplyr::mutate(!!!labels)
}

## 5) One-way ANOVA for baseline (Before Pathogen) -----------------------------
base_dat <- xf %>% dplyr::filter(Timepoint == "Before Pathogen")
mod0     <- lm(P_ppm ~ AM_fungi, data = base_dat)
cld0     <- run_cld(
  mod0,
  specs  = ~ AM_fungi,
  labels = list(Pathogen = "Absent", Timepoint = "Before Pathogen")
)

## 6) Two-way ANOVA for post-inoculation timepoints ----------------------------
post_lvls <- setdiff(levels(xf$Timepoint), "Before Pathogen")
cld_post  <- lapply(post_lvls, function(tp) {
  dd <- dplyr::filter(xf, Timepoint == tp)
  m  <- lm(P_ppm ~ AM_fungi * Pathogen, data = dd)
  run_cld(m, specs = ~ AM_fungi * Pathogen, labels = list(Timepoint = tp))
}) %>% dplyr::bind_rows()

## 7) Combine CLDs & label positions -------------------------------------------
cld_all <- dplyr::bind_rows(cld0, cld_post)

pos_df <- xf %>%
  dplyr::group_by(Timepoint, AM_fungi, Pathogen) %>%
  dplyr::summarise(y_pos = max(P_ppm, na.rm = TRUE) * 1.05, .groups = "drop")

cld_plot_df <- dplyr::left_join(cld_all, pos_df,
                                by = c("Timepoint", "AM_fungi", "Pathogen"))

## 8) Final facet plot (RAW P) -------------------------------------------------
max_y <- max(xf$P_ppm, na.rm = TRUE) * 1.05
set.seed(2025)

p <- ggplot(xf, aes(AM_fungi, P_ppm, fill = Pathogen)) +
  geom_boxplot(position = position_dodge(0.75),
               alpha = 0.7, outlier.shape = NA, colour = "grey30") +
  geom_jitter(aes(colour = Pathogen),
              position = position_jitterdodge(0.15, 0.75),
              size = 2, alpha = 0.8, show.legend = FALSE) +
  geom_text(data = cld_plot_df,
            aes(label = Signif, y = y_pos, colour = Pathogen),
            position = position_dodge(0.75),
            vjust = -0.5, size = 4, show.legend = FALSE) +
  facet_wrap(
    ~ factor(Timepoint, levels = c("Before Pathogen", "1 week after", "2 week after")),
    nrow = 1, scales = "fixed"
  ) +
  scale_y_continuous(
    limits = c(0, max_y),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_fill_manual(values = c(Absent = "#8DA0CB", Present = "#FC8D62")) +
  scale_colour_manual(values = c(Absent = "#8DA0CB", Present = "#FC8D62"),
                      guide = "none") +
  labs(
    title = "Foliar Phosphorus (ppm) by AM fungi Treatment & Pathogen Status",
    x = "AM fungi Treatment",
    y = expression("P ("*ppm*")")
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.background = element_rect(fill = "grey95", colour = NA),
    strip.background = element_rect(fill = "grey80", colour = NA),
    strip.text       = element_text(face = "bold"),
    axis.text.x      = element_text(angle = 45, hjust = 1),
    legend.position  = "top"
  )

print(p)

###############################################################################
# PART B — Type III ANOVA Table for All XRF Elements
# P_ppm is kept RAW even if it fails assumptions; other variables may be log1p
###############################################################################

## B1) Reformat and filter full XRF data ---------------------------------------
xrf <- raw %>%
  dplyr::rename(
    Si_pct = `Si  (%)`, Na_ppm = `Na  (ppm)`, Mg_ppm = `Mg  (ppm)`,
    Al_ppm = `Al  (ppm)`, K_ppm = `K    (ppm)`, Ca_ppm = `Ca  (ppm)`,
    Fe_ppm = `Fe  (ppm)`, Cl_ppm = `Cl   (ppm)`, Mn_ppm = `Mn (ppm)`,
    S_ppm  = `S   (ppm)`, Cu_ppm = `Cu (ppm)`, Zn_ppm = `Zn (ppm)`
  ) %>%
  # Safe drop of optional columns (won't error if missing)
  dplyr::select(-dplyr::any_of(c("Ag      (cps)", "SiO2 (% )"))) %>%
  dplyr::filter(Timepoint %in% c("1 week after", "2 week after")) %>%
  dplyr::mutate(
    AM_fungi  = factor(AM_fungi, levels = c("No AMF", "AM_1", "AM_2"),
                       labels = c("No AM fungi", "AM fungi I", "AM fungi II")),
    Pathogen  = factor(Pathogen, levels = c("Absent", "Present")),
    Timepoint = factor(Timepoint, levels = c("1 week after", "2 week after"),
                       labels = c("1 week", "2 weeks"))
  )

## B2) Define response variables -----------------------------------------------
responses <- c("Si_pct","Na_ppm","Mg_ppm","Al_ppm","P_ppm","K_ppm",
               "Ca_ppm","Fe_ppm","Cl_ppm","Mn_ppm","S_ppm","Cu_ppm","Zn_ppm")

labels <- c(
  Si_pct = "Si (%)",  Na_ppm = "Na (ppm)", Mg_ppm = "Mg (ppm)",
  Al_ppm = "Al (ppm)", P_ppm  = "P (ppm)",  K_ppm  = "K (ppm)",
  Ca_ppm = "Ca (ppm)", Fe_ppm = "Fe (ppm)", Cl_ppm = "Cl (ppm)",
  Mn_ppm = "Mn (ppm)", S_ppm  = "S (ppm)",  Cu_ppm = "Cu (ppm)",
  Zn_ppm = "Zn (ppm)"
)

## B3) Assumption checks + selective logging -----------------------------------
needs_log <- c()
for (v in responses) {
  form <- as.formula(paste(v, "~ AM_fungi * Pathogen * Timepoint"))
  m <- aov(form, data = xrf)
  res <- residuals(m)
  sw <- shapiro.test(res)
  lt <- car::leveneTest(form, data = xrf)
  if (sw$p.value < 0.05 || lt$`Pr(>F)`[1] < 0.05) {
    needs_log <- c(needs_log, v)
    xrf[[paste0("log_", v)]] <- log1p(xrf[[v]])
  }
}
## Keep P_ppm RAW no matter what
needs_log <- setdiff(needs_log, "P_ppm")

cat("Variables auto-logged (excluding P):\n")
print(needs_log)

## B4) Type III ANOVA helper ---------------------------------------------------
run_anova <- function(varname) {
  v_used <- if (varname %in% needs_log) paste0("log_", varname) else varname
  form <- as.formula(paste(v_used, "~ AM_fungi * Pathogen * Timepoint"))
  m <- aov(form, data = xrf)
  car::Anova(m, type = "III") %>%
    broom::tidy() %>%
    dplyr::filter(term != "Residuals") %>%
    dplyr::transmute(
      Effect = dplyr::case_when(
        term == "AM_fungi"                     ~ "AM fungi",
        term == "Pathogen"                     ~ "Pathogen",
        term == "Timepoint"                    ~ "Timepoint",
        term == "AM_fungi:Pathogen"            ~ "AM fungi × Pathogen",
        term == "AM_fungi:Timepoint"           ~ "AM fungi × Timepoint",
        term == "Pathogen:Timepoint"           ~ "Pathogen × Timepoint",
        term == "AM_fungi:Pathogen:Timepoint"  ~ "AM fungi × Pathogen × Timepoint",
        TRUE                                   ~ as.character(term)
      ),
      F        = round(statistic, 2),
      p        = p.value,
      Variable = varname
    )
}

## B5) Run all ANOVAs and format table -----------------------------------------
df_all <- dplyr::bind_rows(lapply(responses, run_anova))

df_wide <- df_all %>%
  dplyr::mutate(cell = ifelse(
    p < 0.05,
    paste0(F, "<br>**", format.pval(p, digits = 3), "**"),
    paste0(F, "<br>", format.pval(p, digits = 3))
  )) %>%
  dplyr::select(Effect, Variable, cell) %>%
  tidyr::pivot_wider(names_from = Variable, values_from = cell) %>%
  dplyr::arrange(factor(Effect, levels = unique(Effect)))

## Optional: mark which variables were logged (not including P) ----------------
pretty_names <- labels[responses]
logged_vars <- intersect(names(pretty_names), needs_log)
pretty_names[logged_vars] <- paste0(pretty_names[logged_vars], " (log)")

## B6) Print table and write CSV -----------------------------------------------
knitr::kable(
  df_wide,
  format    = "markdown",
  escape    = FALSE,
  col.names = c("Factor", pretty_names),
  caption   = "Three‐way Type III ANOVA Table (AM fungi × Pathogen × Timepoint)"
)

write.csv(
  df_wide,
  file.path(getwd(), "XRF_Element_TypeIII_ANOVA_Table.csv"),
  row.names = FALSE
)
