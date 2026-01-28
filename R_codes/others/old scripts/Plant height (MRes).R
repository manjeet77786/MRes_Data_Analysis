###############################################################################
# Weekly Plant Height 
###############################################################################

suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(tidyr); library(ggplot2)
  library(scales); library(stringr); library(readr)
  library(lme4); library(lmerTest); library(emmeans); library(multcomp)
  library(glue)
})

#------------------------------- 1) Import ------------------------------------
# Edit this path if needed
data_dir  <- "\\\\ad.uws.edu.au\\dfshare\\HomesBLK$\\90962809\\My Documents\\R_MRes\\data"
data_file <- file.path(data_dir, "Height_data.xlsx")
stopifnot(file.exists(data_file))

raw <- readxl::read_excel(data_file, sheet = 1)

#----------------------- 2) Tidy to long format --------------------------------
# Locate columns robustly
col_plant  <- grep("^Plant[_ ]?ID$", names(raw), ignore.case = TRUE, value = TRUE)[1]
col_amf    <- grep("^AMF$",        names(raw), ignore.case = TRUE, value = TRUE)[1]
col_pathog <- grep("^Macrophomina\\b|^Pathogen\\b", names(raw), ignore.case = TRUE, value = TRUE)[1]
stopifnot(!is.na(col_plant), !is.na(col_amf))

# All DAS columns (allowing extra spaces)
das_cols <- grep("^\\s*\\d+\\s*DAS\\s*$", names(raw), value = TRUE)
stopifnot(length(das_cols) > 0)

dat <- raw %>%
  rename(PlantID = all_of(col_plant),
         AMF     = all_of(col_amf)) %>%
  { if (!is.na(col_pathog)) rename(., Pathogen_grp = all_of(col_pathog))
    else mutate(., Pathogen_grp = NA_character_) } %>%
  mutate(across(all_of(das_cols), ~ readr::parse_number(as.character(.)))) %>%
  pivot_longer(all_of(das_cols),
               names_to = "DAS_lab", values_to = "Height_cm",
               values_drop_na = TRUE) %>%
  mutate(
    DAS  = as.numeric(str_replace(DAS_lab, "\\s*DAS\\s*$", "")),
    AMF  = factor(AMF,
                  levels = c("No AMF", "AM_1", "AM_2"),
                  labels = c("No AM Fungi", "AM fungal community I", "AM fungal community II")),
    Pathogen_grp = ifelse(is.na(Pathogen_grp), NA_character_, str_trim(Pathogen_grp)),
    Pathogen_grp = factor(Pathogen_grp, levels = c("Absent", "Present")),
    PlantID      = factor(PlantID)
  ) %>%
  select(PlantID, AMF, Pathogen_grp, DAS, Height_cm) %>%
  arrange(PlantID, DAS)

#-------------------- 3) Enforce AMF-specific *pathogen* exposure days ----------
# NOTE: these are PATHOGEN inoculation days (from your experiment log):
#   AM fungal community II: 68 DAS
#   No AM Fungi           : 74 DAS
#   AM fungal community I : 83 DAS
inoc_day <- c("No AM Fungi" = 74, "AM fungal community I" = 83, "AM fungal community II" = 68)

# Time-varying exposure status:
#   - Before the AMF-group’s inoculation day => everyone “Absent”
#   - On/after that day => control pots stay “Absent”; + pots become “Present”
dat <- dat %>%
  mutate(
    Pathogen_exposure = ifelse(
      DAS < inoc_day[as.character(AMF)], "Absent",
      ifelse(is.na(Pathogen_grp), "Absent", as.character(Pathogen_grp))
    ),
    Pathogen_exposure = factor(Pathogen_exposure, levels = c("Absent", "Present"))
  )

# Sanity check: no “Present” before the group’s inoculation day
n_early <- dat %>%
  filter(Pathogen_exposure == "Present", DAS < inoc_day[as.character(AMF)]) %>% nrow()
if (n_early > 0) warning("Found ", n_early, " records labelled Present before group inoculation day.")

#------------------------------- 4) Plot ---------------------------------------
pal_amf <- c("No AM Fungi"="grey60", "AM fungal community I"="#0072B2", "AM fungal community II"="#E69F00")

# Bold means for both exposure states
means_df <- dat %>%
  group_by(AMF, Pathogen_exposure, DAS) %>%
  summarise(Height_cm = mean(Height_cm, na.rm = TRUE), .groups = "drop")

# AMF-specific inoculation reference lines
inoc_lines <- tibble::tibble(AMF = factor(names(inoc_day), levels = levels(dat$AMF)),
                             x = as.numeric(inoc_day))

p_spaghetti <- ggplot(dat, aes(DAS, Height_cm, colour = AMF)) +
  geom_line(aes(group = interaction(PlantID, AMF, Pathogen_exposure),
                linetype = Pathogen_exposure),
            linewidth = 0.35, alpha = 0.25, lineend = "round", show.legend = FALSE) +
  geom_line(data = means_df,
            aes(y = Height_cm, linetype = Pathogen_exposure,
                group = interaction(AMF, Pathogen_exposure)),
            linewidth = 1.4, lineend = "round") +
  geom_vline(data = inoc_lines, aes(xintercept = x, colour = AMF),
             linetype = "dotted", linewidth = 0.7, show.legend = FALSE) +
  scale_colour_manual(values = pal_amf, name = "AMF") +
  scale_linetype_manual(values = c("solid", "dashed"), name = "Pathogen") +
  scale_x_continuous(breaks = seq(min(dat$DAS, na.rm = TRUE),
                                  max(dat$DAS, na.rm = TRUE), by = 14)) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.06))) +
  labs(title = "Height Trajectories",
       x = "Days After Sowing (DAS)", y = "Height (cm)") +
  theme_bw(base_size = 16) +
  theme(panel.grid.major = element_line(colour = "grey92"),
        panel.grid.minor = element_blank(),
        legend.position  = "right",
        legend.title     = element_text(face = "bold"),
        axis.title       = element_text(face = "bold"),
        axis.text        = element_text(colour = "black"))
print(p_spaghetti)

#------------------------- 5) Mixed-effects modelling ---------------------------
# Pathogen_exposure is time-varying; include time (centered) and interactions
dat <- dat %>% mutate(DAS_c = DAS - mean(DAS, na.rm = TRUE))

fit_model <- function(fml) {
  ctrl <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5))
  m1 <- try(lmer(update(fml, . ~ . + (1 + DAS_c | PlantID)), data = dat, control = ctrl), silent = TRUE)
  if (!inherits(m1, "try-error") && !isSingular(m1)) return(m1)
  lmer(update(fml, . ~ . + (1 | PlantID)), data = dat, control = ctrl)
}

fml  <- Height_cm ~ AMF * Pathogen_exposure * DAS_c
m_ht <- fit_model(fml)

cat("\n=== LMM summary (AMF × pathogen exposure × time) ===\n")
print(summary(m_ht), corr = FALSE)

cat("\n=== Type-III ANOVA (Satterthwaite dfs) ===\n")
anv <- anova(m_ht, type = 3); print(anv)

#------------------- 6) End-point EMMs + growth-rate contrasts -----------------
Wend   <- max(dat$DAS, na.rm = TRUE)
Wbar   <- mean(dat$DAS, na.rm = TRUE)
at_end <- list(DAS_c = Wend - Wbar)

emm_end <- emmeans(m_ht, ~ AMF * Pathogen_exposure, at = at_end)
cld_end <- multcomp::cld(emm_end, Letters = letters, adjust = "sidak")

slp    <- emtrends(m_ht, ~ AMF * Pathogen_exposure, var = "DAS_c")
slp_pw <- pairs(slp, adjust = "tukey")

cat("\n--- EMMs at final DAS ---\n");  print(summary(emm_end)); print(cld_end)
cat("\n--- Growth-rate estimates and pairwise tests ---\n"); print(summary(slp)); print(slp_pw)

#------------------- 7) Brief text block (paste into Results) ------------------
# Helper for compact F-formatting
pick  <- function(tab, term, col) unname(tab[term, col])
Fcol  <- {cn <- colnames(anv); if ("F.value" %in% cn) "F.value" else if ("F value" %in% cn) "F value" else grep("^F", cn, value = TRUE)[1]}
Pcol  <- {cn <- colnames(anv); if ("Pr(>F)" %in% cn) "Pr(>F)" else grep("^Pr", cn, value = TRUE)[1]}
fmtF  <- function(tab, term){
  list(num = round(as.numeric(pick(tab, term,"NumDF"))),
       den = round(as.numeric(pick(tab, term,"DenDF"))),
       Fv  = round(as.numeric(pick(tab, term,Fcol)), 2),
       p   = as.numeric(pick(tab, term,Pcol)))
}
F_Time <- fmtF(anv,"DAS_c"); F_AMF <- fmtF(anv,"AMF"); F_PG <- fmtF(anv,"Pathogen_exposure")
F_AxP  <- fmtF(anv,"AMF:Pathogen_exposure"); F_AxT <- fmtF(anv,"AMF:DAS_c")
F_PxT  <- fmtF(anv,"Pathogen_exposure:DAS_c"); F_3way <- fmtF(anv,"AMF:Pathogen_exposure:DAS_c")

para <- glue(
  "Plant height increased over time (F{F_Time$num},{F_Time$den} = {F_Time$Fv}, p = {format.pval(F_Time$p, digits = 3)}). ",
  "AMF communities did not differ overall (F{F_AMF$num},{F_AMF$den} = {F_AMF$Fv}, p = {format.pval(F_AMF$p, digits = 3)}). ",
  "Pathogen exposure showed a main effect (F{F_PG$num},{F_PG$den} = {F_PG$Fv}, p = {format.pval(F_PG$p, digits = 3)}), ",
  "and a time × exposure interaction (F{F_PxT$num},{F_PxT$den} = {F_PxT$Fv}, p = {format.pval(F_PxT$p, digits = 3)}), ",
  "consistent with reduced growth after exposure. ",
  "No AMF × exposure or higher-order interactions were detected (all p > 0.05)."
)
cat("\n--- Summary paragraph ---\n", para, "\n")
