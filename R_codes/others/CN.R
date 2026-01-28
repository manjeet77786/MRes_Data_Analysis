###############################################################################
# Foliar C, N & C:N Ratio — FINAL (Carbon y-axis 46–52, tick = 1)
###############################################################################
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(ggtext)
  library(car); library(multcomp); library(scales); library(broom)
  library(effectsize); library(emmeans); library(rstatix); library(ggpubr)
})
options(contrasts = c("contr.sum","contr.poly")); set.seed(123)

## Hardcoded data (verbatim from CN-analysis.xlsx)
cn_csv <- "
Plant_ID,AMF,Timepoint,Macrophomina,N_pct,C_pct
1,No AMF,Before Pathogen,Absent,3.1342,49.3687
2,No AMF,Before Pathogen,Absent,3.4876,49.6079
3,No AMF,Before Pathogen,Absent,3.6625,49.604
4,No AMF,1 week after,Absent,2.1035,49.203
5,No AMF,2 week after,Absent,2.0809,47.6679
6,No AMF,1 week after,Absent,2.0276,48.7524
7,No AMF,1 week after,Absent,2.2192,48.9572
8,No AMF,1 week after,Absent,2.5005,49.334
9,No AMF,1 week after,Absent,2.091,48.8087
10,No AMF,2 week after,Absent,1.929,47.8047
11,No AMF,2 week after,Absent,1.9399,47.7382
12,No AMF,1 week after,Absent,2.1461,48.708
13,No AMF,1 week after,Absent,2.4228,48.9927
14,No AMF,1 week after,Absent,2.5875,49.361
15,No AMF,2 week after,Absent,2.0824,48.1946
16,No AMF,1 week after,Absent,2.5759,48.631
17,No AMF,1 week after,Absent,2.3308,49.4883
18,AM_1,Before Pathogen,Absent,3.4506,48.4925
19,AM_1,Before Pathogen,Absent,3.2335,48.922
20,AM_1,Before Pathogen,Absent,3.3047,48.3722
21,AM_1,1 week after,Absent,2.4733,47.4599
22,AM_1,1 week after,Absent,2.8382,47.7675
23,AM_1,1 week after,Absent,1.9634,47.965
24,AM_1,1 week after,Absent,2.4375,47.5848
25,AM_1,1 week after,Absent,2.4053,46.3979
26,AM_1,2 week after,Absent,2.5994,48.3231
27,AM_1,1 week after,Absent,2.4706,49.5584
28,AM_1,1 week after,Absent,2.8594,47.8243
29,AM_1,1 week after,Absent,3.4901,47.8686
30,AM_1,2 week after,Absent,2.5572,49.1559
31,AM_1,1 week after,Absent,2.4249,46.8482
32,AM_1,2 week after,Absent,2.4666,48.6917
33,AM_1,1 week after,Absent,1.9234,47.2577
34,AM_1,2 week after,Absent,2.1769,48.7463
35,AM_2,Before Pathogen,Absent,2.6518,48.4199
36,AM_2,Before Pathogen,Absent,2.9264,48.3279
37,AM_2,Before Pathogen,Absent,3.0817,49.3085
38,AM_2,1 week after,Absent,1.9996,49.4165
39,AM_2,1 week after,Absent,2.9308,48.7258
40,AM_2,1 week after,Absent,1.9995,47.6398
41,AM_2,1 week after,Absent,2.6022,48.7463
42,AM_2,1 week after,Absent,2.4326,49.1366
43,AM_2,2 week after,Absent,1.9269,47.9274
44,AM_2,1 week after,Absent,2.3754,48.1267
45,AM_2,2 week after,Absent,1.8446,48.5846
46,AM_2,1 week after,Absent,3.2445,48.9279
47,AM_2,1 week after,Absent,2.0418,48.8691
48,AM_2,2 week after,Absent,2.2348,49.3178
49,AM_2,1 week after,Absent,2.5189,48.1741
50,AM_2,1 week after,Absent,2.0339,47.2455
51,AM_2,2 week after,Absent,1.7815,48.634
52,No AMF,Before Pathogen,Absent,3.4261,49.8279
53,No AMF,Before Pathogen,Absent,3.41,49.6871
54,No AMF,Before Pathogen,Absent,3.7632,49.6286
55,No AMF,2 week after,Present,1.5412,47.925
56,No AMF,1 week after,Present,2.9149,48.3043
57,No AMF,1 week after,Present,2.1047,48.3602
58,No AMF,2 week after,Present,2.0045,48.8741
59,No AMF,1 week after,Present,2.0761,48.1596
60,No AMF,2 week after,Present,2.1495,49.0013
61,No AMF,1 week after,Present,2.0636,48.9895
62,No AMF,1 week after,Present,2.5889,47.7087
63,No AMF,1 week after,Present,1.9963,48.2034
64,No AMF,1 week after,Present,1.7337,47.5564
65,No AMF,1 week after,Present,2.1839,49.0914
66,No AMF,2 week after,Present,1.7519,48.8691
67,No AMF,1 week after,Present,2.3865,48.1875
68,No AMF,1 week after,Present,2.248,48.5309
69,AM_1,Before Pathogen,Absent,3.1618,47.8827
70,AM_1,Before Pathogen,Absent,3.1242,48.5257
71,AM_1,Before Pathogen,Absent,3.678,48.3036
72,AM_1,2 week after,Present,2.0015,48.7066
73,AM_1,1 week after,Present,2.7788,48.691
74,AM_1,1 week after,Present,2.7672,49.388
75,AM_1,1 week after,Present,2.0338,48.6827
76,AM_1,2 week after,Present,2.1488,49.1585
77,AM_1,1 week after,Present,2.8873,49.007
78,AM_1,2 week after,Present,1.5371,47.7699
79,AM_1,1 week after,Present,2.5159,48.0032
80,AM_1,1 week after,Present,3.3255,50.2626
81,AM_1,2 week after,Present,2.4642,48.5433
82,AM_1,1 week after,Present,2.227,48.2765
83,AM_1,1 week after,Present,1.7934,48.4296
84,AM_1,1 week after,Present,1.4908,48.8867
85,AM_1,1 week after,Present,3.1477,49.3031
86,AM_2,Before Pathogen,Absent,2.832,48.09
87,AM_2,Before Pathogen,Absent,2.3734,49.7503
88,AM_2,Before Pathogen,Absent,3.5738,49.6001
89,AM_2,1 week after,Present,1.657,48.3191
90,AM_2,2 week after,Present,1.9904,48.372
91,AM_2,2 week after,Present,1.948,48.0077
92,AM_2,1 week after,Present,1.6992,47.5316
93,AM_2,2 week after,Present,2.2969,48.5905
94,AM_2,1 week after,Present,2.2907,48.5594
95,AM_2,1 week after,Present,2.0027,47.6929
96,AM_2,1 week after,Present,2.2312,48.5885
97,AM_2,1 week after,Present,3.104,49.0136
98,AM_2,2 week after,Present,1.9554,48.595
99,AM_2,1 week after,Present,1.3661,48.6861
100,AM_2,1 week after,Present,1.9227,47.254
101,AM_2,1 week after,Present,2.3328,47.9556
102,AM_2,1 week after,Present,1.6289,48.1331
"

cn <- read.csv(text = cn_csv, check.names = FALSE) %>%
  mutate(
    Treatment = factor(AMF, levels = c("No AMF","AM_1","AM_2"),
                       labels = c("No AM Fungi","Community I","Community II")),
    Pathogen  = factor(Macrophomina, levels = c("Absent","Present")),
    Timepoint = factor(Timepoint, levels = c("Before Pathogen","1 week after","2 week after"),
                       labels = c("Before pathogen inoculation","1 week post-inoculation","2 weeks post-inoculation")),
    N_pct = as.numeric(N_pct), C_pct = as.numeric(C_pct), CN_ratio = C_pct / N_pct
  )

## Updated FillGroup mapping (simplified like the P_ppm plot)
cn <- cn %>% mutate(
  FillGroup = ifelse(Timepoint == "Before pathogen inoculation", "Baseline", as.character(Pathogen))
)

## Updated colors to match the phosphorus plot
fills <- c(Baseline = "#BDBDBD", Absent = "#bdd373" , Present = "chocolate4")

## Font sizes to match phosphorus plot
BASE       <- 14 * 1.61
AXIS_TEXT  <- 24
AXIS_TIT   <- 24
STRIP_TXT  <- 24
TITLE_SZ   <- 24
LEG_TIT    <- 24
LEG_TXT    <- 27

## Updated CLD helper to handle single-level factors
make_cld <- function(df) {
  # Check if we have variation in both Treatment and Pathogen
  n_treatments <- dplyr::n_distinct(df$Treatment)
  n_pathogens <- dplyr::n_distinct(df$Pathogen)
  
  if (n_treatments > 1 && n_pathogens > 1) {
    # Full factorial design
    df$G <- interaction(df$Treatment, df$Pathogen, sep=" × ")
    m <- aov(Y ~ G, data=df)
    Ls <- tryCatch(multcomp::cld(multcomp::glht(m, linfct = multcomp::mcp(G="Tukey")),
                                 adjust="tukey")$mcletters$Letters,
                   error=function(e) setNames(rep("a", nlevels(df$G)), levels(df$G)))
    tibble(Treatment=sub(" ×.*","",names(Ls)), Pathogen=sub(".* × ","",names(Ls)), Signif=unname(Ls))
  } else if (n_treatments > 1 && n_pathogens == 1) {
    # Only Treatment varies, Pathogen is constant
    m <- aov(Y ~ Treatment, data=df)
    Ls <- tryCatch(multcomp::cld(multcomp::glht(m, linfct = multcomp::mcp(Treatment="Tukey")),
                                 adjust="tukey")$mcletters$Letters,
                   error=function(e) setNames(rep("a", nlevels(df$Treatment)), levels(df$Treatment)))
    # Expand to include the constant Pathogen level
    tibble(Treatment = names(Ls), 
           Pathogen = unique(df$Pathogen), 
           Signif = unname(Ls))
  } else {
    # Not enough variation for statistical comparison
    expand.grid(Treatment = unique(df$Treatment), 
                Pathogen = unique(df$Pathogen),
                KEEP.OUT.ATTRS = FALSE) %>% 
      mutate(Signif = "a")
  }
}

## Panel builder with FIXED scales (single Y-axis across all facets)
make_panel <- function(df, var, title, ylab, y_limits=NULL, y_breaks=waiver()) {
  df2 <- df %>% mutate(Y_plot = .data[[var]], Y_model = .data[[var]])
  cld_df <- df2 %>%
    group_by(Timepoint) %>%
    group_modify(~ make_cld(.x %>% transmute(Treatment, Pathogen, Y = Y_model))) %>%
    ungroup()
  if (!is.null(y_limits)) {
    label_pos <- df2 %>% group_by(Timepoint) %>%
      summarise(y_pos = y_limits[1] + 0.94*(y_limits[2]-y_limits[1]), .groups="drop")
  } else {
    label_pos <- df2 %>% group_by(Timepoint) %>%
      summarise(y_pos = max(Y_plot, na.rm=TRUE)*1.20, .groups="drop")
  }
  cld_df <- cld_df %>% left_join(label_pos, by="Timepoint")
  mean_df <- df2 %>%
    group_by(Timepoint, Treatment, Pathogen, FillGroup) %>%
    summarise(mean_val = mean(Y_plot, na.rm=TRUE), .groups="drop")
  
  p <- ggplot(df2, aes(Treatment, Y_plot)) +
    geom_violin(aes(fill = FillGroup),
                position = position_dodge(0.75),
                trim = TRUE, scale = "width",
                alpha = 0.19, colour = "#33363D", width = 0.6) +
    geom_boxplot(aes(fill = FillGroup),
                 position = position_dodge(0.75),
                 width = 0.28, alpha = 0.85,
                 colour = "black", linewidth = 0.4, outlier.shape = NA) +
    geom_jitter(aes(fill = FillGroup),
                position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.75),
                shape = 21, size = 1.5, stroke = 0.2,
                colour = "black", alpha = 0.45) +
    geom_point(data = mean_df,
               aes(Treatment, mean_val, group = Pathogen, fill = FillGroup),
               position = position_dodge(0.75),
               shape = 23, size = 2.6, fill = "white", colour = "black", stroke = 1.0) +
    geom_text(data = cld_df,
              aes(y = y_pos, label = Signif, group = Pathogen),
              position = position_dodge(0.75),
              vjust = 0.5, fontface = "bold", family = "Times", size = 4.5 * 1.61) +
    facet_wrap(~ Timepoint, nrow = 1, scales = "fixed") +  # CHANGED: scales="fixed" for single Y-axis
    scale_fill_manual(
      values = fills, 
      breaks = c("Absent","Present"),  # Only show these two in legend
      name = "Pathogen",
      guide = guide_legend(override.aes = list(alpha = 1, size = 2 * 1.61))
    ) +
    labs(title = title, x = "", y = ylab) +
    theme_pubr(base_size = BASE, base_family = "Times", border = TRUE) +
    theme(
      plot.title = element_markdown(size = TITLE_SZ, face = "bold", family = "Times"),
      axis.text.x = element_text(angle = 0, hjust = 0.5, size = 18, family = "Times", color = "black"),
      axis.text.y = element_text(size = 18, family = "Times", color = "black"),
      axis.title   = element_text(size = AXIS_TIT, family = "Times", face = "bold", margin = margin(r = 8)),
      strip.text   = element_text(face = "bold", size = 20, family = "Times"),
      legend.position = "bottom",
      legend.title    = element_text(face = "bold", family = "Times", size = LEG_TIT),
      legend.text     = element_text(size = 20, family = "Times"),
      panel.grid.major.y = element_line(colour = "#EEEEEE", linetype = "dotted"),
      panel.grid.major.x = element_blank(),
      plot.margin = margin(12, 14, 8, 8)
    )
  if (is.null(y_limits)) {
    p + scale_y_continuous(breaks = pretty_breaks(6), expand = expansion(mult = c(0.02, 0.12)))
  } else {
    p + scale_y_continuous(limits = y_limits, breaks = y_breaks, expand = expansion(mult = c(0, 0.08)))
  }
}

## Build & save (Carbon y-axis 46–52, tick = 1)
labels_map <- list(
  N_pct    = list(title = "", y = "Nitrogen (%)",  yl = NULL,        br = waiver()),
  C_pct    = list(title = "",   y = "Carbon (%)",  yl = c(46, 52),   br = 46:52),
  CN_ratio = list(title = "",    y = "C : N",  yl = NULL,        br = waiver())
)

for (nm in names(labels_map)) {
  cfg <- labels_map[[nm]]
  p <- make_panel(cn, nm, cfg$title, cfg$y, y_limits = cfg$yl, y_breaks = cfg$br)
  print(p)
  ggsave(paste0("ColonisationStyle_", nm, "_FINAL.png"),
         plot = p, width = 18, height = 10, dpi = 300, bg = "white")
}
