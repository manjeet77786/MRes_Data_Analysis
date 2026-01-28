# =============================================================================
# Complete XRF Element Analysis - FIXED VIOLIN DENSITIES
# =============================================================================

rm(list = ls())
suppressPackageStartupMessages({
  library(tibble); library(dplyr); library(purrr); library(stringr)
  library(ggplot2); library(ggtext); library(ggpubr); library(scales)
  library(emmeans); library(multcomp); library(car)
})
options(contrasts = c("contr.sum","contr.poly"))

# ------------------------ Complete XRF Dataset (All Elements) ----------------
dat <- tibble::tribble(
  ~Plant_ID, ~Treatment, ~Timepoint, ~Pathogen, ~Si_pct, ~Na_ppm, ~Mg_ppm, ~Al_ppm, ~P_ppm, ~K_ppm, ~Ca_ppm, ~Fe_ppm, ~Cl_ppm, ~SiO2_pct, ~Ag_cps, ~Mn_ppm, ~S_ppm, ~Cu_ppm, ~Zn_ppm,
  1, 'No AM Fungi', 'Before Pathogen', 'Absent', 0.204, 487, 1908, 88, 977, 14018, 2160, -127, 4878, 0.44, 497.146, 219, 1087, 7, 55,
  2, 'No AM Fungi', 'Before Pathogen', 'Absent', 0.181, 857, 2004, 138, 1258, 9999, 2663, -183, 7054, 0.39, 701.366, 282, 1631, 9, 44,
  3, 'No AM Fungi', 'Before Pathogen', 'Absent', 0.22, 858, 2060, 115, 1254, 10989, 2891, -183, 9890, 0.47, 648.313, 292, 1822, 10, 63,
  52, 'No AM Fungi', 'Before Pathogen', 'Absent', 0.182, 672, 1991, 123, 1065, 11101, 2665, -168, 6189, 0.39, 435.919, 249, 1294, 6, 60,
  53, 'No AM Fungi', 'Before Pathogen', 'Absent', 0.163, 679, 2033, 128, 1160, 11468, 2627, -161, 6624, 0.35, 724.917, 264, 1418, 9, 51,
  54, 'No AM Fungi', 'Before Pathogen', 'Absent', 0.192, 331, 1970, 120, 1220, 10528, 3169, -196, 10045, 0.41, 557.25, 304, 1685, 7, 66,
  18, 'Community I', 'Before Pathogen', 'Absent', 0.207, 211, 2049, 1, 1129, 19189, 2091, -72, 7591, 0.44, 671.34, 206, 1772, 10, 60,
  19, 'Community I', 'Before Pathogen', 'Absent', 0.227, 513, 1875, -10, 1350, 20716, 1867, -52, 7967, 0.49, 709.218, 188, 1806, 11, 47,
  20, 'Community I', 'Before Pathogen', 'Absent', 0.234, 311, 1907, -70, 1101, 23480, 1995, -56, 8019, 0.5, 744.263, 194, 1685, 11, 55,
  69, 'Community I', 'Before Pathogen', 'Absent', 0.21, 359, 1963, 6, 1375, 19594, 1931, -55, 12275, 0.45, 804.694, 180, 1503, 11, 54,
  70, 'Community I', 'Before Pathogen', 'Absent', 0.209, 699, 1967, -3, 886, 20332, 2078, -35, 6227, 0.45, 764.919, 221, 1036, 9, 45,
  71, 'Community I', 'Before Pathogen', 'Absent', 0.2, 495, 1978, 18, 1596, 18661, 1778, -27, 11073, 0.43, 758.533, 169, 2009, 12, 47,
  35, 'Community II', 'Before Pathogen', 'Absent', 0.186, 809, 2186, 148, 1605, 7895, 3537, -67, 14484, 0.4, 865.147, 185, 1465, 9, 28,
  36, 'Community II', 'Before Pathogen', 'Absent', 0.197, 975, 2118, 159, 1469, 7202, 3370, -66, 11781, 0.42, 940.31, 191, 1479, 9, 40,
  37, 'Community II', 'Before Pathogen', 'Absent', 0.213, 825, 2108, 151, 1320, 5845, 4202, -116, 13122, 0.46, 780.94, 246, 1548, 9, 40,
  86, 'Community II', 'Before Pathogen', 'Absent', 0.22, 708, 2064, 163, 1489, 6662, 4172, -116, 12831, 0.47, 775.374, 225, 1579, 8, 49,
  87, 'Community II', 'Before Pathogen', 'Absent', 0.203, 792, 2060, 161, 1333, 6398, 3823, -93, 11652, 0.43, 835.302, 209, 1284, 8, 40,
  88, 'Community II', 'Before Pathogen', 'Absent', 0.196, 750, 2085, 146, 1475, 7459, 4246, -75, 11128, 0.42, 806.573, 213, 1878, 10, 56,
  4, 'No AM Fungi', '1 week after', 'Absent', 0.196, 442, 2045, 148, 601, 8964, 2752, -164, 8204, 0.42, 592.292, 246, 307, 5, 46,
  6, 'No AM Fungi', '1 week after', 'Absent', 0.236, 632, 2107, 146, 652, 9016, 3417, -252, 14339, 0.5, 776.958, 341, 377, 6, 43,
  7, 'No AM Fungi', '1 week after', 'Absent', 0.223, 665, 2099, 143, 710, 9795, 3636, -260, 14129, 0.48, 624.655, 337, 702, 6, 51,
  8, 'No AM Fungi', '1 week after', 'Absent', 0.203, 440, 2045, 112, 744, 11622, 3684, -246, 10515, 0.43, 668.591, 323, 585, 6, 51,
  9, 'No AM Fungi', '1 week after', 'Absent', 0.202, 747, 2093, 99, 691, 12675, 3589, -257, 13264, 0.43, 666.0, 338, 530, 6, 51,
  12, 'No AM Fungi', '1 week after', 'Absent', 0.18, 1538, 1999, 151, 125, 4795, 1657, -104, 6637, 0.38, 368.599, 160, -756, 5, 47,
  13, 'No AM Fungi', '1 week after', 'Absent', 0.184, 1778, 1952, 133, 42, 4549, 1401, -102, 4282, 0.39, 371.59, 164, -859, 4, 51,
  14, 'No AM Fungi', '1 week after', 'Absent', 0.18, 1735, 1931, 106, 270, 7471, 1676, -110, 4809, 0.39, 522.815, 181, -339, 6, 45,
  16, 'No AM Fungi', '1 week after', 'Absent', 0.184, 835, 2024, 138, 683, 9186, 3183, -196, 9646, 0.39, 638.253, 278, 515, 6, 50,
  17, 'No AM Fungi', '1 week after', 'Absent', 0.202, 815, 2023, 141, 607, 9832, 3010, -197, 9486, 0.43, 728.705, 288, 505, 6, 53,
  56, 'No AM Fungi', '1 week after', 'Present', 0.193, 1050, 2073, 155, 535, 7422, 4271, -383, 9383, 0.41, 1035.048, 448, 502, 7, 56,
  57, 'No AM Fungi', '1 week after', 'Present', 0.238, 893, 2011, 103, 494, 12230, 4086, -388, 10279, 0.51, 814.858, 479, 447, 7, 66,
  59, 'No AM Fungi', '1 week after', 'Present', 0.231, 819, 2155, 160, 606, 7040, 4400, -394, 13672, 0.49, 773.948, 462, 500, 6, 54,
  61, 'No AM Fungi', '1 week after', 'Present', 0.199, 1097, 1978, 143, 792, 10360, 2852, -198, 6430, 0.43, 841.98, 309, 501, 6, 40,
  62, 'No AM Fungi', '1 week after', 'Present', 0.227, 1003, 2071, 77, 603, 15110, 3822, -306, 9911, 0.49, 926.856, 396, 458, 7, 58,
  63, 'No AM Fungi', '1 week after', 'Present', 0.212, 1032, 2097, 169, 552, 4864, 3910, -357, 14384, 0.45, 900.84, 415, 412, 7, 41,
  64, 'No AM Fungi', '1 week after', 'Present', 0.226, 974, 2104, 162, 516, 7808, 3982, -329, 11223, 0.48, 841.136, 399, 376, 6, 47,
  65, 'No AM Fungi', '1 week after', 'Present', 0.234, 1023, 1998, 80, 605, 15338, 3781, -274, 10318, 0.5, 921.861, 387, 556, 7, 49,
  67, 'No AM Fungi', '1 week after', 'Present', 0.239, 749, 2103, 150, 1168, 7581, 5528, -203, 14154, 0.51, 858.988, 318, 1146, 7, 31,
  68, 'No AM Fungi', '1 week after', 'Present', 0.242, 742, 2019, 118, 627, 11791, 3897, -297, 10689, 0.52, 776.507, 396, 484, 6, 55,
  21, 'Community I', '1 week after', 'Absent', 0.228, 405, 2211, 138, 965, 8865, 3573, -224, 13916, 0.49, 710.339, 307, 901, 7, 51,
  22, 'Community I', '1 week after', 'Absent', 0.19, 830, 1950, 77, 1088, 13235, 2276, -151, 6511, 0.41, 799.39, 237, 812, 7, 37,
  23, 'Community I', '1 week after', 'Absent', 0.23, 570, 2183, 168, 743, 6014, 3744, -244, 16049, 0.49, 639.37, 308, 705, 7, 38,
  24, 'Community I', '1 week after', 'Absent', 0.208, 809, 2029, 83, 759, 14078, 2797, -213, 14749, 0.44, 652.748, 293, 489, 6, 55,
  25, 'Community I', '1 week after', 'Absent', 0.227, 662, 2043, 19, 936, 18596, 2585, -211, 12087, 0.49, 687.392, 298, 794, 7, 55,
  27, 'Community I', '1 week after', 'Absent', 0.2, 733, 2037, 76, 1018, 13734, 2877, -180, 13754, 0.43, 966.554, 271, 648, 8, 42,
  28, 'Community I', '1 week after', 'Absent', 0.223, 826, 2240, 123, 1000, 9725, 3647, -272, 10532, 0.48, 909.339, 356, 1248, 9, 47,
  29, 'Community I', '1 week after', 'Absent', 0.169, 960, 1882, 102, 946, 11929, 2675, -234, 10423, 0.36, 868.164, 321, 836, 8, 52,
  31, 'Community I', '1 week after', 'Absent', 0.169, 1073, 1962, 155, 692, 9180, 2348, -178, 14586, 0.36, 968.313, 259, 336, 6, 36,
  33, 'Community I', '1 week after', 'Absent', 0.259, 976, 2125, 181, 723, 4425, 3560, -201, 16553, 0.55, 893.698, 282, 498, 7, 35,
  73, 'Community I', '1 week after', 'Present', 0.185, 694, 2056, 76, 908, 14005, 2472, -187, 12870, 0.39, 862.545, 272, 841, 8, 47,
  74, 'Community I', '1 week after', 'Present', 0.184, 566, 2057, 91, 800, 13394, 2318, -151, 7904, 0.39, 752.638, 246, 749, 7, 35,
  75, 'Community I', '1 week after', 'Present', 0.216, 972, 2233, 166, 684, 5392, 3375, -267, 14604, 0.46, 830.357, 321, 515, 8, 47,
  77, 'Community I', '1 week after', 'Present', 0.209, 790, 2032, 148, 916, 9564, 2795, -136, 10254, 0.45, 881.078, 239, 921, 9, 40,
  79, 'Community I', '1 week after', 'Present', 0.188, 905, 1991, 141, 673, 8652, 3465, -305, 14494, 0.4, 756.565, 372, 368, 6, 47,
  80, 'Community I', '1 week after', 'Present', 0.229, 825, 2078, 135, 658, 10749, 3097, -194, 8083, 0.49, 860.793, 311, 772, 7, 56,
  82, 'Community I', '1 week after', 'Present', 0.245, 618, 2063, 183, 669, 3309, 4445, -409, 21464, 0.52, 884.639, 472, 817, 8, 53,
  83, 'Community I', '1 week after', 'Present', 0.242, 666, 2220, 176, 652, 4865, 4028, -244, 16880, 0.52, 647.535, 379, 498, 6, 61,
  84, 'Community I', '1 week after', 'Present', 0.207, 452, 2176, 154, 686, 6999, 3075, -178, 14802, 0.44, 701.831, 246, 303, 6, 33,
  85, 'Community I', '1 week after', 'Present', 0.22, 1064, 2089, 159, 827, 8229, 2640, -167, 10694, 0.47, 818.467, 259, 748, 7, 37,
  38, 'Community II', '1 week after', 'Absent', 0.23, 455, 2325, 169, 1370, 4994, 6131, -180, 18336, 0.49, 851.702, 304, 1358, 8, 40,
  39, 'Community II', '1 week after', 'Absent', 0.203, 699, 2104, 142, 1272, 9077, 5939, -207, 15379, 0.43, 881.909, 355, 1424, 9, 48,
  40, 'Community II', '1 week after', 'Absent', 0.237, 782, 2234, 181, 1038, 3849, 5569, -174, 18637, 0.51, 729.711, 272, 917, 7, 44,
  41, 'Community II', '1 week after', 'Absent', 0.202, 769, 2206, 158, 1178, 5932, 4757, -185, 16301, 0.43, 719.73, 279, 1159, 7, 42,
  42, 'Community II', '1 week after', 'Absent', 0.217, 1088, 2124, 163, 1063, 5735, 4776, -218, 15799, 0.46, 952.167, 316, 890, 7, 41,
  44, 'Community II', '1 week after', 'Absent', 0.228, 937, 2235, 154, 1262, 7482, 5787, -203, 17958, 0.49, 793.666, 304, 1350, 8, 47,
  46, 'Community II', '1 week after', 'Absent', 0.242, 668, 2217, 108, 1731, 11427, 5197, -208, 12825, 0.52, 705.839, 328, 1906, 9, 41,
  47, 'Community II', '1 week after', 'Absent', 0.241, 790, 2201, 194, 862, 3598, 4933, -165, 15071, 0.52, 577.963, 239, 641, 6, 43,
  49, 'Community II', '1 week after', 'Absent', 0.261, 821, 2183, 178, 974, 4016, 5609, -179, 15377, 0.56, 629.596, 277, 826, 7, 42,
  50, 'Community II', '1 week after', 'Absent', 0.226, 350, 2145, 175, 885, 4616, 4979, -178, 14070, 0.48, 507.123, 257, 633, 6, 41,
  89, 'Community II', '1 week after', 'Present', 0.254, 370, 2225, 159, 727, 7035, 5916, -137, 13792, 0.54, 605.718, 233, 649, 6, 40,
  92, 'Community II', '1 week after', 'Present', 0.28, 813, 2171, 193, 690, 3545, 6003, -29, 14205, 0.6, 705.357, 291, 584, 7, 36,
  94, 'Community II', '1 week after', 'Present', 0.268, 622, 2208, 154, 978, 7084, 6285, -191, 16494, 0.57, 732.855, 305, 1070, 7, 46,
  95, 'Community II', '1 week after', 'Present', 0.294, 459, 2208, 177, 814, 5069, 6211, -140, 14606, 0.63, 718.239, 269, 889, 8, 37,
  96, 'Community II', '1 week after', 'Present', 0.22, 670, 1978, 175, 526, 6779, 3702, -301, 12425, 0.47, 810.798, 391, 425, 7, 61,
  97, 'Community II', '1 week after', 'Present', 0.254, 679, 2130, 124, 1532, 11182, 5780, -170, 11566, 0.54, 826.22, 301, 1869, 10, 52,
  99, 'Community II', '1 week after', 'Present', 0.275, 480, 2199, 194, 726, 3201, 5611, -118, 16077, 0.59, 731.345, 241, 409, 6, 31,
  100, 'Community II', '1 week after', 'Present', 0.273, 514, 2229, 190, 1041, 3717, 6515, -196, 20858, 0.58, 770.495, 308, 1008, 7, 38,
  101, 'Community II', '1 week after', 'Present', 0.24, 621, 2219, 182, 1215, 4084, 5477, -253, 18361, 0.51, 767.086, 366, 1481, 7, 37,
  102, 'Community II', '1 week after', 'Present', 0.294, 544, 2219, 179, 741, 4285, 6142, -176, 12685, 0.63, 671.169, 297, 595, 6, 35,
  5, 'No AM Fungi', '2 week after', 'Absent', 0.21, 846, 2192, 134, 622, 8783, 3831, -289, 13652, 0.45, 677.625, 347, 456, 6, 50,
  10, 'No AM Fungi', '2 week after', 'Absent', 0.254, 899, 2089, 129, 520, 10939, 3246, -275, 12193, 0.54, 764.887, 346, 302, 6, 48,
  11, 'No AM Fungi', '2 week after', 'Absent', 0.206, 1365, 2022, 158, 109, 3904, 2320, -170, 7291, 0.44, 400.021, 221, -632, 4, 48,
  15, 'No AM Fungi', '2 week after', 'Absent', 0.187, 1056, 1961, 133, 317, 7763, 2634, -200, 7798, 0.4, 469.426, 252, -156, 4, 53,
  55, 'No AM Fungi', '2 week after', 'Present', 0.246, 847, 2072, 162, 498, 7059, 4575, -366, 13703, 0.53, 683.672, 492, 149, 7, 50,
  58, 'No AM Fungi', '2 week after', 'Present', 0.245, 979, 2057, 158, 470, 8024, 4111, -353, 11780, 0.52, 836.208, 430, 327, 6, 47,
  60, 'No AM Fungi', '2 week after', 'Present', 0.214, 784, 2030, 161, 528, 6863, 4179, -366, 11705, 0.46, 670.679, 424, 396, 6, 59,
  66, 'No AM Fungi', '2 week after', 'Present', 0.214, 739, 2067, 174, 605, 4442, 4334, -438, 16973, 0.46, 875.797, 497, 420, 6, 78,
  26, 'Community I', '2 week after', 'Absent', 0.219, 623, 2147, 142, 768, 9680, 3601, -281, 13599, 0.47, 655.733, 349, 765, 6, 55,
  30, 'Community I', '2 week after', 'Absent', 0.2, 879, 2150, 135, 1058, 9732, 2720, -127, 7631, 0.43, 791.397, 229, 1038, 9, 45,
  32, 'Community I', '2 week after', 'Absent', 0.245, 1217, 2078, 128, 783, 10916, 3407, -214, 11609, 0.52, 1012.538, 313, 723, 8, 48,
  34, 'Community I', '2 week after', 'Absent', 0.204, 929, 2178, 145, 859, 7314, 3521, -245, 15662, 0.44, 881.545, 313, 879, 8, 42,
  72, 'Community I', '2 week after', 'Present', 0.208, 557, 2235, 137, 866, 8008, 3402, -219, 14984, 0.45, 685.729, 291, 749, 6, 45,
  76, 'Community I', '2 week after', 'Present', 0.211, 363, 2114, 102, 1071, 12389, 3394, -220, 14131, 0.45, 732.742, 306, 753, 7, 43,
  78, 'Community I', '2 week after', 'Present', 0.221, 678, 2244, 200, 889, 2246, 3790, -219, 20684, 0.47, 769.028, 307, 634, 6, 30,
  81, 'Community I', '2 week after', 'Present', 0.198, 345, 2044, 84, 1012, 13006, 3766, -329, 18609, 0.42, 754.766, 419, 759, 7, 52,
  43, 'Community II', '2 week after', 'Absent', 0.257, 873, 2212, 199, 995, 2792, 6742, -259, 20094, 0.55, 1041.003, 358, 1033, 7, 40,
  45, 'Community II', '2 week after', 'Absent', 0.265, 622, 2234, 183, 866, 4132, 5829, -223, 14979, 0.57, 855.861, 314, 785, 7, 34,
  48, 'Community II', '2 week after', 'Absent', 0.246, 355, 2115, 177, 985, 5422, 5386, -205, 12238, 0.53, 591.932, 286, 776, 6, 46,
  51, 'Community II', '2 week after', 'Absent', 0.259, 451, 2148, 209, 758, 1803, 5267, -166, 15442, 0.55, 475.526, 246, 546, 5, 50,
  90, 'Community II', '2 week after', 'Present', 0.244, 420, 2192, 174, 841, 5609, 5315, -161, 17814, 0.52, 715.76, 270, 950, 6, 39,
  91, 'Community II', '2 week after', 'Present', 0.28, 829, 2309, 199, 806, 2088, 6637, -346, 14880, 0.6, 797.328, 410, 928, 6, 42,
  93, 'Community II', '2 week after', 'Present', 0.23, 831, 2225, 174, 702, 5209, 6240, -211, 11656, 0.49, 777.676, 291, 730, 6, 36,
  98, 'Community II', '2 week after', 'Present', 0.277, 808, 2197, 186, 748, 3843, 6626, -236, 16523, 0.59, 747.379, 326, 674, 7, 33
)

# ------------------------ Element Definitions ----------------------------------
elements_list <- list(
  list(col = "Si_pct", name = "Silicon", unit = "(%)"),
  list(col = "Na_ppm", name = "Na", unit = "(ppm)"),
  list(col = "Mg_ppm", name = "Magnesium", unit = "(ppm)"),
  list(col = "Al_ppm", name = "Al", unit = "(ppm)"),
  list(col = "P_ppm", name = "P", unit = "(ppm)"),
  list(col = "K_ppm", name = "Potassium", unit = "(ppm)"),
  list(col = "Ca_ppm", name = "Calcium", unit = "(ppm)"),
  list(col = "Fe_ppm", name = "Iron", unit = "(ppm)"),
  list(col = "Cl_ppm", name = "Cl", unit = "(ppm)"),
  list(col = "SiO2_pct", name = "SiO₂", unit = "(%)"),
  list(col = "Ag_cps", name = "Ag", unit = "(cps)"),
  list(col = "Mn_ppm", name = "Manganese", unit = "(ppm)"),
  list(col = "S_ppm", name = "Sulphur", unit = "(ppm)"),
  list(col = "Cu_ppm", name = "Copper", unit = "(ppm)"),
  list(col = "Zn_ppm", name = "Zinc", unit = "(ppm)", title = "")
)

# ------------------------ Setup -----------------------------------------------
wanted_levels <- c("Before Pathogen","1 week after","2 week after")
time_labels   <- c("Before Pathogen" = "Before pathogen inoculation",
                   "1 week after"    = "1 week post-inoculation", 
                   "2 week after"    = "2 weeks post-inoculation")

df <- dat %>%
  mutate(
    Treatment = factor(Treatment, levels = c("No AM Fungi","Community I","Community II")),
    Pathogen  = factor(Pathogen, levels = c("Absent","Present")),
    Timepoint = factor(Timepoint, levels = wanted_levels)
  )

run_type3_and_cld <- function(formula, data, specs, labels) {
  m <- lm(formula, data = data)
  print(car::Anova(m, type = 3))
  cl <- multcomp::cld(emmeans::emmeans(m, specs), adjust = "tukey", Letters = letters)
  as.data.frame(cl) %>% dplyr::rename(Signif = .group) %>% dplyr::mutate(!!!labels)
}

create_element_plot <- function(df, element_info) {
  element_col <- element_info$col
  element_name <- element_info$name
  element_unit <- element_info$unit
  plot_title <- element_info$title
  
  # Prepare data
  df_element <- df %>% rename(Y = !!element_col)
  
  # ANOVA and CLDs
  base_df <- df_element %>% filter(Timepoint == "Before Pathogen")
  cld0 <- run_type3_and_cld(
    Y ~ Treatment, base_df,
    specs = ~ Treatment,
    labels = list(Pathogen = "Absent", Timepoint = "Before Pathogen")
  )
  
  post_levels <- setdiff(levels(df$Timepoint), "Before Pathogen")
  cld_post <- purrr::map_dfr(post_levels, function(tp) {
    dd <- df_element %>% filter(Timepoint == tp)
    run_type3_and_cld(
      Y ~ Treatment * Pathogen, dd,
      specs = ~ Treatment * Pathogen,
      labels = list(Timepoint = tp)
    )
  })
  cld_all <- dplyr::bind_rows(cld0, cld_post)
  
  # Plot styling
  fill_vals  <- c(Baseline = "#BDBDBD", Absent = "#B8E186", Present = "chocolate4")
  shape_vals <- c(Absent = 21, Present = 22)
  
  BASE       <- 14 * 1.61
  AXIS_TEXT  <- 8.5 * 1.61
  AXIS_TIT   <- 12 * 1.61
  STRIP_TXT  <- 9 * 1.61
  TITLE_SZ   <- 16 * 1.61
  LEG_TIT    <- 8.5 * 1.61
  LEG_TXT    <- 8 * 1.61
  axis_pad   <- 1.18
  LETTER_FRAC <- 0.96
  
  df_plot <- df_element %>%
    mutate(FillGroup = ifelse(Timepoint == "Before Pathogen",
                              "Baseline", as.character(Pathogen)))
  
  # CLD positions
  pos_df <- df_plot %>%
    group_by(Timepoint, Treatment, Pathogen) %>%
    summarise(y_pos = max(Y, na.rm = TRUE) * axis_pad * LETTER_FRAC, .groups = "drop")
  cld_plot_df <- left_join(cld_all, pos_df, by = c("Timepoint","Treatment","Pathogen"))
  
  # Axis limits
  y_min <- min(df_plot$Y, na.rm = TRUE)
  if(y_min >= 0) {
    lower <- 0
  } else {
    lower <- y_min * 1.1
  }
  upper <- max(df_plot$Y, na.rm = TRUE) * axis_pad
  
  # FIXED VIOLIN PLOT with optimal density estimation
  p <- ggplot(df_plot, aes(x = Treatment, y = Y)) +
    # PROPERLY OPTIMIZED VIOLINS - no fixed bandwidth, let ggplot auto-optimize
    geom_violin(aes(fill = FillGroup), 
                width = 0.65, 
                position = position_dodge(width = 0.65),
                colour = "black", alpha = 0.22, 
                trim = TRUE,  # Don't trim tails for better density shape
                scale = "area",  # Scale by area for consistent comparison
                linewidth = 0.4) +
    geom_boxplot(aes(fill = FillGroup), width = 0.28, position = position_dodge(0.65),
                 colour = "black", outlier.shape = NA, alpha = 0.78, linewidth = 0.65) +
    geom_jitter(aes(shape = Pathogen, group = interaction(Treatment, Pathogen)),
                position = position_jitterdodge(jitter.width = 0.10, dodge.width = 0.65),
                size = 1.2 * 1.61, colour = "black", alpha = 0.5, stroke = 0.2, show.legend = FALSE) +
    stat_summary(aes(group = interaction(Treatment, Pathogen)),
                 fun = mean, geom = "point",
                 position = position_dodge(width = 0.65),
                 shape = 23, size = 2.0 * 1.61, fill = "white",
                 colour = "black", stroke = 0.35, show.legend = FALSE) +
    geom_text(data = cld_plot_df,
              inherit.aes = FALSE,
              aes(x = Treatment, y = y_pos, label = Signif,
                  group = interaction(Treatment, Pathogen)),
              position = position_dodge(width = 0.65),
              vjust = -0.3, size = 4.5 * 1.61, fontface = "bold", family = "Times") +
    facet_wrap(~ factor(Timepoint, levels = wanted_levels, labels = time_labels),
               nrow = 1, scales = "fixed") +
    scale_y_continuous(limits = c(lower, upper), breaks = pretty_breaks(6), expand = c(0, 0)) +
    scale_fill_manual(values = fill_vals, breaks = c("Absent","Present"), name = "Pathogen",
                      guide = guide_legend(override.aes = list(alpha = 1, size = 2 * 1.61))) +
    scale_shape_manual(values = shape_vals, name = "Pathogen") +
    labs(title = plot_title, x = "",
         y = bquote(.(element_name)~.(element_unit)),
         ) +
    theme_pubr(base_size = BASE, base_family = "Times", border = TRUE) +
    theme(
      plot.title         = ggtext::element_markdown(size = TITLE_SZ, face = "bold", family = "Times"),
      axis.text.x        = element_text(angle = 0, hjust = 0.5, size = 17, family = "Times"),
      axis.text.y        = element_text(size = 18, family = "Times"),
      axis.title         = element_text(size = AXIS_TIT, family = "Times", margin = margin(r = 8)),
      strip.text         = element_text(face = "bold", size = 20, family = "Times"),
      legend.position    = "bottom",
      legend.title       = element_text(face = "bold", family = "Times", size = 20),
      legend.text        = element_text(size = 20, family = "Times"),
      panel.grid.major.y = element_line(colour = "#EEEEEE", linetype = "dotted"),
      panel.grid.major.x = element_blank(),

    )
  
  return(p)
}

# ------------------------ Generate All Plots ----------------------------------
for(i in seq_along(elements_list)) {
  element_info <- elements_list[[i]]
  
  cat("\n", paste(rep("=", 60), collapse=""), "\n")
  cat("Processing:", element_info$name, element_info$unit, "\n")
  cat(paste(rep("=", 60), collapse=""), "\n")
  
  p <- create_element_plot(df, element_info)
  
  filename <- paste0("XRF_", element_info$name, "_analysis.png")
  ggsave(filename, p, width = 20, height = 8, units = "in", dpi = 450)
  
  cat("Plot saved as:", filename, "\n")
  print(p)
}

cat("\n", paste(rep("=", 60), collapse=""), "\n")
cat("All XRF element plots generated successfully!\n")
cat("Files saved: XRF_[Element]_analysis.png\n")
cat(paste(rep("=", 60), collapse=""), "\n")
