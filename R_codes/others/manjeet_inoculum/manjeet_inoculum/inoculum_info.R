# -------------------------------------------------------------
# AMF plotting script — minor tidy + explanatory notes
# -------------------------------------------------------------
# This script:
# 1) reads metadata and VT (VTX*) count tables,
# 2) merges to a single data frame and computes simple richness,
# 3) builds a phyloseq object, and
# 4) produces a relative-abundance stacked bar plot and a PCoA ordination.
# Notes are added at the major steps for students.
# -------------------------------------------------------------


# Core wrangling/plotting
library(dplyr)
library(tidyr)
library(ggplot2)

# Community ecology + phyloseq data structure
library(vegan)
library(phyloseq)


# Standard error helper (robust to NAs)
se <- function(x) sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))

# ===== Read & merge inputs =====

treatments <- read.csv("treatments.csv", fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)
taxa       <- read.csv("taxa_table.csv", stringsAsFactors = FALSE)

# Merge by sample ID (inner join keeps samples present in both tables)
df <- merge(treatments, taxa, by = "sample", stringsAsFactors = FALSE)

# Make sure grouping variables are factors (if present)
if ("treatment" %in% names(df)) df$treatment <- factor(df$treatment)

# Quick sanity check
summary(df)

# ===== Read taxonomy and compute simple richness =====
# Read VT -> taxonomy lookup
tax <- read.csv("taxonomy.csv", stringsAsFactors = FALSE)
summary(tax)

# Identify VTX columns once for reuse
vt_cols <- grepl("^VTX[0-9]+", names(df))

# Species richness per sample (count of non-zero VTs)
df$species_richness <- rowSums(df[, vt_cols, drop = FALSE] > 0, na.rm = TRUE)

# ===== Build a phyloseq object =====
# 3.1 OTU/VT table (samples in rows, taxa in columns)
otus <- as.matrix(dplyr::select(df, dplyr::starts_with("VTX")))
rownames(otus) <- df$sample

# 3.2 Sample metadata (all non-VTX columns)
samps <- df[, !vt_cols, drop = FALSE]
rownames(samps) <- samps$sample
samps$sample <- NULL  # keep sample IDs only as rownames

# 3.3 Taxonomy table (rows keyed by VT_ID)
# Keep only the ranks we need; extend if more ranks exist
taxonomy <- as.matrix(dplyr::select(tax, family:genus))
rownames(taxonomy) <- tax$VT_ID

# (Optional) Align taxonomy to OTU columns to avoid mismatches
shared_vt <- intersect(colnames(otus), rownames(taxonomy))
if (length(shared_vt) == 0) stop("No overlap between OTU columns and taxonomy VT_IDs.")
taxonomy <- taxonomy[shared_vt, , drop = FALSE]
# Reorder OTU columns to match taxonomy rows (keeps things tidy)
otus <- otus[, shared_vt, drop = FALSE]

# 3.4 Merge components into one phyloseq object
phy <- merge_phyloseq(
  otu_table(otus, taxa_are_rows = FALSE),
  sample_data(samps),
  tax_table(taxonomy)
)

# (Optional) Species accumulation curves (commented out by default)
# rarecurve(otu_table(phy), step = 500)
# abline(v = sample_sums(phy), lty = 'dotted', lwd = 0.5)


# ===== Relative-abundance stacked bar plot =====
# Convert each sample to relative abundance, then plot family-level composition by treatment
phy_relative <- transform_sample_counts(phy, function(x) x / sum(x))
melted <- psmelt(phy_relative)

# Tidy labels for plotting
melted$family <- ifelse(is.na(melted$family), "Unassigned", melted$family)

# NOTE: Ensure 'treatment' exists in your metadata; change x = treatment to your grouping if needed
rb_plot <- ggplot(melted, aes(x = treatment, y = Abundance, fill = family)) +
  geom_bar(position = "fill", stat = "identity") +
  labs(x = "Treatment", y = "Relative abundance") +
  theme_classic()

print(rb_plot)


# ===== AM fungal species richness =====
# Summarise mean and SE richness per treatment
richness_summary <- df %>%
  group_by(treatment) %>%
  summarise(
    mean_richness = mean(species_richness, na.rm = TRUE),
    se_richness   = sd(species_richness, na.rm = TRUE) / sqrt(sum(!is.na(species_richness))),
    .groups = "drop"
  )

# Plot raw points + mean ± SE
ggplot(df, aes(x = treatment, y = species_richness)) +
  # Raw points (jittered so they don’t overlap)
  geom_jitter(width = 0.15, alpha = 0.6, color = "gray40") +
  # Means
  geom_point(data = richness_summary, aes(y = mean_richness), 
             color = "black", size = 3) +
  # Error bars for SE
  geom_errorbar(data = richness_summary, 
                aes(y = mean_richness, ymin = mean_richness - se_richness, ymax = mean_richness + se_richness),
                width = 0.1, color = "black") +
  labs(x = "Treatment", y = "Species richness") +
  theme_classic(base_size = 14)


# =====  Beta-diversity ordination (PCoA on Bray–Curtis) =====
set.seed(1)  # for reproducible ellipses
ordplot <- plot_ordination(phy, ordinate(phy, method = 'PCoA', distance = 'bray'),
                           color = 'treatment') +
  geom_point(size = 5) +
  stat_ellipse(type = "norm", linetype = 2, level = 0.95) +
  theme_classic()

# Optional: set manual colours if you know the number/order of treatment levels
# ordplot <- ordplot + scale_colour_manual(values = c("red", "green", "blue", "purple"))

print(ordplot)

