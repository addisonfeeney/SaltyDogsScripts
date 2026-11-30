# ==============================================================================
# SCRIPT 2: DOWNSTREAM ANALYSIS & VISUALIZATION (Salty Dogs Group)
# ==============================================================================
## change this to your own working directory
setwd("C:/Users/lrvr0/My Drive/Classes/Cure Lab Fall 2026/dataset/by_groups/Salty_Dogs")


### you will need to install only the first time 
## update all packages when asked in the console
library(BiocManager)
# BiocManager::install("microbiome")
# BiocManager::install("ggVennDiagram")


# ==============================================================================
# STEP 1: LOAD LIBRARIES & PHYLOSEQ OBJECT
# ==============================================================================
library(tidyverse) 
library(phyloseq)  
library(picante)   
library(microbiome)
library(ggVennDiagram)

# Load the phyloseq object created in Script 1
in_dir <- "dada2_results_Salty_Dogs"
sd_ps <- readRDS(file.path(in_dir, "Saltydogs_phyloseq_obj.rds"))

# ------------------------------------------------------------------------------
# REORDER EXPERIMENTAL TreatmentS FOR PLOTTING
# ------------------------------------------------------------------------------
sample_data(sd_ps)$Treatment <- factor(
  sample_data(sd_ps)$Treatment, 
  levels = c("Initial", "Freshwaters", "Saltwater_1x", "Saltwater_2x")
)

cat("--- PHYLOSEQ DATASET SUMMARY ---\n")
print(sd_ps)
cat("\n")

treatment_colors<-c("initial"="grey",
                    "Freshwaters"="blue",
                    "Saltwater_1x"="purple",
                    "Saltwater_2x"="red")




# ==============================================================================
# STEP 2: SEQUENCING DEPTH EVALUATION BY Treatment
# ==============================================================================
sd_sample_counts <- sample_sums(sd_ps)

cat("--- SEQUENCING DEPTH SUMMARY ---\n")
cat("Min reads per sample:   ", min(sd_sample_counts), "\n")
cat("Median reads per sample:", median(sd_sample_counts), "\n")
cat("Mean reads per sample:  ", round(mean(sd_sample_counts), 2), "\n")
cat("Max reads per sample:   ", max(sd_sample_counts), "\n\n")

sd_df_seq_depth <- data.frame(
  Sample    = names(sd_sample_counts),
  Reads     = sd_sample_counts,
  Treatment = sample_data(sd_ps)$Treatment
)

# Plot using the custom factor order
sd_p_depth <- ggplot(sd_df_seq_depth, aes(x = Treatment, y = Reads, fill = Treatment)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, color = "black") +
  geom_jitter(width = 0.12, size = 2.5, alpha = 0.75) +
  labs(
    title    = "Sequencing Depth Variation Across Treatments",
    subtitle = "Post-QC sequence read yield per experimental Treatment",
    x        = "Treatment",
    y        = "Total Read Count per Sample"
  ) +
  theme_bw() +scale_fill_manual(values = treatment_colors) +
  theme(legend.position = "none")

print(sd_p_depth)


# ==============================================================================
# STEP 3: ALPHA DIVERSITY (Rarefied to Equal Sequencing Depth)
# ==============================================================================
set.seed(42)
sd_ps_rare <- rarefy_even_depth(sd_ps, rngseed = 42, verbose = FALSE)

sd_alpha_standard <- suppressWarnings(
  estimate_richness(sd_ps_rare, measures = c("Observed", "Shannon"))
)

sd_otu_matrix <- as(otu_table(sd_ps_rare), "matrix")
if (taxa_are_rows(sd_ps_rare)) {
  sd_otu_matrix <- t(sd_otu_matrix)
}

sd_faith_pd <- pd(sd_otu_matrix, phy_tree(sd_ps_rare), include.root = FALSE)

sd_alpha_diversity_summary <- sd_alpha_standard %>%
  mutate(
    Faith_PD  = sd_faith_pd$PD,
    Treatment = sample_data(sd_ps_rare)$Treatment
  )

cat("--- ALPHA DIVERSITY METRICS TABLE (RAREFIED) ---\n")
print(sd_alpha_diversity_summary)
cat("\n")

sd_df_alpha_long <- sd_alpha_diversity_summary %>%
  rownames_to_column(var = "Sample") %>%
  pivot_longer(
    cols      = c("Observed", "Shannon", "Faith_PD"),
    names_to  = "Metric",
    values_to = "Value"
  )

# Ensure Treatment is leveled in the melted dataframe
sd_df_alpha_long$Treatment <- factor(
  sd_df_alpha_long$Treatment, 
  levels = c("Initial", "Freshwaters", "Saltwater_1x", "Saltwater_2x")
)

sd_p_alpha <- ggplot(sd_df_alpha_long, aes(x = Treatment, y = Value, fill = Treatment)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.75, color = "black") +
  geom_jitter(width = 0.15, size = 2.5, alpha = 0.85) +
  facet_wrap(~ Metric, scales = "free_y") +
  theme_bw() +scale_fill_manual(values = treatment_colors) +
  theme(
    axis.text.x     = element_text(angle = 45, hjust = 1, size = 10),
    legend.position = "none",
    strip.text      = element_text(face = "bold", size = 11)
  ) +
  labs(
    title    = "Alpha Diversity Metrics Across Treatments",
    subtitle = "Richness (Observed), Evenness/Diversity (Shannon), and Phylogenetic Diversity (Faith's PD)",
    x        = "Treatment",
    y        = "Metric Score"
  )

print(sd_p_alpha)


# ==============================================================================
# STEP 4: BETA DIVERSITY (PCoA on Relative Abundance Bray-Curtis)
# ==============================================================================
sd_ps_rel <- transform_sample_counts(sd_ps, function(x) x / sum(x))

sd_dist_bray <- phyloseq::distance(sd_ps_rel, method = "bray")
sd_ordination_bray <- ordinate(sd_ps_rel, method = "PCoA", distance = sd_dist_bray)

sd_p_beta <- plot_ordination(sd_ps_rel, sd_ordination_bray, color = "Treatment") +
  geom_point(size = 4.5, alpha = 0.85) +
  stat_ellipse(
    aes(fill = Treatment), 
    geom     = "polygon", 
    type     = "t", 
    linetype = 2, 
    alpha    = 0.15
  ) +
  scale_color_manual(values = treatment_colors) +
  scale_fill_manual(values = treatment_colors) +
  theme_bw() +
  labs(
    title    = "Beta Diversity: PCoA of Bray-Curtis Dissimilarity",
    subtitle = "Computed on relative abundance profiles across Treatments",
    color    = "Treatment",
    fill     = "Treatment"
  ) +
  theme(
    plot.title   = element_text(size = 12, face = "bold"),
    legend.title = element_text(face = "bold")
  )

print(sd_p_beta)

# ==============================================================================
# STEP 5: TAXONOMIC COMPOSITION PLOTS (Phylum, Order, Family)
# ==============================================================================

# Transform counts to relative abundance once to use for all three plots
sd_ps_rel <- transform_sample_counts(sd_ps, function(x) x / sum(x))

# ------------------------------------------------------------------------------
# 1. PHYLUM LEVEL PLOT (5% Threshold)
# ------------------------------------------------------------------------------
sd_ps_phylum <- tax_glom(sd_ps_rel, taxrank = "Phylum", NArm = FALSE)
sd_df_phylum <- psmelt(sd_ps_phylum)

sd_df_phylum <- sd_df_phylum %>%
  mutate(
    Phylum = ifelse(is.na(Phylum), "Unclassified", as.character(Phylum)),
    Phylum = gsub("^[a-z]__", "", Phylum)
  )

rare_phyla <- sd_df_phylum %>%
  group_by(Phylum) %>%
  summarize(Mean_Abundance = mean(Abundance), .groups = "drop") %>%
  filter(Mean_Abundance < 0.05) %>%
  pull(Phylum)

sd_df_phylum <- sd_df_phylum %>%
  mutate(Phylum = ifelse(Phylum %in% rare_phyla, "Others < 5%", Phylum)) %>%
  group_by(Sample, Treatment, Phylum) %>%
  summarize(Abundance = sum(Abundance), .groups = "drop")

ordered_phyla <- c(setdiff(unique(sd_df_phylum$Phylum), "Others < 5%"), "Others < 5%")
sd_df_phylum$Phylum <- factor(sd_df_phylum$Phylum, levels = ordered_phyla)


phylum_colors <- c(
  "Actinobacteriota" = "#7565ba", # Purple
  "Chloroflexi"      = "#ad993c", # Olive Gold
  "Firmicutes"       = "#b94d8c", # Magenta
  "Planctomycetota"  = "#56ae6c", # Green
  "Proteobacteria"   = "#b94f43", # Brick Red
  "Others < 5%"      = "#999999"  # Neutral Grey
)


sd_p_phylum <- ggplot(sd_df_phylum, aes(x = Sample, y = Abundance, fill = Phylum)) +
  geom_bar(stat = "identity", position = "stack", width = 1, color = NA) +
  facet_grid(~ Treatment, scales = "free_x", space = "free_x") + 
  xlab("Samples") + ylab("Relative Abundance") +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0.01)) +
  theme_bw() + scale_fill_manual(values = phylum_colors) +
  theme(
    axis.text.x = element_blank(), axis.ticks.x = element_blank(),
    strip.text = element_text(face = "bold", size = 11),
    legend.position = "right", legend.key.size = unit(0.5, "cm"),
    legend.text = element_text(size = 9), panel.spacing = unit(0.2, "lines")
  ) +
  guides(fill = guide_legend(ncol = 2))

print(sd_p_phylum)


# ------------------------------------------------------------------------------
# 2. ORDER LEVEL PLOT (2% Threshold)
# ------------------------------------------------------------------------------
sd_ps_order <- tax_glom(sd_ps_rel, taxrank = "Order", NArm = FALSE)
sd_df_order <- psmelt(sd_ps_order)

sd_df_order <- sd_df_order %>%
  mutate(
    Order = ifelse(is.na(Order), "Unclassified", as.character(Order)),
    Order = gsub("^[a-z]__", "", Order)
  )

rare_orders <- sd_df_order %>%
  group_by(Order) %>%
  summarize(Mean_Abundance = mean(Abundance), .groups = "drop") %>%
  filter(Mean_Abundance < 0.02) %>%
  pull(Order)

sd_df_order <- sd_df_order %>%
  mutate(Order = ifelse(Order %in% rare_orders, "Others < 2%", Order)) %>%
  group_by(Sample, Treatment, Order) %>%
  summarize(Abundance = sum(Abundance), .groups = "drop")

ordered_orders <- c(setdiff(unique(sd_df_order$Order), "Others < 2%"), "Others < 2%")
sd_df_order$Order <- factor(sd_df_order$Order, levels = ordered_orders)

sd_p_order <- ggplot(sd_df_order, aes(x = Sample, y = Abundance, fill = Order)) +
  geom_bar(stat = "identity", position = "stack", width = 1, color = NA) +
  facet_grid(~ Treatment, scales = "free_x", space = "free_x") + 
  xlab("Samples") + ylab("Relative Abundance") +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0.01)) +
  theme_bw() + 
  theme(
    axis.text.x = element_blank(), axis.ticks.x = element_blank(),
    strip.text = element_text(face = "bold", size = 11),
    legend.position = "right", legend.key.size = unit(0.5, "cm"),
    legend.text = element_text(size = 9), panel.spacing = unit(0.2, "lines")
  ) +
  guides(fill = guide_legend(ncol = 2))

print(sd_p_order)


# ------------------------------------------------------------------------------
# 3. FAMILY LEVEL PLOT (1% Threshold, With Custom Colors)
# ------------------------------------------------------------------------------
sd_ps_fam <- tax_glom(sd_ps_rel, taxrank = "Family", NArm = FALSE)
sd_df_fam <- psmelt(sd_ps_fam)

sd_df_fam <- sd_df_fam %>%
  mutate(
    Family = ifelse(is.na(Family), "Unclassified", as.character(Family)),
    Family = gsub("^[a-z]__", "", Family)
  )

rare_families <- sd_df_fam %>%
  group_by(Family) %>%
  summarize(Mean_Abundance = mean(Abundance), .groups = "drop") %>%
  filter(Mean_Abundance < 0.01) %>%
  pull(Family)

sd_df_fam <- sd_df_fam %>%
  mutate(Family = ifelse(Family %in% rare_families, "Others < 1%", Family)) %>%
  group_by(Sample, Treatment, Family) %>%
  summarize(Abundance = sum(Abundance), .groups = "drop")

ordered_families <- c(setdiff(unique(sd_df_fam$Family), "Others < 1%"), "Others < 1%")
sd_df_fam$Family <- factor(sd_df_fam$Family, levels = ordered_families)

custom_family_colors <- c(
  "67-14"                  = "#E31A1C", "Bacillaceae"            = "#1F78B4", 
  "Caulobacteraceae"       = "#33A02C", "Chitinophagaceae"       = "#FF7F00", 
  "Devosiaceae"            = "#6A3D9A", "Flavobacteriaceae"      = "#A6CEE3", 
  "Hyphomicrobiaceae"      = "#B2DF8A", "Isosphaeraceae"         = "#FDBF6F", 
  "JG30-KF-CM45"           = "#CAB2D6", "Microbacteriaceae"      = "#FB9A99", 
  "Microtrichaceae"        = "#FFFF99", "Nocardioidaceae"        = "#B15928", 
  "Paenibacillaceae"       = "#8DD3C7", "Pirellulaceae"          = "#BEBADA", 
  "Pseudomonadaceae"       = "#FB8072", "Pseudonocardiaceae"     = "#80B1D3", 
  "Rhizobiaceae"           = "#FDB462", "Rhodobacteraceae"       = "#B3DE69", 
  "Solirubrobacteraceae"   = "#FCCDE5", "Sphingomonadaceae"      = "#BC80BD", 
  "Staphylococcaceae"      = "#CCEBC5", "Thermoactinomycetaceae" = "#FFED6F", 
  "Trueperaceae"           = "#1B9E77", "Xanthomonadaceae"       = "#D95F02", 
  "Others < 1%"            = "darkgray"
)

sd_p_family <- ggplot(sd_df_fam, aes(x = Sample, y = Abundance, fill = Family)) +
  geom_bar(stat = "identity", position = "stack", width = 1, color = NA) +
  facet_grid(~ Treatment, scales = "free_x", space = "free_x") + 
  xlab("Samples") + ylab("Relative Abundance") +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0.01)) +
  scale_fill_manual(values = custom_family_colors) + 
  theme_bw() + 
  theme(
    axis.text.x = element_blank(), axis.ticks.x = element_blank(),
    strip.text = element_text(face = "bold", size = 11),
    legend.position = "right", legend.key.size = unit(0.5, "cm"),
    legend.text = element_text(size = 9), panel.spacing = unit(0.2, "lines")
  ) +
  guides(fill = guide_legend(ncol = 2))

print(sd_p_family)

# ==============================================================================
# STEP 6: VENN DIAGRAM OF SHARED FAMILIES
# ==============================================================================



# 1. Re-melt the family-level phyloseq object to get all raw families 
# (Before the "Others < 1%" grouping was applied in Step 5)
sd_df_venn <- psmelt(sd_ps_fam)

# Clean Family names and handle NAs
sd_df_venn <- sd_df_venn %>%
  mutate(
    Family = ifelse(is.na(Family), "Unclassified", as.character(Family)),
    Family = gsub("^[a-z]__", "", Family)
  )

# 2. Calculate MEAN relative abundance for each family PER Treatment
venn_summary <- sd_df_venn %>%
  group_by(Treatment, Family) %>%
  summarize(Mean_Abundance = mean(Abundance), .groups = "drop")

# 3. Create a list of families present (Mean Abundance > 0) in each Treatment
Treatment_levels <- c("Initial", "Freshwaters", "Saltwater_1x", "Saltwater_2x")

venn_list <- lapply(Treatment_levels, function(trt) {
  venn_summary %>%
    filter(Treatment == trt & Mean_Abundance > 0) %>%
    pull(Family) %>%
    unique()
})
names(venn_list) <- Treatment_levels

# 4. Generate the Venn Diagram
sd_p_venn <- ggVennDiagram(
  venn_list,
  label_alpha = 0,
  label_size = 8,
  # Removes the white background boxes behind the numbers
  set_color = "black"
) +
  scale_fill_gradientn(colors = c("#F7F7F7", "#2166AC", "#FFD700")) +
  labs(title    = "Shared Taxonomic Families Across Treatments", subtitle = "Based on mean relative abundance > 0 per Treatment group") +
  theme(legend.position = "none",
        plot.title      = element_text(face = "bold", size = 12))

print(sd_p_venn)
