# ==============================================================================
# SCRIPT 1: DADA2 PIPELINE, TREE BUILDING, & PHYLOSEQ OBJECT CONSTRUCTION
# ==============================================================================

# ------------------------------------------------------------------------------
# STEP 1: SET UP ENVIRONMENT & DIRECTORIES
# ------------------------------------------------------------------------------
# Set working directory to the Salty_Dogs dataset
#setwd("H:/My Drive/Classes/Cure Lab Fall 2026/dataset/by_groups/Salty_Dogs")

# Load required packages
library(dada2)
library(phyloseq)
library(tidyverse)
library(DECIPHER) # Added for Sequence Alignment
library(phangorn) # Added for Phylogenetic Tree Building

# Create an output directory for the results
sd_out_dir <- "dada2_results_Salty_Dogs"
dir.create(sd_out_dir, showWarnings = FALSE)

# Update the path to point directly to the "data" subfolder
sd_path <- "data" 

# ------------------------------------------------------------------------------
# STEP 2: DADA2 PIPELINE (Filter, Trim, Infer, Merge, Chimera Removal)
# ------------------------------------------------------------------------------
# Get forward and reverse fastq filenames (removed the "_001" requirement)
sd_fnFs <- sort(list.files(sd_path, pattern="_R1.fastq.gz", full.names = TRUE))
sd_fnRs <- sort(list.files(sd_path, pattern="_R2.fastq.gz", full.names = TRUE))

# Extract sample names robustly (e.g., extracts "zr34943_12V4V4")
sd_sample.names <- gsub("_R1.fastq.gz", "", basename(sd_fnFs))

# Define file paths for filtered reads
sd_filtFs <- file.path(sd_path, "filtered", paste0(sd_sample.names, "_F_filt.fastq.gz"))
sd_filtRs <- file.path(sd_path, "filtered", paste0(sd_sample.names, "_R_filt.fastq.gz"))
names(sd_filtFs) <- sd_sample.names
names(sd_filtRs) <- sd_sample.names

# Filter and Trim (adjust truncLen as needed for your sequencing run)
sd_out <- filterAndTrim(sd_fnFs, sd_filtFs, sd_fnRs, sd_filtRs, truncLen=c(240,160),
                        maxN=0, maxEE=c(2,2), truncQ=2, rm.phix=TRUE,
                        compress=TRUE, multithread=FALSE) 

# Learn error rates
sd_errF <- learnErrors(sd_filtFs, multithread=FALSE)
sd_errR <- learnErrors(sd_filtRs, multithread=FALSE)

# Sample Inference
sd_dadaFs <- dada(sd_filtFs, err=sd_errF, multithread=FALSE)
sd_dadaRs <- dada(sd_filtRs, err=sd_errR, multithread=FALSE)

# Merge paired reads
sd_mergers <- mergePairs(sd_dadaFs, sd_filtFs, sd_dadaRs, sd_filtRs, verbose=TRUE)

# Construct sequence table & Remove chimeras
sd_seqtab <- makeSequenceTable(sd_mergers)
sd_seqtab.nochim <- removeBimeraDenovo(sd_seqtab, method="consensus", multithread=FALSE, verbose=TRUE)

#Set path for SILVA database download
sd_silva_path <- "../../silva_nr99_v138.1_train_set.fa.gz"

# Download the database if it doesn't already exist
if (!file.exists(sd_silva_path)) {
  cat("Downloading SILVA v138.1 training database...\n")
  options(timeout = 600)
  download.file(
    url = "https://zenodo.org/record/4587955/files/silva_nr99_v138.1_train_set.fa.gz?download=1",
    destfile = sd_silva_path, mode = "wb"
  )
}

# Assign Taxonomy
sd_taxa <- assignTaxonomy(sd_seqtab.nochim, sd_silva_path, multithread=FALSE)

# ------------------------------------------------------------------------------
# STEP 3.5: GENERATE PHYLOGENETIC TREE
# ------------------------------------------------------------------------------
cat("Aligning sequences and building phylogenetic tree (this may take a few minutes)...\n")

# Get the sequences from the sequence table
sd_seqs <- getSequences(sd_seqtab.nochim)
names(sd_seqs) <- sd_seqs # Set names to the sequences themselves

# Perform Multiple Sequence Alignment
sd_alignment <- AlignSeqs(DNAStringSet(sd_seqs), anchor = NA, verbose = FALSE)

# Convert alignment to phangorn format
sd_phang_align <- phyDat(as(sd_alignment, "matrix"), type = "DNA")

# Compute pairwise distances and build the Neighbor-Joining tree
sd_dm <- dist.ml(sd_phang_align)
sd_treeNJ <- NJ(sd_dm)

# ------------------------------------------------------------------------------
# STEP 4: LOAD METADATA & STANDARDIZE
# ------------------------------------------------------------------------------
# Load the metadata specifically for Supersoakers
sd_meta_path <- "sample.metadata.csv"
sd_meta_df <- read.csv(sd_meta_path, stringsAsFactors = FALSE)

# Handle potential tab-separated isdues
if (ncol(sd_meta_df) == 1) {
  sd_meta_df <- read.csv(sd_meta_path, sep = "\t", stringsAsFactors = FALSE)
}
names(sd_meta_df) <- trimws(names(sd_meta_df))

# Dynamically find the sample ID column and set as row names
sd_id_col <- grep("sample_id|sampleid", names(sd_meta_df), ignore.case = TRUE, value = TRUE)[1]
if (!is.na(sd_id_col)) {
  rownames(sd_meta_df) <- sd_meta_df[[sd_id_col]]
}

# Standardize the 'treatment' column to 'Treatment' (capitalized) for downstream scripts
sd_treat_col <- grep("^treatment$", names(sd_meta_df), ignore.case = TRUE, value = TRUE)[1]
if (!is.na(sd_treat_col)) {
  sd_meta_df$Treatment <- sd_meta_df[[sd_treat_col]]
} else {
  warning("Could not find 'treatment' column in metadata.")
}

# ------------------------------------------------------------------------------
# STEP 5: CONSTRUCT & SAVE PHYLOSEQ OBJECT
# ------------------------------------------------------------------------------
# Build the phyloseq object, now including the phylogenetic tree!
sd_ps <- phyloseq(
  otu_table(sd_seqtab.nochim, taxa_are_rows = FALSE),
  sample_data(sd_meta_df),
  tax_table(sd_taxa),
  phy_tree(sd_treeNJ) # Updated to use the NJ tree
)

cat("\n--- SUPERSOAKERS PHYLOSEQ OBJECT SUMMARY ---\n")
print(sd_ps)

# Save the finalized phyloseq object for Script 2
sd_output_file <- file.path(sd_out_dir, "Supersoakers_phyloseq_obj.rds")
saveRDS(sd_ps, sd_output_file)