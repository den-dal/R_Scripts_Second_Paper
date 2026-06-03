### 1. Install.packages ####
library(phyloseq)
library(dplyr)
library(ggplot2)
library(vegan)
library(ape)
library(Biostrings)

setwd("D:/Marine_Iguanas_Project/MARINE_IGUANAS/SECOND PAPER 2025")
list.files()

### convert csv with sequences into fasta if not done already
library(tidyverse)
library(readr)
list.files()
csv = read_csv("18S_OTUs_Seqs.csv")
writeLines(paste0(">", csv$zOTU, "\n", csv$sequence), "18S_OTUs_Seqs.fasta")

### 2. Import data ####
otu_mat    <- read.table("OTUtable532samples_18S_GPT_01082025.txt", 
                        header = TRUE, row.names = 1, sep = "\t", check.names=FALSE)
dim(otu_mat)
meta_df   <- read.table("metadata_18S_GPT_07102025.txt", 
                        header = TRUE, row.names = 1, sep = "\t", check.names=FALSE)
dim(meta_df)
tax_df      <- read.table("taxonomy_18S_GPT_01082025.txt",   # your taxonomy file
                          header = TRUE, row.names = 1, sep = "\t", check.names=FALSE)
dim(tax_df)

seqs <- readDNAStringSet("18S_OTUs_Seqs.fasta", format="fasta")

### Convert to phyloseq components ####
OTU <- otu_table(as.matrix(otu_mat), taxa_are_rows = TRUE)
SAM <- sample_data(meta_df)
TAX <- tax_table(as.matrix(tax_df))
REFSEQ <- refseq(seqs)

# Create physeq, first without sequences to merge samples
physeq <- phyloseq(OTU, TAX, SAM)
physeq

### 4.Identify and remove low-replicate Locations ####
# Build a small df of sample → Location
sample_info <- data.frame(
  SampleID = sample_names(physeq),
  Location = sample_data(physeq)$Location,
  stringsAsFactors = FALSE
)
# Count samples per Location
loc_counts <- sample_info %>%
  count(Location, name = "n_samples")

# Which Locations have ≥5 samples?
keep_locs <- loc_counts %>%
  filter(n_samples >= 5) %>%
  pull(Location)

# Prune phyloseq to keep only those samples
physeq_filt <- subset_samples(physeq, Location %in% keep_locs)

# (Optional) drop any taxa that now have zero counts
physeq <- prune_taxa(taxa_sums(physeq_filt) > 0, physeq_filt)
physeq
 
### 5. PLOT TREEEEEEEEEEEEEEE####
###Merge all samples from each island together####

phy_island <- merge_samples(physeq, "Island", fun = sum)
sample_data(phy_island) <- data.frame(
  Island = sample_names(phy_island),
  row.names = sample_names(phy_island)
)
phy_island

### Align reference sequences #####

# Incorporate sequences in physeq element
physeq_refseq = merge_phyloseq(phy_island, REFSEQ)
physeq_refseq

# Load DECIPHER
if (!requireNamespace("DECIPHER", quietly=TRUE)) {
  BiocManager::install("DECIPHER")
}
library(DECIPHER)

# Extract sequences and align
seqs <- refseq(physeq_refseq) #changed from: seqs <- refseq(physeq)
alignment <- AlignSeqs(DNAStringSet(seqs), anchor=NA)

# Quick check
alignment[1:5]  # print first 5 aligned sequences

### Infer a phylogenetic tree with phangorn ####
# 5a. Load phangorn
if (!requireNamespace("phangorn", quietly=TRUE)) {
  install.packages("phangorn")
}
library(phangorn)

# 5b. Convert the DECIPHER alignment into a phyDat object
phang.align <- phyDat(as.matrix(alignment), type = "DNA")

# 5c. Estimate a substitution model distance matrix (GTR by default)
dm <- dist.ml(phang.align)

# 5d. Build a neighbor-joining (NJ) tree
treeNJ <- NJ(dm)

# 5e. Optionally midpoint‐root the tree
treeNJ <- midpoint(treeNJ)

# 5f. (Optional) perform a quick ML optimization
fit  <- pml(treeNJ, data = phang.align)
fitGTR <- update(fit, k = 4, inv = 0.2)
fitGTR <- optim.pml(fitGTR,
                    model = "GTR",
                    optInv = TRUE,
                    optGamma = TRUE,
                    rearrangement = "stochastic")

# 5g. Extract the optimized tree
final_tree <- fitGTR$tree

# 5h. Merge into your phyloseq object
physeq_tree <- merge_phyloseq(phy_island, phy_tree(final_tree))

# 5i. Quick plot
plot_tree(physeq_tree,
          ladderize  = "left",
          label.tips = "Phylum",    # or "taxa_names" for OTU IDs
          color = "Island",
          size = "abundance",
          title = "18S OTU Phylogeny (NJ + ML optimized)")

# 5j. collapse OTUs at Phylum level
phy_phylum <- tax_glom(phy_island, taxrank = "Phylum")
phy_subphy <- tax_glom(phy_island, taxrank = "Subphylum")

phy_phylum <- merge_phyloseq(phy_phylum, phy_tree(phy_tree(physeq_tree)))
plot_tree(phy_phylum,
          ladderize   = "left",
          label.tips  = "Phylum",
          color       = "Island",
          size = "abundance",
          title = "18S OTU Phylum tree with samples by island (NJ)")

phy_subphy <- merge_phyloseq(phy_subphy, phy_tree(phy_tree(physeq_tree)))
plot_tree(phy_subphy,
          ladderize   = "left",
          label.tips  = "Subphylum",
          color       = "Island",
          size = "abundance",
          title = "18S OTU Subphylum tree with samples by island (NJ)")

### 6. Plot ABUNDANCES per taxa per island ####
p <- plot_bar(physeq, x= "Island", 
         fill = "Phylum")+
          theme_minimal()

# Remove the black border
p$layers[[1]]$aes_params$colour <- NA
# Print the plot
p

# 6.a Plot RELATIVE ABUNDANCES per taxa per island
# merge your raw counts by Island
physeq_isl <- merge_samples(physeq, "Island")
physeq_isl

physeq_isl_rel <- transform_sample_counts(physeq_isl, function(x) x / sum(x))
round(sample_sums(physeq_isl_rel), 3)

# build the barplot of island‐level relative abundances
p_isl_rel <- plot_bar(physeq_isl_rel,
                      x      = "Sample",    # note: after merge, the sample names ARE the islands
                      fill   = "Phylum")+
                      theme_minimal()

# remove the black borders again
p_isl_rel$layers[[1]]$aes_params$colour <- NA

# relabel the axes
p_isl_rel +
  xlab("Island") +
  ylab("Relative Abundance")

####code for assigning images is not working
# 6.b assign images to certain taxa
install.packages("ggpattern")   # skip if already installed
library(ggpattern)
install.packages("magick")
library(magick)

img_dir <- "D:/Marine_Iguanas_Project/MARINE_IGUANAS/SECOND PAPER 2025"
phylum_imgs <- c(
  "Actinopterygii (fish)" = file.path(img_dir, "algae_fish.jpg"),
  "Chlorophyta"            = file.path(img_dir, "algae_green.jpg"),
  "Rhodophyta"             = file.path(img_dir, "algae_red.png"),
  "Phaeophyceae"           = file.path(img_dir, "algae_brown.jpg")
)
phylum_colors <- c(
  "Crustacea"               = "red",
  "Crustacea (Graspus*)"     = "red",
  "Streptophyta"            = "green",
  "Streptophyta (Batis*)"   = "lightgreen",
  "Streptophyta (Sesuvium*)"= "darkgreen",
  "Cnidaria"  = "royalblue",
  "Hexapoda"  = "royalblue",
  "Porifera"  = "royalblue",
  "Tunicata" = "royalblue"
)
###incomplete code for the images in barplot

### 7. ── Alpha-diversity summary per Island ####
alpha_island <- div_stats %>%
  dplyr::group_by(Island) %>%
  dplyr::summarise(
    n             = dplyr::n(),
    Observed_mean = mean(Observed, na.rm = TRUE),
    Observed_sd   = sd(Observed, na.rm = TRUE),
    Observed_se   = Observed_sd / sqrt(n),
    Shannon_mean  = mean(Shannon, na.rm = TRUE),
    Shannon_sd    = sd(Shannon, na.rm = TRUE),
    Shannon_se    = Shannon_sd / sqrt(n),
    Chao1_mean    = mean(Chao1, na.rm = TRUE),
    Chao1_sd      = sd(Chao1, na.rm = TRUE),
    Chao1_se      = Chao1_sd / sqrt(n),
    .groups = "drop"
  ) %>%
  dplyr::arrange(Island)

print(alpha_island)

# ── Alpha-diversity summary per Location ───────────────────────────────────────
alpha_location <- div_stats %>%
  dplyr::group_by(Location) %>%
  dplyr::summarise(
    n             = dplyr::n(),
    Observed_mean = mean(Observed, na.rm = TRUE),
    Observed_sd   = sd(Observed, na.rm = TRUE),
    Observed_se   = Observed_sd / sqrt(n),
    Shannon_mean  = mean(Shannon, na.rm = TRUE),
    Shannon_sd    = sd(Shannon, na.rm = TRUE),
    Shannon_se    = Shannon_sd / sqrt(n),
    Chao1_mean    = mean(Chao1, na.rm = TRUE),
    Chao1_sd      = sd(Chao1, na.rm = TRUE),
    Chao1_se      = Chao1_sd / sqrt(n),
    .groups = "drop"
  ) %>%
  dplyr::arrange(Location)

print(alpha_location, n = 43)

# ── Alpha-diversity summary per Subspecies ────────────────────────────────────
alpha_subspecies <- div_stats %>%
  dplyr::group_by(Subspecies) %>%
  dplyr::summarise(
    n             = dplyr::n(),
    Observed_mean = mean(Observed, na.rm = TRUE),
    Observed_sd   = sd(Observed, na.rm = TRUE),
    Observed_se   = Observed_sd / sqrt(n),
    Shannon_mean  = mean(Shannon, na.rm = TRUE),
    Shannon_sd    = sd(Shannon, na.rm = TRUE),
    Shannon_se    = Shannon_sd / sqrt(n),
    Chao1_mean    = mean(Chao1, na.rm = TRUE),
    Chao1_sd      = sd(Chao1, na.rm = TRUE),
    Chao1_se      = Chao1_sd / sqrt(n),
    .groups = "drop"
  ) %>%
  dplyr::arrange(Subspecies)

print(alpha_subspecies)

#####hasta aquí tablas de indices
#── 3. Visualize Descriptive stats per group ─────────────────────────────────────────────
# Compute total reads & number of samples per sample
df_stats <- data.frame(
  SampleID     = sample_names(physeq),
  TotalReads   = sample_sums(physeq),
  Island       = sample_data(physeq)$Island,
  Location     = sample_data(physeq)$Location,
  Subspecies   = sample_data(physeq)$Marine_iguana_subspecies
)
# Summaries by Island, Location, Subspecies
desc_island <- df_stats %>%
  group_by(Island) %>%
  summarise(
    n_samples   = n(),
    mean_reads  = mean(TotalReads),
    median_reads= median(TotalReads),
    sd_reads    = sd(TotalReads),
    min_reads   = min(TotalReads),
    max_reads   = max(TotalReads)
  )

desc_loc <- df_stats %>%
  group_by(Location) %>%
  summarise(
    n_samples   = n(),
    mean_reads  = mean(TotalReads),
    median_reads= median(TotalReads),
    sd_reads    = sd(TotalReads),
    min_reads   = min(TotalReads),
    max_reads   = max(TotalReads)
  )

desc_subsp <- df_stats %>%
  group_by(Subspecies) %>%
  summarise(
    n_samples   = n(),
    mean_reads  = mean(TotalReads),
    median_reads= median(TotalReads),
    sd_reads    = sd(TotalReads),
    min_reads   = min(TotalReads),
    max_reads   = max(TotalReads)
  )
# View tables
print(desc_island)
print(desc_loc)
print(desc_subsp)

#── 4. Alpha-diversity patterns by group ────────────────────────────────────────
# Estimate richness/diversity
diversity_df <- estimate_richness(physeq, 
                                  measures = c("Observed", "Shannon", "Chao1"))
# confirm the three columns are there
head(diversity_df)

diversity_df$SampleID <- rownames(diversity_df)

# Merge with sample metadata
div_stats <- diversity_df %>%
  left_join(df_stats, by = "SampleID")

# your fixed palette for islands
island_colors <- c(
  "PINTA"         = "#E41A1C",
  "MARCHENA"      = "#E7298A",
  "GENOVESA"      = "#FFC0CB",
  "ISABELA"       = "#4DAF4A",
  "FERNANDINA"    = "#1B9E77",
  "SANTIAGO"      = "#33FFCC",
  "SANTA_CRUZ"    = "#6B8E23",
  "SANTA_FE"      = "#FFFF33",
  "SAN_CRISTOBAL" = "#0066cc",
  "ESPANOLA"      = "#FF7F00",
  "FLOREANA"      = "#A65628",
  "DARWIN"        = "#999999",
  "WOLF"          = "#984EA3"
)
# your fixed palette for subspecies
subspecies_colors <- c(
  "A_c_sielmanni"     = "#E41A1C",
  "A_c_hayampi"       = "#E7298A",
  "A_c_nanus"         = "#FFC0CB",
  "A_c_cristatus"     = "#1B9E77",
  "A_c_wikelskii"     = "#00FFFF",
  "A_c_hassi"         = "#6B8E23",
  "A_c_trillmichi"    = "#FFFF33",
  "A_c_godzilla"     = "#0066CC",
  "A_c_mertensi"     = "#66CCFF", 
  "A_c_venustissimus" = "#FF7F00",
  "A_c_jeffreysi"    = "#999999"
  )

# example plot
p <- plot_richness(physeq, 
                   x ="Island",
                   measures = c("Chao1", "Shannon"),
                   color = "Island") +
  scale_color_manual(name="Island", values = island_colors) +
  theme_light()+
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none")
print(p)

#islands+subspecies
p <- plot_richness(physeq, 
                   x ="Island",
                   measures = c("Observed", "Chao1", "Shannon"),
                   color = "Marine_iguana_subspecies") +
  scale_color_manual(name="Marine_iguana_subspecies", values = subspecies_colors) +
  theme_light()+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
print(p)



###

plot_richness(physeq, 
              x ="Island",
              measures = c("Chao1", "Shannon"), 
              color= "Island"+
              theme_minimal())

# visualize these results with ggplot
ggplot(div_stats, aes(x = Island, y = Shannon, fill = Island)) +
  geom_boxplot() +
  theme_bw() +
  labs(
    title = "Shannon Diversity across Islands",
    x = "Island",
    y = "Shannon index"
  ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none")

# Boxplots of Shannon by Island, Location, Subspecies
p1 <- ggplot(div_stats, aes(x = Island, y = Shannon)) +
  geom_boxplot() + theme_bw() + 
  labs(title = "Shannon Diversity by Island") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

p2 <- ggplot(div_stats, aes(x = Location, y = Shannon)) +
  geom_boxplot() + theme_bw() + 
  labs(title = "Shannon Diversity by Location") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Make Island a factor with levels matching your palette names
div_stats$Island <- factor(div_stats$Island, levels = names(island_colors))

# (optional) quick mismatch check:
#setdiff(unique(div_stats$Island), names(island_colors))

#p2 <- ggplot(div_stats, aes(x = Location, y = Shannon, fill = Island)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.4, size = 1) +
  facet_wrap(~ Island, scales = "free_x", nrow = 3) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
    legend.position = "none"
  ) +
  labs(title = "Shannon Diversity by Location")

#con los colores correctos de islas
  p2 <- ggplot(div_stats, aes(x = Location, y = Shannon)) +
  geom_boxplot(aes(fill = Island), outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.4, size = 1) +   # points stay neutral
  facet_wrap(~ Island, scales = "free_x", nrow = 3) +
  scale_fill_manual(values = island_colors, drop = FALSE) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
    legend.position = "none"
  ) +
  labs(title = "Shannon Diversity by Location")
print(p2)
--
# all boxes the same size
  div_stats$Island <- factor(div_stats$Island, levels = names(island_colors))

p2 <- ggplot(div_stats, aes(x = Location, y = Shannon)) +
  geom_boxplot(aes(fill = Island), outlier.shape = NA, width = 0.6) +
  geom_jitter(width = 0.15, alpha = 0.4, size = 1) +
  facet_grid(~ Island, scales = "free_x", space = "free_x") +  # <- key change
  scale_fill_manual(values = island_colors, guide = "none") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7)) +
  labs(title = "Shannon Diversity by Location")

--
p3 <- ggplot(div_stats, aes(x = Subspecies, y = Shannon)) +
  geom_boxplot() + theme_bw() + 
  labs(title = "Shannon Diversity by Subspecies") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Print plots
print(p1)
print(p2)
print(p3)

##### Helper to run a Kruskal–Wallis test for a metric ~ group
kw_test <- function(df, metric, group){
  f <- reformulate(group, response = metric)
  out <- kruskal.test(f, data = df)
  data.frame(
    metric   = metric,
    group_by = group,
    statistic= unname(out$statistic),
    df       = unname(out$parameter),
    p_value  = out$p.value,
    stringsAsFactors = FALSE
  )
}
# Run for both metrics across the three grouping factors
kw_results <- dplyr::bind_rows(
  kw_test(div_stats, "Shannon",  "Island"),
  kw_test(div_stats, "Observed", "Island"),
  kw_test(div_stats, "Shannon",  "Location"),
  kw_test(div_stats, "Observed", "Location"),
  kw_test(div_stats, "Shannon",  "Subspecies"),
  kw_test(div_stats, "Observed", "Subspecies")
)
print(kw_results)

# ── Pairwise Wilcoxon (BH) helper ─────────────────────────────────────────────
pairwise_wilcox_df <- function(df, metric, group){
  d <- df %>%
    dplyr::filter(!is.na(.data[[metric]]), !is.na(.data[[group]]))
  
  pw <- pairwise.wilcox.test(
    x      = d[[metric]],
    g      = d[[group]],
    p.adjust.method = "BH",
    exact  = FALSE
  )
  # Convert upper-tri p-value matrix to tidy data frame
  m <- pw$p.value
  out <- as.data.frame(as.table(m), stringsAsFactors = FALSE)
  colnames(out) <- c("group1","group2","p_adj")
  out <- out %>%
    dplyr::filter(!is.na(p_adj)) %>%
    dplyr::mutate(
      metric   = metric,
      group_by = group,
      sig = dplyr::case_when(
        p_adj < 0.001 ~ "***",
        p_adj < 0.01  ~ "**",
        p_adj < 0.05  ~ "*",
        TRUE          ~ ""
      )
    ) %>%
    dplyr::arrange(p_adj)
  out
}

# Run for both metrics across Island, Location, Subspecies
pw_results <- dplyr::bind_rows(
  pairwise_wilcox_df(div_stats, "Shannon",  "Island"),
  pairwise_wilcox_df(div_stats, "Observed", "Island"),
  pairwise_wilcox_df(div_stats, "Shannon",  "Location"),
  pairwise_wilcox_df(div_stats, "Observed", "Location"),
  pairwise_wilcox_df(div_stats, "Shannon",  "Subspecies"),
  pairwise_wilcox_df(div_stats, "Observed", "Subspecies")
)

# View the top contrasts (smallest adjusted p-values first)
head(pw_results, 20)
print(pw_results, 40)
