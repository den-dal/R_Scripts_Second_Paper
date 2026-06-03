install.packages("vegan")
library(vegan)
packageVersion("vegan")
setwd("D:/Marine_Iguanas_Project/MARINE_IGUANAS/SECOND PAPER 2025/rbcL/decontam0.1")  
list.files()
#### 1. READ OTU AND METADATA TABLES----

otu  <- read.table("OTU_table_decon0.1sampleh10_OTUh3.txt",
                         header = TRUE, row.names = 1, sep = "\t", check.names=FALSE)
dim(otu)
head(otu)
metadata   <- read.table("metadata_709samples.txt",
                        header = TRUE, row.names = 1, sep = "\t", check.names=FALSE)
dim(metadata)

#match the samples from otu to the metadata
metadata <- metadata[colnames(otu), , drop = FALSE]
dim(metadata)

taxonomy      <- read.table("taxonomy_rbcL_532_zOTUs.txt",   # your taxonomy file
                          header = TRUE, row.names = 1, sep = "\t", check.names=FALSE)
dim(taxonomy)

#### 2. RAREFACTION CURVES----
rarecurve(t(otu),step=50,cex=1,label = FALSE ,ylab = "No. of zOTus",xlab = "No.of rbcL reads")

#Export rarefaction plot to pdf
dev.copy2pdf(out.type = "pdf")
dev.off()
#rename the pdf
pdf_filename = paste("rarefaction_curves_rbcL_2025.pdf")
file.rename(from = "Rplot.pdf", to = pdf_filename)

#### 3. CORRELATION BETWEEN NUMBER OF SEQS PER SAMPLE AND NUMBER OF OTUs/ASVs----
library(stats)
zOTUs_vs_seqs = read.table("Sumreads&OTUspersample.txt", header = T, check.names = FALSE)
head(zOTUs_vs_seqs)
dim(zOTUs_vs_seqs)

#Spearman Rank Correlation Statistics (Spearman R=)
cor(zOTUs_vs_seqs$Sumreads, zOTUs_vs_seqs$CountOTUs, method = "spearman")

#Get the p-value (here 'rho' is the same as Sperman R value from the previous command)
cor.test(zOTUs_vs_seqs$Sumreads, zOTUs_vs_seqs$CountOTUs, method = "spearman", exact = FALSE)

# If the number of ASVs and number of sequences per sample demonstrate significant correlation, then
# we have to take this into account in our analyses -> 
# either doing rarefaction of the data set or taking the number of sequences per sample as a covariate.
# [this correlation is almost always significant. But in any case, sequencing depth per sample should be comparable]
# 0.00 to 0.19 very weak correlation
# 0.20 to 0.39 weak correlation
# 0.40 to 0.69 moderate correlation
# 0.7 to 0.89 strong correlation
# higher is very strong correlation

#REMEMBER!
#we are considering tag-sequencing or amplicon data. This type of sequence data is compositional, 
#because it does not represent true absolute abundances. The total number of sequences in your dataset is arbitrary 
#(set by sequence depth), thus it is inappropriate to make conclusions about the abundance of a given species or taxa 
#(what was targeted in the sequencing effort).
#It is important to acknowledge this in both your an analysis and interpretation of the data.

#### 4. Rarefy OTU/ASV table to even sequencing depth----
# ! INSPECT THE RAREFACTION CURVES and AVS/OTU TABLE to decide the rarefaction depth

#load libs
library('base')
library('phyloseq')
library('vegan')
packageVersion("phyloseq")

###import OTU table 'as.matrix' for phyloseq package
otumat = as.matrix(as.data.frame(read.table("OTUtable694x296_rbcL_15082025.txt", 
                                            header = TRUE, 
                                            row.names = 1)))

###Convert imported OTU table to phyloseq item
OTU = otu_table(otumat, taxa_are_rows = TRUE)
OTU_physeq = phyloseq(OTU)

###rarefy OTU table to even sequencing depth;
###select depth in option "sample.size = "
raref_tab <- rarefy_even_depth(OTU_physeq, sample.size = 100,
                               rngseed = FALSE, 
                               replace = TRUE, 
                               trimOTUs = TRUE, 
                               verbose = TRUE) 

#originally sample.size = min(sample_sums(OTU_physeq)) --> rarefy to the depth according to sample that has lowest number of seqs

### Write the rarefied OTU table to a file (tab delimited txt file)
OTU_rarefied = as(otu_table(raref_tab), "matrix")
###Convert to data.frame
OTUdf = as.data.frame(OTU_rarefied)
###Write to file
write.table(OTUdf, file = "rbcL_rarefied_OTU_table_20112025.txt", 
            sep = "\t", 
            col.names = NA,
            quote = FALSE)

raref_table=read.table("rbcL_rarefied_OTU_table_20112025.txt",
                       header = T,
                       row.names = 1,
                       check.names = FALSE)

dim(raref_table)
# Extract sample names present in your rarefied phyloseq object
raref_samples <- sample_names(raref_tab)
# Subset metadata to keep only those samples, and reorder
raref_metadata <- metadata[raref_samples, , drop = FALSE]
dim(raref_metadata)
dim(raref_table)

### rarefaction plot per sample for rarefied data set #notworkin
rarecurve(t(raref_table),step=50,cex=1,label = TRUE, ylab = "No.of ASVs",xlab = "No.of rbcL sequences")

zOTUs_vs_seqs = read.table("SumReads_vsOTUs_persample.txt", header = T, check.names = FALSE)
head(zOTUs_vs_seqs)
dim(zOTUs_vs_seqs)

#Spearman Rank Correlation Statistics (Spearman R=) of rarefied table
cor(zOTUs_vs_seqs$Sumreads_persample, zOTUs_vs_seqs$SumOTUs_persample, method = "spearman")

#Get the p-value (here 'rho' is the same as Spearman R value from the previous command) of rarefied table
cor.test(zOTUs_vs_seqs$Sumreads_persample, zOTUs_vs_seqs$SumOTUs_persample, method = "spearman", exact = FALSE)


#### 5. REMOVE SAMPLES  WITH LESS THAN 100 READS ---------------------------------------
# Set minimum number of reads per sample
min_reads <- 100   # change this threshold as needed

# Total reads per sample (columns are samples, rows are OTUs)
sample_reads <- colSums(otu)
# Optional: inspect
summary(sample_reads)
# Samples to keep (>= min_reads)
keep_samples <- names(sample_reads[sample_reads >= min_reads])

# Filter OTU table -> keep only those samples (columns)
otu_filt <- otu[, keep_samples, drop = FALSE]
dim(otu_filt)

# Filter metadata -> keep only those samples (rows)
metadata_filt <- metadata[keep_samples, , drop = FALSE]
dim(metadata_filt)

# Quick checks
head(colnames(otu_filt))
head(rownames(metadata_filt))

# (Optional) confirm same order of samples in both objects
all.equal(keep_samples, colnames(otu_filt))
all.equal(keep_samples, rownames(metadata_filt))

write.table(otu_filt,  "OTUtable_rbcL_min100readspersample.txt",
            sep = "\t", quote = FALSE, col.names = NA)
write.table(metadata_filt, "metadata_rbcL_min100readspersample.txt",
            sep = "\t", quote = FALSE, col.names = NA)

### OPTIONAL: remove locations with less than 3 samples----
loc_counts <- table(metadata$Location)
loc_to_remove <- names(loc_counts[loc_counts < 4])
metadata<- metadata[!metadata$Location %in% loc_to_remove, ]
otu <- otu[, rownames(metadata_filt)]

dim(metadata)
dim(otu)
###
### 4. PERMANOVA test----
#########################
# test the differences between 'treatments/groups' 

###read in OTU table 

#OR RAREFIED table if the table was rarefied
#otu= read.table("rbcL_rarefied_OTU_table_20112025.txt", 
                  # header = TRUE,
                   #row.names = 1, 
                   #check.names = FALSE)

#FOR TESTING ALL SAMPLES:
subset_metadata <- metadata

# OR! FILTERING samples based on specific criteria
# For example, to analyze data only from San Cristobal
subset_metadata <- subset(metadata,  Island == "SANTA_FE")
print(head(subset_metadata))
dim(subset_metadata)
#to analyze data only from year
subset_metadata <- subset(metadata, Year == 2022)
print(head(subset_metadata))
dim(subset_metadata)

# For example, to analyze data only from San Cristobal and year 2020
subset_metadata <- subset(metadata,  Island == "SAN_CRISTOBAL"& Year == 2022)
print(head(subset_metadata))
dim(subset_metadata)
#to analyze data only from a subspecies
subset_metadata <- subset(metadata,  Marine_iguana_subspecies == "A_c_venustissimus")
print(head(subset_metadata))
dim(subset_metadata)

# Filter the zOTUs table accordingly
subset_otu <- otu[, rownames(subset_metadata), drop = FALSE]
dim(subset_otu)
subset_otu <- subset_otu[rowSums(subset_otu) >0, , drop = FALSE]

#### 4.1 Hellinger transformation----or transformation to relative abundances
#First transpose
t_table <- t(subset_otu)

#Hellinger transformation of the OTU/ASV table or subset table(sequence counts transformation prior analyses)
subset_table_hell= decostand(t_table, method = "hellinger")#opcion1

#OOOOOOOOOOR Transform to Relative abundances
#otu_rel <- decostand(t_table, method = "total", MARGIN = 2)
#subset_table_hell <- otu_rel #(opcion2)

###export table after Hellinger transformation for its use in primer
subset_table_t=t(subset_table) # zOTUs in rows, samples in col
write.table(subset_table_t, file = "zOTU_table_rbcLf_primer.txt", 
            sep = "\t", 
            col.names = NA,
            quote = FALSE)
write.table(metadata, file = "metadata_primer.txt", 
            sep = "\t", 
            col.names = NA,
            quote = FALSE)

### 4.2 Compute Bray-Curtis dissimilarity after filtering----
dist_table <- vegdist(subset_table_hell, method = "bray")

adonis2(dist_table ~ Marine_iguana_subspecies,
        data = subset_metadata,
        strata = subset_metadata$Location)

adonis2(dist_table ~ Year,
        data = subset_metadata,
        strata = subset_metadata$Location)

adonis2(dist_table ~ Island,
        data = subset_metadata,
        strata = subset_metadata$Location)

adonis2(dist_table ~ Ecoregion,
        data = subset_metadata,
        strata = subset_metadata$Location)

#STEN: Use location as a random factor, and MI subspecies as a main predictor variable.
library(permute)
perm_loc <- how(blocks = subset_metadata$Location)

adonis2(dist_table ~ Marine_iguana_subspecies,
        data = subset_metadata,
        permutations = perm_loc)

#STEN: use Location as main predictor variable to see the "fine scale differences"

adonis2(dist_table ~ Location,
        data = subset_metadata,
        permutations = 9999)

adonis2(dist_table ~ Marine_iguana_subspecies,
        data = subset_metadata,
        permutations = 9999)

###per factor
PERMANOVA_PER_FACTOR = adonis2(vegdist(subset_table_hell, method = "bray") 
                               ~ Ecoregion, data = subset_metadata, by = "terms")

PERMANOVA_PER_FACTOR
PERMANOVA_PER_FACTOR = adonis2(vegdist(subset_table_hell, method = "bray") 
                               ~ Island, data = subset_metadata, by = "terms")

PERMANOVA_PER_FACTOR
PERMANOVA_PER_FACTOR = adonis2(vegdist(subset_table_hell, method = "bray") 
                               ~ Year, data = subset_metadata, by = "terms")

PERMANOVA_PER_FACTOR
PERMANOVA_PER_FACTOR = adonis2(vegdist(subset_table_hell, method = "bray") 
                               ~ Marine_iguana_subspecies, data = subset_metadata, by = "terms")

PERMANOVA_PER_FACTOR
PERMANOVA_PER_FACTOR = adonis2(vegdist(subset_table_hell, method = "bray") 
                               ~ Location, data = subset_metadata, by = "terms")

PERMANOVA_PER_FACTOR

PERMANOVA = adonis2(vegdist(subset_table_hell, method = "bray") 
                    ~ Island/Location, 
                    subset_metadata, 
             permutations = 9999, 
             by = "terms"
             )
PERMANOVA

adonis2(
  vegdist(subset_table_hell, method = "bray") ~ 
    Ecoregion / Location,
  data = subset_metadata,
  permutations = 9999,
  by = "terms"
)
# Run PERMANOVA
# Check if there is a significant effect of the treatment on the communities
# Variable to check = 'Subspecies' in metadata file
PERMANOVA0 = adonis2(subset_table_hell ~ Ecoregion + Island + Location, subset_metadata, 
                     permutations = 9999, 
                     method = "bray", 
                     by = "terms")
PERMANOVA0 ##to see the results

PERMANOVA0 = adonis2(subset_table_hell ~ Ecoregion + Marine_iguana_subspecies + Location, subset_metadata, 
                     permutations = 9999, 
                     method = "bray", 
                     by = "terms")
PERMANOVA0 ##to see the results

PERMANOVA1 = adonis2(subset_table_hell ~ Marine_iguana_subspecies, subset_metadata, 
                    permutations = 9999, 
                    method = "bray", 
                    by = "terms")
PERMANOVA1 ##to see the results

PERMANOVA2 = adonis2(subset_table_hell ~ Marine_iguana_subspecies + Ecoregion/Island/Location, subset_metadata, 
                    permutations = 9999, 
                    method = "bray", 
                    by = "terms")
PERMANOVA2

PERMANOVA3 = adonis2(subset_table_hell ~ Island + Location, subset_metadata, 
                    permutations = 9999, 
                    method = "bray", 
                    by = "margin")
PERMANOVA3

set.seed(123)
adon_nested <- adonis2(subset_table_hell ~ Island/Location, data = subset_metadata,
                       method = "bray", permutations = 9999, by = "terms")
print(adon_nested)
# Interprets as: Island main effect, then Island:Location (i.e., Location within Island)

adonis2(subset_table_hell ~ Marine_iguana_subspecies + Location, data = subset_metadata, 
        method = "bray", permutations = 9999, by="margin")

#-----# Global within-island test; adjusts for Location (site effect) too
adon_sub_wi <- adonis2(
  subset_table_hell ~ Marine_iguana_subspecies + Location,
  data = metadata,
  method = "bray",
  permutations = 9999,
  strata = metadata$Island,   # permute within each island
  by = "margin"               # marginal (Type III–like) tests
)
print(adon_sub_wi)


#plot permuted F-values
densityplot(permustats(PERMANOVA2))

####DISPERSION----

#permanova is not assumption free, so we also need to check for similar dispersion

### check the PERMANOVA assumption, assumption of homogeneity ###
###we first calculate the distances between samples
###As our data are basically abundance-based data, we have to calculate Bray-Curtis
###distances between samples instead of Euclidean distances. So:

dist_table = vegdist(subset_table_hell, method= "bray")
#subset_metadata <- metadata

###calculate multivariate dispersions----
mode <- betadisper(dist_table, subset_metadata$Ecoregion)
mods <- betadisper(dist_table, subset_metadata$Marine_iguana_subspecies)
modi <- betadisper(dist_table, subset_metadata$Island)
modl <- betadisper(dist_table, subset_metadata$Location)
mody <- betadisper(dist_table, subset_metadata$Year)

## Plot the groups and distances to centroids on the
## first two PCoA axes
plot(mode, main = "Dispersion plot", ellipse = TRUE, hull = FALSE, conf = 0.9) # 90% data ellipse
plot(mods, main = "Dispersion plot", ellipse = TRUE, hull = FALSE, conf = 0.9) # 90% data ellipse
plot(modi, main = "Dispersion plot", ellipse = TRUE, hull = FALSE)# 1 sd data ellipse
plot(modl, main = "Dispersion plot", ellipse = TRUE, hull = FALSE, conf = 0.9) # 90% data ellipse
plot(mody, main = "Dispersion plot", ellipse = TRUE, hull = FALSE, conf = 0.9)
####perform anova
anova(mode)
anova(mods)
anova(modi)
anova(modl)
anova(mody)
#### Permutation test
permutest(mode, permutations = 9999)
permutest(mods, permutations = 9999)
permutest(modi, permutations = 9999)
permutest(modl, permutations = 9999)
permutest(mody, permutations = 9999)
permutest(mod2, pairwise = TRUE, permutations=9999)

# if P val is larger than 0.05, then OK! 
# Otherwise the PERMANOVA difference may be due to variability in dispersion between groups

#Betadisper first calculates the average distance of group members to the group
#centroid in multivariate space (generated by a distance matrix). Then, an ANOVA is
#done to test if the dispersions (variances) of groups are different.

# Define unique colors for each subspecies
subspecies_colors <- rainbow(length(unique(metadata$Marine_iguana_subspecies)))

# Create the boxplot with different colors for each subspecies
boxplot(mod1, 
        main = "Beta Dispersion Across Marine Iguana Subspecies 2022", 
        col = subspecies_colors, 
        las = 1.8, 
        xlab = "", 
        ylab = "Distance to Centroid")
boxplot(mod2, 
        main = "Beta Dispersion Across Sampling Locations 2022", 
        col = subspecies_colors, 
        las = 2, 
        xlab = "", 
        ylab = "Distance to Centroid")

# Add a legend
#legend("topright", 
       #legend = unique(metadata$Marine_iguana_subspecies), 
      # fill = subspecies_colors, 
       #border = "black", 
      # cex = 0.8, 
      # bty = "n", 
       #title = "Subspecies")

library(vegan)
library(pairwiseAdonis)

#check the paiwise adonis 2
pairwise.adonis2(subset_table_hell ~ Marine_iguana_subspecies, 
                 data = subset_metadata, 
                 method = "bray", 
                 p.adjust.m = "bonferroni")

pairwise.adonis2(subset_table_hell ~ Location, 
                 data = subset_metadata, 
                 method = "bray", 
                 p.adjust.m = "bonferroni")

############################################################
### Pairwise PERMANOVA----
############################################################
install.packages('devtools')
library(devtools)
install_github("pmartinezarbizu/pairwiseAdonis/pairwiseAdonis") #install pairwiseAdonis
library(pairwiseAdonis)

#Hellinger transformation of the OTU/ASV table (sequence counts transformation prior analyses)
PW_PERMANOVA = pairwise.adonis(subset_table_hell, 
                               subset_metadata$Marine_iguana_subspecies, 
                               perm = 9999)  #default sim.method is "bray"
PW_PERMANOVA #print results

PW_PERMANOVA2 = pairwise.adonis(subset_table_hell, subset_metadata$Ecoregion, perm = 9999)  #default sim.method is "bray"
PW_PERMANOVA2 #print results

PW_PERMANOVA3 = pairwise.adonis(subset_table_hell, subset_metadata$Island, perm = 9999)  #default sim.method is "bray"
PW_PERMANOVA3 #print results

PW_PERMANOVA4 = pairwise.adonis(subset_table_hell, subset_metadata$Location, perm = 9999)  #default sim.method is "bray"
PW_PERMANOVA4 #print results

############
### PLOTS----
############

###1. PCoA plot
if(!requireNamespace("BiocManager")){
  install.packages("BiocManager")
}
BiocManager::install("phyloseq")
devtools::install_github("joey711/phyloseq")
install.packages("devtools")

library(ggplot2)
library(phyloseq)
library(decontam)

subset_metadata$Year <- as.factor(subset_metadata$Year)
str(subset_metadata$Year)
str(subset_metadata$Island)

#using Hellinger transformed table
table_hell_phy = otu_table(t(subset_table_hell), 
                           taxa_are_rows = T)

#load metadata for phyloseq package
metadata_phy = sample_data(subset_metadata)

#merge OTU table and metadata as phyloseq object
table_env_physeq = phyloseq(table_hell_phy, metadata_phy)

# generating and visualizing the PCoA plot with phyloseq
pcoa_plot <- ordinate(table_hell_phy, 
                      method = "PCoA", 
                      distance = "bray")

# draw the plot with ggplot2
PCoA_elipse <- plot_ordination(table_env_physeq, pcoa_plot, 
                               
                               color = "Island",
                               ) + 
  geom_point(size = 3) + 
  ggtitle("PCoA") + 
  theme_bw()

print(PCoA_elipse)
PCoA_elipse+stat_ellipse()

##loc levels

##loc

#Examine more PCoA axes # axes 1 and 3
PCoA_elipse_13 <- plot_ordination(table_env_physeq, pcoa_plot, 
                                  color = "Marine_iguana_subspecies",
                                  shape = "Location", 
                                  axes = c(1, 3)) + 
  geom_point(size = 3) + 
  ggtitle("PCoA (Axes 1 and 3)") + 
  theme_bw()

print(PCoA_elipse_13)
PCoA_elipse_13 + stat_ellipse()

#axes 2 and 3

PCoA_elipse_23 <- plot_ordination(table_env_physeq, pcoa_plot, color = "Island", axes = c(2, 3)) + 
  geom_point(size = 3) + 
  ggtitle("PCoA (Axes 2 and 3)") + 
  theme_bw()

print(PCoA_elipse_23)
PCoA_elipse_23 + stat_ellipse()

#Plot PCoA of islands
PCoA_elipse_island <- plot_ordination(table_env_physeq, pcoa_plot, color = "Island") + 
  geom_point(size = 3) + 
  ggtitle("PCoA") + 
  theme_bw() 

print(PCoA_elipse_island)
PCoA_elipse+stat_ellipse()

#visualize how much variance each axis explains
#extract eigenvalues and plot the variance

# Extract eigenvalues
eigenvalues <- pcoa_plot$values$Eigenvalues
variance_explained <- eigenvalues / sum(eigenvalues) * 100

# Create a bar plot of variance explained
variance_data <- data.frame(Axis = 1:length(variance_explained), Variance = variance_explained)
ggplot(variance_data, aes(x = Axis, y = Variance)) +
  geom_bar(stat = "identity") +
  ggtitle("Variance Explained by PCoA Axes") +
  xlab("PCoA Axis") +
  ylab("Variance Explained (%)") +
  theme_minimal()

#Enhanced Plotting with ggplot2
library(phyloseq)
library(ggplot2)

#not working start
# Extract ordination scores
ordination_scores <- as.data.frame(vegan::scores(pcoa_plot))
ordination_scores$Subspecies <- as.factor(sample_data(table_env_physeq)$Subspecies)

# Plot Axes 1 and 2
ggplot(ordination_scores, aes(x = Axis.1, y = Axis.2, color = Marine_iguana_subspecies)) +
  geom_point(size = 3) +
  stat_ellipse() +
  ggtitle("PCoA (Axes 1 and 2)") +
  theme_bw() +
  xlab(paste0("Axis 1 (", round(variance_explained[1], 2), "%)")) +
  ylab(paste0("Axis 2 (", round(variance_explained[2], 2), "%)"))

# Plot Axes 1 and 3
ggplot(ordination_scores, aes(x = Axis.1, y = Axis.3, color = Marine_iguana_subspecies)) +
  geom_point(size = 3) +
  stat_ellipse() +
  ggtitle("PCoA (Axes 1 and 3)") +
  theme_bw() +
  xlab(paste0("Axis 1 (", round(variance_explained[1], 2), "%)")) +
  ylab(paste0("Axis 3 (", round(variance_explained[3], 2), "%)"))

# Extract ordination scores if pcoa_plot is an ordination object
ordination_scores <- as.data.frame(pcoa_plot$vectors)  # If pcoa_plot has ordination scores
# Extract sample data
sample_data_df <- as.data.frame(sample_data(table_env_physeq))
# Combine ordination scores with sample metadata
ordination_scores <- cbind(ordination_scores, sample_data_df)

# Define a function to plot specified axes
plot_pcoa_axes <- function(ordination_scores, x_axis, y_axis) {
  ggplot(ordination_scores, aes_string(x = x_axis, y = y_axis, color = "Marine_iguana_subspecies")) +
    geom_point(size = 3) +
    stat_ellipse() +
    ggtitle(paste("PCoA (Axes", gsub("Axis.", "", x_axis), "and", gsub("Axis.", "", y_axis), ")")) +
    theme_bw() +
    xlab(paste(x_axis)) +
    ylab(paste(y_axis))
}

# Plot Axes 1 and 2
print(plot_pcoa_axes(ordination_scores, "Axis.1", "Axis.2"))

# Plot Axes 1 and 3
print(plot_pcoa_axes(ordination_scores, "Axis.1", "Axis.3"))

# Plot Axes 2 and 3
print(plot_pcoa_axes(ordination_scores, "Axis.2", "Axis.3"))

#not working end

####3D plot (it works!)

library(plotly)

plot_3d <- plot_ly(ordination_scores, x = ~Axis.1, y = ~Axis.2, z = ~Axis.3, color = ~ Marine_iguana_subspecies) %>%
  add_markers(size = 3) %>%
  layout(scene = list(xaxis = list(title = 'Axis 1'),
                      yaxis = list(title = 'Axis 2'),
                      zaxis = list(title = 'Axis 3')))

plot_3d

# Install packages if not already installed
if (!requireNamespace("dplyr", quietly = TRUE)) install.packages("dplyr")
if (!requireNamespace("magrittr", quietly = TRUE)) install.packages("magrittr")
if (!requireNamespace("plotly", quietly = TRUE)) install.packages("plotly")
if (!requireNamespace("phyloseq", quietly = TRUE)) install.packages("phyloseq")

# Load necessary libraries
library(dplyr)
library(magrittr)
library(plotly)
library(phyloseq)

# Assuming `table_env_physeq` is your phyloseq object
# Calculate PCoA
ordination <- ordinate(table_env_physeq, method = "PCoA", distance = "bray")

# Extract ordination scores for plotting
ordination_scores <- as.data.frame(ordination$vectors)
sample_data_df <- as.data.frame(sample_data(table_env_physeq))
ordination_scores <- cbind(ordination_scores, sample_data_df)

# Plot the PCoA in 3D
plot_3d <- plot_ly(ordination_scores, 
                   x = ~Axis.1, 
                   y = ~Axis.2, 
                   z = ~Axis.3, 
                   color = ~Marine_iguana_subspecies) %>%
  add_markers(size = 3) %>%
  layout(scene = list(xaxis = list(title = 'Axis 1'),
                      yaxis = list(title = 'Axis 2'),
                      zaxis = list(title = 'Axis 3')))

# Print the plot
plot_3d

#####wow1

# Load ggplot2
library(ggplot2)

# Define a function to plot specified axes
plot_pcoa_axes <- function(ordination_scores, x_axis, y_axis) {
  ggplot(ordination_scores, aes_string(x = x_axis, y = y_axis, color = "Marine_iguana_subspecies")) +
    geom_point(size = 3) +
    stat_ellipse() +
    ggtitle(paste("PCoA (Axes", gsub("Axis.", "", x_axis), "and", gsub("Axis.", "", y_axis), ")")) +
    theme_bw() +
    xlab(paste(x_axis)) +
    ylab(paste(y_axis))
}

# Plot Axes 1 and 2
print(plot_pcoa_axes(ordination_scores, "Axis.1", "Axis.2"))

# Plot Axes 1 and 3
print(plot_pcoa_axes(ordination_scores, "Axis.1", "Axis.3"))

# Plot Axes 2 and 3
print(plot_pcoa_axes(ordination_scores, "Axis.2", "Axis.3"))


#######wow2

#edit figure with ggplot as you like (http://r-statistics.co/Complete-Ggplot2-Tutorial-Part1-With-R-Code.html)
#ggplot2 pdf manual -> https://cran.r-project.org/web/packages/ggplot2/ggplot2.pdf

### 2. NMDS plot
nmds_plot <- ordinate(table_hell_phy, 
                      method = "NMDS", 
                      distance = "bray")

#check the NMDS stress 
nmds_plot$stress

# draw the plot with ggplot2
NMDS_elipse <- plot_ordination(table_env_physeq, nmds_plot, color = "Marine_iguana_subspecies") + 
  geom_point(size = 3)+
  ggtitle("NMDS")+
  theme_bw()

print(NMDS_elipse)
NMDS_elipse+stat_ellipse()

#####islands
NMDS_elipse <- plot_ordination(table_env_physeq, nmds_plot, color = "Island") + 
  geom_point(size = 3)+
  ggtitle("NMDS")+
  theme_bw()

print(NMDS_elipse)

NMDS_elipse+stat_ellipse()

#####################################
#####NICHE OVERLAP----
#######################################

install.packages("spaa")
library(spaa)
## to use niche overlap in the spaa package, a data matrix with each column for species 
####and each row for each plot? I dont know what they men with plot...

dim(subset_table_hell)
mat <- t(subset_table_hell)

#Collapse samples into populations
pop_vec  <- subset_metadata$Population
pop_vec  <- subset_metadata$Marine_iguana_subspecies

# Sum samples within each Population (rows = genera, cols = Populations)
pop_mat <- t(rowsum(t(mat), group = pop_vec))

?niche.overlap
?spaa
# If your file has Genus in rows and Locations in columns (as its name suggests),
# transpose so rows = locations, cols = genera (needed to compare locations):
#mat <- t(mat)

ov <- niche.overlap(pop_mat, method="schoener")
ov_mat <- as.matrix(ov)

write.csv(ov_mat, "niche_overlap_schoener2022_otuspersubs16042026.csv", row.names = TRUE)

####or use only presence/absence
table_binary <- ifelse(table_ASVs_subspecies >0,1,0)
niche.overlap(table_binary, method="schoener")

####or use table hellinger transformed
table_ASV_subs_hell <- decostand(t(table_ASVs_subspecies),"hell")
#but transpose the table back
niche.overlap(t(table_ASV_subs_hell), method="schoener")


#bray curtis
dist_table <- vegdist(subset_table_hell, method = "bray")

# If you want a full matrix:
bray_mat <- as.matrix(dist_table)
write.table(bray_mat,
            file = "BrayCurtis_OTU_by_Population2022_26112025.txt",
            sep = "\t", quote = FALSE, col.names = NA)

###NICHE OVERLAP GRAPH

install.packages("corrplot")
library(corrplot)

# make sure it is a matrix
niche_overlap <- read.csv("niche_overlap_schoener2022_otuspersubs16042026_diag1.csv",
                          row.names = 1,
                          check.names = FALSE)
overlap_mat <- as.matrix(niche_overlap)

# optional: check
dim(overlap_mat)
rownames(overlap_mat)
colnames(overlap_mat)

# plot opcion 1
corrplot(overlap_mat,
         method = "circle",
         type = "lower",
         diag = FALSE,
         tl.col = "black",
         tl.cex = 0.9,
         tl.srt = 45,
         cl.pos = "n",
         col = colorRampPalette(c("red", "pink", "white", "grey70", "blue","black"))(200),
         cex.cor = 1.8)

#plot opcion 2

library(ggplot2)
library(reshape2)

# read matrix correctly
niche_overlap <- read.csv(
  "niche_overlap_schoener2022_otuspersubs16042026_diag1.csv",
  row.names = 1,
  check.names = FALSE)
# convert to numeric matrix
overlap_mat <- as.matrix(niche_overlap)
mode(overlap_mat) <- "numeric"

# check
dim(overlap_mat)
isSymmetric(overlap_mat)
range(overlap_mat, na.rm = TRUE)

# convert matrix to long format
df <- melt(overlap_mat, varnames = c("Subspecies1", "Subspecies2"), value.name = "Overlap")

# keep only lower triangle (without diagonal)
df$row_id <- match(df$Subspecies1, rownames(overlap_mat))
df$col_id <- match(df$Subspecies2, colnames(overlap_mat))
df_lower <- subset(df, row_id > col_id)

# transform values ONLY for circle size to make differences more visible
# try ^3 first; if still too similar, change to ^4
df_lower$Overlap_size <- df_lower$Overlap^3

# keep the order from the matrix
df_lower$Subspecies1 <- factor(df_lower$Subspecies1, levels = rownames(overlap_mat))
df_lower$Subspecies2 <- factor(df_lower$Subspecies2, levels = colnames(overlap_mat))
# remove "A_c_" from labels
levels(df_lower$Subspecies1) <- gsub("A_c_", "", levels(df_lower$Subspecies1))
levels(df_lower$Subspecies2) <- gsub("A_c_", "", levels(df_lower$Subspecies2))

# plot
p <- ggplot(df_lower, aes(x = Subspecies2, y = Subspecies1)) +
  geom_tile(fill = "white", color = "grey80", linewidth = 0.4) +
  geom_point(aes(size = Overlap_size, fill = Overlap),
             shape = 21, color = "black", stroke = 0.3) +
  #SIZE LEGEND
  scale_size_continuous(
    range = c(1, 20),
    breaks = c(0.2^3, 0.4^3, 0.6^3, 0.8^3),   # transformed values
    labels = c("0.2", "0.4", "0.6", "0.8"),   # real Schoener values
    name = "Schoener\n(size)"
  ) +
  #COLOR LEGEND
  scale_fill_gradient(
    low = "white",
    high = "black",
    limits = c(0, 1),
    name = "Schoener\nindex"
  ) +
  coord_equal() +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    axis.title = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    axis.text.y = element_text(),
    legend.position = "right"
  )

p

#acaba opcion2
##################################
### indicator species analyses ----
##################################
#load lib
install.packages("indicspecies")
library(indicspecies)
packageVersion("indicspecies")

#Check documentation here -> https://cran.r-project.org/web/packages/indicspecies/vignettes/IndicatorSpeciesAnalysis.html

# OTU table for indicspecies analyses: OTUs are in columns, samples are in rows!
# table_hell or subset_table_hell (formed above) are in suitable format

table=read.table("rbcL_zOTUs_genera.txt", 
                 header = T,
                 row.names = 1,
                 check.names = FALSE)
head(table)[1:2,]
dim(table)

#Define groups as based on the data from metadata file
#SORT METADATA FILE so that 'sample treatments' are grouped together (needed for later indicspecies analyses)
# e.g. first 28 rows (samples) are from godzilla and the following from mertensi
metadata = read.table("metadata2022.txt",
                      header = T,
                      row.names = 1,
                      check.names = FALSE)
head(metadata)
dim(metadata)

groups2022 = c(rep("A_c_jeffreysi", 36),
           rep("A_c_venustissimus", 117),
           rep("A_c_cristatus",	166),
           rep("A_c_nanus",	32),
           rep("A_c_hayampi",	45),
           rep("A_c_sielmanni",	20),
           rep("A_c_wikelskii",	40),
           rep("A_c_hassi",	41),
           rep("A_c_trillmichi",	40),
           rep("A_c_mertensi",	43),
           rep("A_c_godzilla",	11))


#Sort the OTU table as based on metadata file, so match the grouping for the analyses
reorder_indexes <- match(rownames(metadata), rownames(subset_table_hell))

# Reorder the OTU table to have the sample names in the same order as the metadata data frame
table_ordered  <- subset_table_hell[reorder_indexes, ]

# Confirm that the order now matches
all(rownames(table_ordered) == rownames(metadata))

#Check if the sample names match between OTU table and metadata
rownames(table_ordered)
rownames(metadata)

#Write to file if needed
write.table(table_ordered, file = "rbcL_table_ordered.txt", 
            sep = "\t", 
            col.names = NA,
            quote = FALSE)

#if not hellinger transformed:
#Hellinger transformation of the table_ordered for the analyses
table_ordered_hell = decostand(t(table_ordered),"hell") 


###Indicator species analysis using multipatt
indval_results = multipatt(table_ordered, 
                           groups2022, 
                           control = how(nperm = 9999))

#basic summary of the results
#List of ASVs/OTUs associated to each group
summary(indval_results)

# Optionally, plot results to visualize significant associations
plot(indval_results)

#Examining the indicator value components
summary(indval_results, indvalcomp = TRUE)
# A = the probability value (0-1) that the ASV/OTU belongs to the target site group.
# Value of 1 means that this ASV/OTU in found ONLY in this group.
# This conditional probability is called the specificity.

# B = the probability of finding the species in sites belonging to the site group.
# Values of 1 means that all samples in this group contains this ASV/OTU. 
# This second conditional probability is called the fidelity or sensitivity.

#write the results to a file "indicspecies.results.txt"
capture.output(summary(indval_results, indvalcomp=TRUE), file = "indicspecies.results.txt")

#Find ubiquitous taxa, 
# if p value = NA then its ubiquitous (i.e. found everywhere)
write.table(indval_results$sign, file = "ubiquitous_taxa.txt", sep = "\t") 
