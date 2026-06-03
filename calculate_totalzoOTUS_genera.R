#in case only 2022
metadata <- subset_metadata
otu <- subset_otu

## --- check alignment first ---
all(colnames(otu) %in% rownames(metadata))   # should be TRUE
all(rownames(otu) %in% rownames(taxonomy))   # should be TRUE

## keep same order
metadata <- metadata[colnames(otu), , drop = FALSE]
taxonomy <- taxonomy[rownames(otu), , drop = FALSE]

## name of the grouping column
subsp <- metadata$Marine_iguana_subspecies

## convert otu table to presence/absence
otu_pa <- otu > 0

## -----------------------------
## 1. NUMBER OF zOTUs PER SUBSPECIES
## -----------------------------
# for each subspecies, count how many zOTUs are present in at least one sample
zotus_per_subspecies <- sapply(split(seq_along(subsp), subsp), function(idx) {
  sum(rowSums(otu_pa[, idx, drop = FALSE]) > 0)
})

zotus_per_subspecies <- data.frame(
  Subspecies = names(zotus_per_subspecies),
  n_zOTUs = as.integer(zotus_per_subspecies),
  row.names = NULL
)

zotus_per_subspecies


## -----------------------------
## 2. NUMBER OF GENERA PER SUBSPECIES
## -----------------------------
genera_per_subspecies <- sapply(split(seq_along(subsp), subsp), function(idx) {
  present_zotus <- rowSums(otu_pa[, idx, drop = FALSE]) > 0
  genera <- taxonomy$Genus[present_zotus]
  genera <- genera[!is.na(genera) & genera != ""]
  length(unique(genera))
})

genera_per_subspecies <- data.frame(
  Subspecies = names(genera_per_subspecies),
  n_Genera = as.integer(genera_per_subspecies),
  row.names = NULL
)

genera_per_subspecies


## -----------------------------
## 3. COMBINED TABLE
## -----------------------------
summary_subspecies <- merge(zotus_per_subspecies, genera_per_subspecies, by = "Subspecies")
summary_subspecies

## optional: save
write.table(summary_subspecies,
            "zOTUs_and_genera_per_subspecies.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)