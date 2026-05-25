library(GEOquery)
library(readxl)
library(HGNChelper)

#=========================================================
# Script: Preprocessing GEO datasets
# Purpose:
#   This script preprocesses individual GEO datasets into
#   gene-level expression matrices with HGNC-approved gene symbols.
#
#   Separate workflows are shown for:
#   1. RNA-seq count matrices
#   2. Microarray expression data
#
# Output:
#   One RData file per dataset:
#   <GSE_ID>_expr_genelevel_HGNC.RData
#=========================================================



# ----------RNA-seq dataset preprocessing; Example dataset: GSE221911----------

gse_id <- "GSE221911"

# Download supplementary files from GEO
getGEOSuppFiles(gse_id, makeDirectory = TRUE)

# Read RNA-seq raw count matrix
counts <- read_excel("GSE221911/GSE221911_Illumina_raw_read_count_177_pt.xlsx")

# Inspect the imported data
dim(counts)
head(counts[, 1:5])
colnames(counts)[1:10]

# Remove first row if it contains extra header information
counts <- counts[-1, ]

# Rename annotation columns
colnames(counts)[1] <- "Gene"
colnames(counts)[2] <- "Length"

# Extract gene names
gene <- as.character(counts$Gene)

# Remove invalid or missing gene names
gene[gene == ""] <- NA
gene[gene == "---"] <- NA

# Create expression matrix by removing non-expression columns
expr_matrix <- as.matrix(counts[, -c(1, 2)])
mode(expr_matrix) <- "numeric"

# Add gene names as row names
rownames(expr_matrix) <- gene

# Remove rows without valid gene names
valid <- !is.na(rownames(expr_matrix))
expr_matrix <- expr_matrix[valid, ]

# Aggregate duplicated genes by mean expression
expr_matrix <- rowsum(expr_matrix, group = rownames(expr_matrix)) /
  as.vector(table(rownames(expr_matrix)))

# Inspect expression values before transformation
range(expr_matrix)
summary(expr_matrix[, 1])

# Log2-transform RNA-seq counts to reduce scale differences
expr_matrix <- log2(expr_matrix + 1)

# Remove low-expression genes to reduce noise
# Keeps genes with log2 expression > 1 in at least 20% of samples
keep <- rowMeans(expr_matrix > 1) > 0.2
expr_matrix <- expr_matrix[keep, ]


#--------------------HGNC gene symbol correction--------------------

# Check and update gene symbols to HGNC-approved symbols
gene_checked <- checkGeneSymbols(rownames(expr_matrix))

# Count how many symbols were corrected
sum(gene_checked$x != gene_checked$Suggested.Symbol, na.rm = TRUE)

# Replace old symbols with suggested HGNC symbols
rownames(expr_matrix) <- gene_checked$Suggested.Symbol

# Remove genes without valid HGNC symbols
valid <- !is.na(rownames(expr_matrix))
expr_matrix <- expr_matrix[valid, ]

# Re-aggregate genes that became duplicated after HGNC correction
expr_matrix <- rowsum(expr_matrix, group = rownames(expr_matrix)) /
  as.vector(table(rownames(expr_matrix)))

# Final quality checks
dim(expr_matrix)
sum(duplicated(rownames(expr_matrix)))
sum(is.na(expr_matrix))

# Save processed gene-level expression matrix
save(expr_matrix, file = paste0(gse_id, "_expr_genelevel_HGNC.RData"))





#----------Microarray dataset preprocessing; Example dataset: GSE12288----------

gse_id <- "GSE12288"

# Download GEO expression matrix
# Some GEO datasets contain several platforms, so this returns a list
gse_list <- getGEO(gse_id, GSEMatrix = TRUE)

# Select the relevant platform
gse <- gse_list[[1]]

# Check platform annotation ID
annotation(gse)

# Extract probe-level expression matrix
expr_matrix <- exprs(gse)

# Inspect expression value range
summary(expr_matrix)

# Log2-transform only if values suggest the data are not already log-scaled
if (max(expr_matrix, na.rm = TRUE) > 100) {
  expr_matrix <- log2(expr_matrix + 1)
}

# Load platform annotation table
gpl <- getGEO("GPL96")
gpl_table <- Table(gpl)

# Inspect annotation columns
colnames(gpl_table)

# Extract gene symbols from platform annotation
# This column name may need to be changed depending on the platform
gene_col <- as.character(gpl_table$`Gene Symbol`)

# Remove empty gene symbols
gene_col[gene_col == ""] <- NA

# If probes map to multiple genes, keep the first listed symbol
gene_col <- sapply(strsplit(gene_col, " /// "), `[`, 1)

# Match expression probe IDs to platform annotation
probe_ids <- as.character(rownames(expr_matrix))
gpl_ids <- as.character(gpl_table$ID)

match_idx <- match(probe_ids, gpl_ids)
gene <- gene_col[match_idx]

# Check that gene vector matches expression matrix rows
length(gene)
nrow(expr_matrix)

# Remove probes without valid gene annotation
valid <- !is.na(gene) & gene != "" & gene != "---"

expr_matrix <- expr_matrix[valid, ]
gene <- gene[valid]

# Aggregate multiple probes mapping to the same gene by mean expression
expr_matrix <- rowsum(expr_matrix, group = gene) /
  as.vector(table(gene))

# Check resulting gene-level matrix
dim(expr_matrix)


#--------------------HGNC gene symbol correction--------------------

# Check and update gene symbols to HGNC-approved symbols
gene_checked <- checkGeneSymbols(rownames(expr_matrix))

# Count corrected gene symbols
sum(gene_checked$x != gene_checked$Suggested.Symbol, na.rm = TRUE)

# Replace with approved symbols
rownames(expr_matrix) <- gene_checked$Suggested.Symbol

# Remove genes without valid HGNC symbols
valid <- !is.na(rownames(expr_matrix))
expr_matrix <- expr_matrix[valid, ]

# Re-aggregate duplicated genes after HGNC correction
expr_matrix <- rowsum(expr_matrix, group = rownames(expr_matrix)) /
  as.vector(table(rownames(expr_matrix)))

# Final quality checks
dim(expr_matrix)
sum(duplicated(rownames(expr_matrix)))
sum(is.na(expr_matrix))

# Save processed gene-level expression matrix
save(expr_matrix, file = paste0(gse_id, "_expr_genelevel_HGNC.RData"))









