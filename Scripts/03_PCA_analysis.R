library(GEOquery)

#=========================================================
# Script: PCA analysis
# Purpose:
#   Visualize dataset-level clustering in the combined
#   reference dataset before batch correction.
#
#   A second PCA includes the external validation dataset
#   only for visualization. The external dataset was not
#   included in model training or batch correction.
#=========================================================

#--------------------Load reference data--------------------

load("data/combined_expr_all_V5_genes.RData")

data_path <- "data/"

gse_ids <- c(
  "GSE202625", "GSE10195", "GSE20129", "GSE23746",
  "GSE27034", "GSE62646", "GSE74144", "GSE123342",
  "GSE182600", "GSE12288", "GSE221911", "GSE218474",
  "GSE103182", "GSE250283"
)

# Load individual datasets to recreate dataset labels
expr_list <- list()

for (gse in gse_ids) {
  
  file_path <- file.path(data_path, paste0(gse, "_expr_genelevel_HGNC.RData"))
  
  if (!file.exists(file_path)) next
  
  tmp_env <- new.env()
  load(file_path, envir = tmp_env)
  
  obj_names <- ls(tmp_env)
  expr_list[[gse]] <- as.matrix(tmp_env[[obj_names[1]]])
}

# Create dataset labels in the same order as the combined matrix
sample_counts <- sapply(expr_list, ncol)
dataset_vector <- rep(names(sample_counts), sample_counts)

# Check that labels match the number of samples
length(dataset_vector) == ncol(expr_combined_all)


#--------------------PCA of reference dataset--------------------

# Remove genes with missing values
expr_clean <- expr_combined_all[complete.cases(expr_combined_all), ]

# Transpose matrix: rows = samples, columns = genes
expr_t <- t(expr_clean)

# Perform PCA
pca <- prcomp(expr_t, scale. = TRUE)

# Calculate variance explained by each principal component
var_explained <- (pca$sdev^2 / sum(pca$sdev^2)) * 100


#--------------------Plot reference PCA--------------------

set.seed(1)

dataset_factor <- factor(dataset_vector)

colors <- rainbow(length(levels(dataset_factor)))
colors <- adjustcolor(colors, alpha.f = 0.8)

par(mar = c(5, 5, 4, 10))
par(xpd = TRUE)

plot(
  pca$x[, 1],
  pca$x[, 2],
  pch = 21,
  bg = colors[dataset_factor],
  col = "black",
  cex = 1.2,
  xlab = paste0("PC1 (", round(var_explained[1], 1), "%)"),
  ylab = paste0("PC2 (", round(var_explained[2], 1), "%)"),
  main = "PCA of reference dataset before batch correction"
)

legend(
  "topright",
  inset = c(-0.12, 0),
  legend = levels(dataset_factor),
  pt.bg = colors,
  pch = 21,
  cex = 0.9,
  bty = "n"
)


#=========================================================
# PCA including external validation dataset
#=========================================================

#--------------------Load external validation dataset--------------------

external_file <- file.path(data_path, "GSE7638_expr_genelevel_HGNC_TEST.RData")

tmp_env <- new.env()
load(external_file, envir = tmp_env)

obj_names <- ls(tmp_env)
expr_external <- as.matrix(tmp_env[[obj_names[1]]])


#--------------------Match genes between reference and external data--------------------

shared_genes <- intersect(rownames(expr_combined_all), rownames(expr_external))

expr_ref_pca <- expr_combined_all[shared_genes, ]
expr_ext_pca <- expr_external[shared_genes, ]

# Ensure identical gene order
expr_ext_pca <- expr_ext_pca[rownames(expr_ref_pca), ]


#--------------------Combine reference and external data for PCA only--------------------

expr_pca_all <- cbind(expr_ref_pca, expr_ext_pca)

dataset_vector_pca <- c(
  dataset_vector,
  rep("GSE7638_External", ncol(expr_ext_pca))
)

# Check that labels match samples
length(dataset_vector_pca) == ncol(expr_pca_all)


#--------------------PCA--------------------

expr_clean <- expr_pca_all[complete.cases(expr_pca_all), ]

expr_t <- t(expr_clean)

pca <- prcomp(expr_t, scale. = TRUE)

var_explained <- (pca$sdev^2 / sum(pca$sdev^2)) * 100


#--------------------Plot PCA with external validation dataset--------------------

set.seed(1)

dataset_factor <- factor(dataset_vector_pca)

colors <- rainbow(length(levels(dataset_factor)))
colors <- adjustcolor(colors, alpha.f = 0.8)

par(mar = c(5, 5, 4, 12))
par(xpd = TRUE)

plot(
  pca$x[, 1],
  pca$x[, 2],
  pch = 21,
  bg = colors[dataset_factor],
  col = "black",
  cex = ifelse(dataset_vector_pca == "GSE7638_External", 1.7, 1.1),
  xlab = paste0("PC1 (", round(var_explained[1], 1), "%)"),
  ylab = paste0("PC2 (", round(var_explained[2], 1), "%)"),
  main = "PCA of reference and external validation dataset"
)

legend(
  "topright",
  inset = c(-0.25, 0),
  legend = levels(dataset_factor),
  pt.bg = colors,
  pch = 21,
  cex = 0.8,
  bty = "n"
)
