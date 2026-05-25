library(GEOquery)
library(sva)

#=========================================================
# Script: Batch correction with ComBat
# Purpose:
#   Creates dataset and disease status vectors for the
#   combined reference dataset and applies ComBat batch
#   correction using disease status as a covariate.
#
# Output:
#   V5_ready_for_combat.RData
#   V5_combat_full_with_covariate.RData
#=========================================================


#--------------------Load combined reference dataset--------------------

data_path <- "data/"
results_path <- "results/"

load(file.path(data_path, "combined_expr_all_V5_genes.RData"))

combined_expr <- expr_combined_all

dim(combined_expr)


#--------------------Load individual datasets for metadata--------------------

gse_ids <- c(
  "GSE202625", "GSE10195", "GSE20129", "GSE23746",
  "GSE27034", "GSE62646", "GSE74144", "GSE123342",
  "GSE182600", "GSE12288", "GSE221911", "GSE218474",
  "GSE103182", "GSE250283"
)

expr_list <- list()

for (gse in gse_ids) {
  
  file_path <- file.path(data_path, paste0(gse, "_expr_genelevel_HGNC.RData"))
  
  if (!file.exists(file_path)) {
    cat("Missing:", gse, "\n")
    next
  }
  
  tmp_env <- new.env()
  load(file_path, envir = tmp_env)
  
  # Each file contains one expression matrix: genes x samples
  obj_names <- ls(tmp_env)
  expr_list[[gse]] <- as.matrix(tmp_env[[obj_names[1]]])
}


#--------------------Create batch vector--------------------

# The batch vector identifies which dataset each sample belongs to.
dataset_vector <- unlist(
  lapply(names(expr_list), function(gse) {
    rep(gse, ncol(expr_list[[gse]]))
  })
)

# Check that the batch vector matches the combined expression matrix
length(dataset_vector) == ncol(combined_expr)

batch <- dataset_vector


#--------------------Create disease status vector--------------------

# disease_vector defines the biological group of each sample.
# It is included as a covariate in ComBat to preserve disease-related signal.

disease_vector <- c()

for (gse in names(expr_list)) {
  
  n <- ncol(expr_list[[gse]])
  
  # Some datasets only contain disease samples and are therefore
  # labelled as "Inflammation".
  if (gse %in% c(
    "GSE62646",
    "GSE103182",
    "GSE123342",
    "GSE218474",
    "GSE182600"
  )) {
    
    disease_vector <- c(disease_vector, rep("Inflammation", n))
    
  } else {
    
    # Remaining datasets are labelled manually below.
    disease_vector <- c(disease_vector, rep(NA, n))
  }
}

table(disease_vector, useNA = "ifany")


#--------------------Manual labelling of disease vs control datasets--------------------

# Disease/control labels were manually assigned based on dataset-specific phenotype metadata from GEO.
# Label definitions differed between studies depending on available clinical annotations.
# Example manual phenotype mapping for GSE10195

gse <- "GSE10195"

gse_obj <- getGEO(gse, GSEMatrix = TRUE)[[1]]
pheno <- pData(gse_obj)

# Inspect phenotype variable used for group labels
colnames(pheno)
table(pheno$characteristics_ch1)

labels <- ifelse(
  pheno$characteristics_ch1 == "Stenotic",
  "Inflammation",
  "Control"
)

# Align phenotype labels with expression matrix sample order
names(labels) <- rownames(pheno)
labels <- labels[colnames(expr_list[[gse]])]

# Insert labels into disease vector
idx <- which(dataset_vector == gse)
disease_vector[idx] <- labels

table(disease_vector, useNA = "ifany")


#--------------------Save data before ComBat--------------------

save(
  combined_expr,
  dataset_vector,
  disease_vector,
  expr_list,
  file = file.path(results_path, "V5_ready_for_combat.RData")
)

write.csv(disease_vector, file.path(results_path, "disease_vector_V5.csv"))
write.csv(dataset_vector, file.path(results_path, "dataset_vector_V5.csv"))



#=========================================================
# ComBat batch correction
#=========================================================

# Create model matrix.
# The disease status is included so ComBat removes dataset-specific
# effects while preserving Control vs Inflammation differences.
mod <- model.matrix(~ disease_vector)

combat_expr <- ComBat(
  dat = combined_expr,
  batch = dataset_vector,
  mod = mod
)


#--------------------PCA after batch correction--------------------

combat_clean <- combat_expr[complete.cases(combat_expr), ]

# PCA expects samples as rows and genes as columns
pca_after <- prcomp(t(combat_clean), scale. = TRUE)

# Variance explained by principal components
var_explained <- (pca_after$sdev^2 / sum(pca_after$sdev^2)) * 100


#--------------------Plot PCA after batch correction--------------------

dataset_factor <- factor(dataset_vector)

colors <- rainbow(length(levels(dataset_factor)))
colors <- adjustcolor(colors, alpha.f = 0.8)

par(mar = c(5, 5, 4, 12))
par(xpd = TRUE)

plot(
  pca_after$x[, 1],
  pca_after$x[, 2],
  pch = 21,
  bg = colors[dataset_factor],
  col = "black",
  cex = 1.2,
  xlab = paste0("PC1 (", round(var_explained[1], 1), "%)"),
  ylab = paste0("PC2 (", round(var_explained[2], 1), "%)"),
  main = "PCA after ComBat batch correction"
)

legend(
  "topright",
  inset = c(-0.22, 0),
  legend = levels(dataset_factor),
  pt.bg = colors,
  pch = 21,
  cex = 0.9,
  bty = "n"
)


#--------------------Save batch-corrected dataset--------------------

save(
  combat_expr,
  dataset_vector,
  disease_vector,
  file = file.path(results_path, "V5_combat_full_with_covariate.RData")
)



