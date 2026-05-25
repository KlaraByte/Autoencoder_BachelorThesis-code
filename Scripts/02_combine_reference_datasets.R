
#=========================================================
# Script: Combine preprocessed GEO datasets
# Purpose:
#   Loads the processed gene-level expression matrices,
#   keeps only genes shared by all reference datasets,
#   and combines them into one reference expression matrix.
#
# Output:
#   combined_expr_all_V5_genes.RData
#=========================================================


data_path <- "data/"

gse_ids <- c(
  "GSE202625", "GSE10195", "GSE20129", "GSE23746",
  "GSE27034", "GSE62646", "GSE74144", "GSE123342",
  "GSE182600", "GSE12288", "GSE221911", "GSE218474",
  "GSE103182", "GSE250283"
)

#--------------------Load processed datasets--------------------

expr_list <- list()

for (gse in gse_ids) {
  
  file_path <- file.path(data_path, paste0(gse, "_expr_genelevel_HGNC.RData"))
  
  if (!file.exists(file_path)) {
    cat("Missing file:", file_path, "\n")
    next
  }
  
  # Load dataset into temporary environment to avoid overwriting objects
  tmp_env <- new.env()
  load(file_path, envir = tmp_env)
  
  # Extract first matrix/data frame object from the file
  obj_names <- ls(tmp_env)
  cat(gse, "contains:", paste(obj_names, collapse = ", "), "\n")
  
  for (obj in obj_names) {
    x <- tmp_env[[obj]]
    if (is.matrix(x) || is.data.frame(x)) {
      expr_list[[gse]] <- as.matrix(x)
      break
    }
  }
}

# Check that all datasets were loaded
names(expr_list)
length(expr_list)


#--------------------Find shared genes--------------------

# Extract gene names from each dataset
gene_lists <- lapply(expr_list, rownames)

# Number of genes before intersection
gene_counts <- sapply(gene_lists, length)
gene_counts

# Keep only genes present in all reference datasets
shared_genes_all <- Reduce(intersect, gene_lists)

# Number of genes retained after intersection
length(shared_genes_all)


#--------------------Combine datasets--------------------

# Subset each dataset to shared genes
expr_list_subset <- lapply(expr_list, function(mat) {
  mat[shared_genes_all, ]
})

# Combine datasets column-wise
# Rows = genes, columns = samples
expr_combined_all <- do.call(cbind, expr_list_subset)

# Check final matrix dimensions
dim(expr_combined_all)

# Save combined reference dataset
save(expr_combined_all, file = "combined_expr_all_V5_genes.RData")
