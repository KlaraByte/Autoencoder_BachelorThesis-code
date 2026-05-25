library(glmnet)
library(pROC)
library(GEOquery)

#=========================================================
# Script: LASSO logistic regression
# Purpose:
#   Evaluates diagnostic classification performance on the
#   external validation dataset using LASSO logistic regression.
#
#   The external dataset (GSE7638) was used independently
#   to assess whether the dataset contained a detectable
#   CAD-related gene expression signal before downstream
#   deep learning experiments.
#=========================================================


#--------------------Load external validation dataset--------------------

# Load gene-level expression matrix
load("data/GSE7638_expr_genelevel_HGNC_TEST.RData")

# Load GEO phenotype metadata
gse <- getGEO("GSE7638", GSEMatrix = TRUE)[[1]]
pheno <- pData(gse)

# Inspect phenotype information
colnames(pheno)
table(pheno$`CAD_category:ch1`)


#--------------------Align samples--------------------

# Ensure matching samples between phenotype and expression data
common_samples <- intersect(colnames(expr_matrix), rownames(pheno))

pheno_sub <- pheno[common_samples, ]
expr_sub  <- expr_matrix[, common_samples]

# Verify alignment
all(colnames(expr_sub) == rownames(pheno_sub))


#--------------------Create binary labels--------------------

# CAD = 1
# Control = 0
y <- ifelse(pheno_sub$`CAD_category:ch1` == "CAD", 1, 0)

table(y)


#--------------------Prepare input matrix--------------------

# Transpose expression matrix:
# rows = samples, columns = genes
X <- t(expr_sub)

# Check dimensions and missing values
dim(X)
sum(is.na(X))

# Remove genes with zero variance
# These genes contain no discriminatory information
var_genes <- apply(X, 2, var)

sum(var_genes == 0)

X <- X[, var_genes > 0]


#--------------------Train/test split--------------------

set.seed(123)

# Stratified split to preserve class balance
train_idx <- unlist(
  tapply(1:nrow(X), y, function(idx) {
    sample(idx, size = floor(0.7 * length(idx)))
  })
)

X_train <- X[train_idx, ]
X_test  <- X[-train_idx, ]

y_train <- y[train_idx]
y_test  <- y[-train_idx]

dim(X_train)
dim(X_test)


#--------------------Feature scaling--------------------

# Scale using training set statistics only
train_mean <- apply(X_train, 2, mean)
train_sd   <- apply(X_train, 2, sd)

# Avoid division by zero
train_sd[train_sd == 0] <- 1

X_train_scaled <- scale(
  X_train,
  center = train_mean,
  scale = train_sd
)

X_test_scaled <- scale(
  X_test,
  center = train_mean,
  scale = train_sd
)


#--------------------LASSO logistic regression--------------------

lasso_model <- cv.glmnet(
  x = as.matrix(X_train_scaled),
  y = y_train,
  family = "binomial",
  alpha = 1,      # LASSO regularization
  nfolds = 5      # Internal cross-validation
)


#--------------------Prediction--------------------

pred <- predict(
  lasso_model,
  newx = as.matrix(X_test_scaled),
  s = "lambda.min",
  type = "response"
)

pred_lasso <- as.vector(pred)

y_lasso <- y_test


#--------------------Model evaluation--------------------

roc_obj <- roc(y_test, as.vector(pred))

# Area under the ROC curve
auc(roc_obj)




































































