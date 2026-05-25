library(GEOquery)
library(keras3)
library(tensorflow)
library(pROC)

#=========================================================
# Script: External validation using DL classifier
# Purpose:
#   Applies the trained 32-dimensional encoder to the external
#   validation dataset GSE7638 and evaluates classification
#   performance using leave-one-out cross-validation.
#
# Note:
#   The encoder was pretrained on the reference dataset.
#   External validation samples are scaled using the same
#   preprocessing parameters saved from autoencoder training.
#=========================================================


#--------------------Settings--------------------

do_finetune <- TRUE

set.seed(123)
tensorflow::set_random_seed(123)
keras3::set_random_seed(123)


#--------------------Load trained encoder and preprocessing info--------------------

encoder_path <- "models/encoder_32L_10EP.keras"
prep_path <- "results/ae_preprocessing_32L_10EP.rds"

prep <- readRDS(prep_path)

train_genes <- prep$train_genes
train_mean  <- prep$mean
train_sd    <- prep$sd


#--------------------Prepare external validation dataset--------------------

load("data/GSE7638_expr_genelevel_HGNC_TEST.RData")

gse <- getGEO("GSE7638", GSEMatrix = TRUE)[[1]]
pheno <- pData(gse)

# Align expression samples with phenotype metadata
common_samples <- intersect(colnames(expr_matrix), rownames(pheno))

expr_sub <- expr_matrix[, common_samples]
pheno_sub <- pheno[common_samples, , drop = FALSE]

# Transpose expression matrix:
# rows = samples, columns = genes
X_testset <- t(expr_sub)

# Check that all autoencoder training genes are present
missing_genes <- setdiff(train_genes, colnames(X_testset))

if (length(missing_genes) > 0) {
  stop("Missing genes in test set: ", paste(head(missing_genes, 20), collapse = ", "))
}

# Keep genes in the same order as during autoencoder training
X_testset <- X_testset[, train_genes, drop = FALSE]

# Check preprocessing parameters
stopifnot(length(train_mean) == ncol(X_testset))
stopifnot(length(train_sd) == ncol(X_testset))

if (any(train_sd == 0 | is.na(train_sd))) {
  stop("Some training SD values are zero or NA.")
}

# Scale validation data using training set parameters
X_testset_scaled <- scale(
  X_testset,
  center = train_mean,
  scale = train_sd
)

X_testset_scaled <- as.matrix(X_testset_scaled)

# Create binary labels:
# CAD = 1, Control = 0
y_test_full <- ifelse(pheno_sub$`CAD_category:ch1` == "CAD", 1, 0)

# Final checks
stopifnot(identical(rownames(X_testset_scaled), rownames(pheno_sub)))
stopifnot(length(y_test_full) == nrow(X_testset_scaled))

print(dim(X_testset_scaled))
print(table(y_test_full))


#--------------------Leave-one-out cross-validation--------------------

pred <- numeric(nrow(X_testset_scaled))

for (i in 1:nrow(X_testset_scaled)) {
  
  message("LOO fold ", i, " / ", nrow(X_testset_scaled))
  
  keras3::clear_session()
  gc()
  
  # Reload encoder for each fold to avoid carrying weights between folds
  encoder2 <- keras3::load_model(encoder_path)
  
  # Freeze encoder during classifier-head training
  encoder2$trainable <- FALSE
  
  inputs <- layer_input(shape = ncol(X_testset_scaled))
  
  x <- encoder2(inputs)
  
  x <- x |>
    layer_dense(
      units = 8,
      activation = "relu",
      kernel_regularizer = regularizer_l2(1e-4)
    ) |>
    layer_dropout(rate = 0.3)
  
  outputs <- x |>
    layer_dense(units = 1, activation = "sigmoid")
  
  model <- keras_model(inputs = inputs, outputs = outputs)
  
  model |> compile(
    optimizer = optimizer_adam(learning_rate = 1e-3),
    loss = "binary_crossentropy",
    metrics = list(
      metric_auc(name = "auc"),
      metric_binary_accuracy(name = "accuracy")
    )
  )
  
  # Leave one sample out for testing
  X_val_test  <- X_testset_scaled[i, , drop = FALSE]
  X_val_train <- X_testset_scaled[-i, , drop = FALSE]
  
  y_val_train <- y_test_full[-i]
  
  # Class weights to account for class imbalance
  tab <- table(y_val_train)
  
  n0 <- as.numeric(tab["0"])
  n1 <- as.numeric(tab["1"])
  n  <- n0 + n1
  
  class_weights <- list(
    "0" = n / (2 * n0),
    "1" = n / (2 * n1)
  )
  
  # Train classifier head
  history_head <- model |> fit(
    x = X_val_train,
    y = y_val_train,
    epochs = 50,
    batch_size = 16,
    validation_split = 0.2,
    class_weight = class_weights,
    callbacks = list(
      callback_early_stopping(
        monitor = "val_loss",
        patience = 10,
        restore_best_weights = TRUE
      )
    ),
    verbose = 0
  )
  
  # Save example training history from first fold
  if (i == 1) {
    example_history_head <- history_head
  }
  
  # Optional fine-tuning of encoder weights
  if (do_finetune) {
    
    encoder2$trainable <- TRUE
    
    model |> compile(
      optimizer = optimizer_adam(learning_rate = 1e-5),
      loss = "binary_crossentropy",
      metrics = list(
        metric_auc(name = "auc"),
        metric_binary_accuracy(name = "accuracy")
      )
    )
    
    history_ft <- model |> fit(
      x = X_val_train,
      y = y_val_train,
      epochs = 50,
      batch_size = 16,
      validation_split = 0.2,
      class_weight = class_weights,
      callbacks = list(
        callback_early_stopping(
          monitor = "val_loss",
          patience = 10,
          restore_best_weights = TRUE
        )
      ),
      verbose = 0
    )
    
    if (i == 1) {
      example_history_ft <- history_ft
    }
  }
  
  # Predict held-out sample
  pred[i] <- as.numeric(
    predict(model, X_val_test, verbose = 0)
  )
}

# Store predictions according to model setting
if (do_finetune) {
  pred_dl_ft <- pred
} else {
  pred_dl_noft <- pred
}


#--------------------Evaluate LOO-CV predictions--------------------

loo_results <- data.frame(
  sample = rownames(X_testset_scaled),
  y_true = y_test_full,
  y_pred_prob = pred,
  y_pred_class = ifelse(pred >= 0.5, 1, 0)
)

print(head(loo_results))
print(table(True = loo_results$y_true, Pred = loo_results$y_pred_class))

roc_obj <- roc(y_test_full, pred)
auc_value <- auc(roc_obj)

auc_value


#--------------------Plot example loss curve--------------------

if (do_finetune) {
  
  plot_history <- example_history_ft
  plot_title <- "Training and validation loss with fine-tuning"
  
} else {
  
  plot_history <- example_history_head
  plot_title <- "Training and validation loss without fine-tuning"
}

plot(
  plot_history$metrics$loss,
  type = "l",
  lwd = 3,
  xlab = "Epoch",
  ylab = "Binary cross-entropy loss",
  main = plot_title
)

lines(
  plot_history$metrics$val_loss,
  lwd = 3,
  lty = 2
)

legend(
  "topright",
  legend = c("Training loss", "Validation loss"),
  lty = c(1, 2),
  lwd = 3,
  bty = "n"
)