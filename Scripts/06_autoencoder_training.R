library(keras3)
library(tensorflow)

#=========================================================
# Script: Autoencoder training
# Purpose:
#   Trains an autoencoder on the batch-corrected reference
#   dataset and extracts 32-dimensional latent features from
#   the bottleneck layer.
#
# Final model:
#   Bottleneck dimension = 32
#   Epochs = 10
#=========================================================


#--------------------Load data--------------------

load("results/V5_combat_full_with_covariate.RData")

expr_matrix <- combat_expr


#--------------------Preprocess input data--------------------

# Transpose matrix:
# rows = samples, columns = genes
X <- t(expr_matrix)

# Remove genes with missing values
X <- X[, colSums(is.na(X)) == 0, drop = FALSE]

# Remove genes with zero variance
gene_sd <- apply(X, 2, sd)
X <- X[, gene_sd > 0, drop = FALSE]

# Scale gene expression values for neural network training
X_scaled <- scale(X)
X_scaled <- as.matrix(X_scaled)

cat("Input matrix dimensions, samples x genes:\n")
print(dim(X_scaled))


#--------------------Build autoencoder--------------------

input_dim <- ncol(X_scaled)
latent_dim <- 32

inputs <- keras_input(shape = input_dim, name = "input")

# Encoder: compresses gene expression data into latent features
encoded <- inputs |>
  layer_dense(256, activation = "relu", name = "enc_1") |>
  layer_dense(64, activation = "relu", name = "enc_2") |>
  layer_dense(latent_dim, activation = "linear", name = "bottleneck")

# Decoder: reconstructs original gene expression input
decoded <- encoded |>
  layer_dense(64, activation = "relu", name = "dec_1") |>
  layer_dense(256, activation = "relu", name = "dec_2") |>
  layer_dense(input_dim, activation = "linear", name = "reconstruction")

autoencoder <- keras_model(inputs = inputs, outputs = decoded)
encoder <- keras_model(inputs = inputs, outputs = encoded)


#--------------------Compile model--------------------

autoencoder |> compile(
  optimizer = optimizer_adam(learning_rate = 0.001),
  loss = "mse"
)

summary(autoencoder)


#--------------------Train autoencoder--------------------

history <- autoencoder |> fit(
  x = X_scaled,
  y = X_scaled,
  epochs = 10,
  batch_size = 32,
  validation_split = 0.2,
  verbose = 1
)

plot(history)


#--------------------Inspect reconstruction loss--------------------

train_loss <- history$metrics$loss
val_loss <- history$metrics$val_loss

tail(train_loss, 1)
tail(val_loss, 1)


#--------------------Extract latent features--------------------

latent_features <- encoder |> predict(X_scaled)

cat("Latent feature dimensions, samples x latent features:\n")
print(dim(latent_features))


#--------------------PCA of latent features--------------------

latent_pca <- prcomp(latent_features, scale. = TRUE)

var_explained <- (latent_pca$sdev^2 / sum(latent_pca$sdev^2)) * 100

pc1_var <- round(var_explained[1], 1)
pc2_var <- round(var_explained[2], 1)

datasets <- unique(dataset_vector)

colors <- rainbow(length(datasets))
colors <- adjustcolor(colors, alpha.f = 0.8)

color_map <- setNames(colors, datasets)

plot(
  latent_pca$x[, 1],
  latent_pca$x[, 2],
  pch = 21,
  bg = color_map[dataset_vector],
  col = "black",
  cex = 1.2,
  xlab = paste0("PC1 (", pc1_var, "% variance explained)"),
  ylab = paste0("PC2 (", pc2_var, "% variance explained)"),
  main = "PCA of autoencoder latent features"
)

legend(
  "topright",
  legend = datasets,
  pt.bg = colors,
  pch = 21,
  cex = 0.7,
  bty = "n"
)


#--------------------Save model outputs--------------------

save(
  autoencoder,
  encoder,
  latent_features,
  history,
  file = "results/autoencoder_results_32L_10EP.RData"
)

keras3::save_model(
  encoder,
  "models/encoder_32L_10EP.keras"
)

# Save preprocessing parameters so external validation data can be
# scaled in the same way as the autoencoder training data.
saveRDS(
  list(
    train_genes = colnames(X_scaled),
    mean = attr(X_scaled, "scaled:center"),
    sd = attr(X_scaled, "scaled:scale")
  ),
  "results/ae_preprocessing_32L_10EP.rds"
)









