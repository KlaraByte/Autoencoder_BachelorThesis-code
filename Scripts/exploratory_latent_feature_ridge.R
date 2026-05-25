library(glmnet)
library(pROC)

#=========================================================
# Script: Exploratory latent feature analysis
# Purpose:
#   Tests whether autoencoder latent features contain
#   disease-associated signal using ridge logistic regression.
#
# Note:
#   This was an exploratory analysis and was not the final
#   external validation model.
#=========================================================

#--------------------Load latent features and metadata--------------------

load("results/autoencoder_results_64L_15EP.RData")
load("results/V5_combat_full_with_covariate.RData")

# Keep samples with available disease labels
valid_idx <- which(!is.na(disease_vector))

X <- latent_features[valid_idx, ]
y <- disease_vector[valid_idx]

# Convert labels to binary outcome
# Inflammation = 1, Control = 0
y <- ifelse(y == "Inflammation", 1, 0)

dim(X)
length(y)
table(y)


#--------------------Train/test split--------------------

set.seed(123)

train_idx <- sample(1:nrow(X), size = 0.7 * nrow(X))

X_train <- X[train_idx, ]
X_test  <- X[-train_idx, ]

y_train <- y[train_idx]
y_test  <- y[-train_idx]


#--------------------Scale latent features--------------------

train_mean <- apply(X_train, 2, mean)
train_sd   <- apply(X_train, 2, sd)

train_sd[train_sd == 0] <- 1

X_train_scaled <- scale(X_train, center = train_mean, scale = train_sd)
X_test_scaled  <- scale(X_test, center = train_mean, scale = train_sd)


#--------------------Ridge logistic regression--------------------

ridge_model <- cv.glmnet(
  x = as.matrix(X_train_scaled),
  y = y_train,
  family = "binomial",
  alpha = 0
)


#--------------------Prediction and evaluation--------------------

pred <- predict(
  ridge_model,
  newx = as.matrix(X_test_scaled),
  s = "lambda.min",
  type = "response"
)

roc_obj <- roc(y_test, as.vector(pred))

auc(roc_obj)