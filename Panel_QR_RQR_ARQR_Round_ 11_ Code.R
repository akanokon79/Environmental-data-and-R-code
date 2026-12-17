
# COMPLETE REVIEWER-REVISION SCRIPT: PANEL QR / RQR / ARQR
#   1. Main chronological analysis
#   2. Temporal-dependence diagnostics
#   3. Sensitivity analyses

# main analysis.
# Chronological 80/20 split within each country; chronological validation.
# Moving-block bootstrap samples only genuine consecutive calendar years.
# Lambda is selected on the chronological validation period and held fixed
# during bootstrap; ARQR adaptive weights are recalculated in every replicate.

# RQR for Assessing Heterogeneous Carbon Emissions Determinants in West Africa
# with the models below.
# QR   = Standard Quantile Regression
# RQR  = Ridge Quantile Regression
# ARQR = Adaptive Ridge Quantile Regression
# and LNC02 as Response Variables
# the Continuous variables are:
# LNGDPp, GDPg, FDI, LN.EU., LN.EC., AE, REC, UPG, TNR
# COUNTRY:
#   Country fixed effects
#
# IMPORTANT:
#   1. Intercept is NOT penalized.
#   2. Country fixed effects are NOT penalized.
#   3. Only the 9 continuous predictors are penalized.
#   4. Lambda is selected using an internal validation sample.
#   5. The final model is refitted using the COMPLETE 80% training sample.
#   6. Scaling parameters for the final model are recalculated from the
#      COMPLETE 80% training sample.
#   7. The 20% test sample is never used for model tuning.
#   8. ARQR adaptive weights are recalculated for each bootstrap sample.
#
#  WORKSPACE

rm(list = ls())


# 2. PACKAGE

if (!requireNamespace("quantreg", quietly = TRUE)) {
  install.packages("quantreg")
}
library(quantreg)

# 3. REPRODUCIBILITY

set.seed(2026)

# 4. DATA IMPORT

data_path <- file.path("data", "evdata.csv")

if (!file.exists(data_path)) {
  stop(
    "Cannot find data/evdata.csv. Open the RQR_Analysis.Rproj project ",
    "so that the repository's main folder is the working directory. ",
    "Current working directory: ", getwd()
  )
}

dat <- read.csv(
  data_path,
  stringsAsFactors = FALSE
)

# 5. REMOVE MISSING OBSERVATIONS

dat <- na.omit(dat)

# 6. COUNTRY VARIABLE

names(dat)[1] <- "Country"
dat$Country <- as.factor(dat$Country)


# SORT DATA CHRONOLOGICALLY WITHIN COUNTRY
# Country has now been created from the first column.
# The Year column is used to preserve the annual temporal ordering.

dat <- dat[
  order(dat$Country, dat$Year),
  ,
  drop = FALSE
]
# 7. CLEAN VARIABLE NAMES
names(dat) <- gsub("\\(", ".", names(dat))
names(dat) <- gsub("\\)", ".", names(dat))

# 8. SET BENIN AS REFERENCE COUNTRY

if ("Benin" %in% levels(dat$Country)) {
  dat$Country <- factor(
    dat$Country,
levels = c( "Benin", setdiff( levels(dat$Country), "Benin" ) )
  )
} else {
  warning(
    "Benin was not found. The first country will be used as the reference."
  )
}

# 9. RESPONSE VARIABLE

y <- as.numeric(dat$LNC02)

# 10. CONTINUOUS VARIABLES

continuous_names <- c( "LNGDPp", "GDPg", "FDI", "LN.EU.", "LN.EC.", "AE", "REC", "UPG", "TNR" )

# 11. CONTINUOUS DESIGN MATRIX

X_cont <- as.matrix(
  dat[, continuous_names]
)
storage.mode(X_cont) <- "numeric"

# 12. COUNTRY FIXED EFFECTS

country_dummies <- model.matrix(
  ~ Country,
  data = dat
)[, -1, drop = FALSE]

# 13. COMPLETE DESIGN MATRIX

X_raw <- cbind(
  X_cont,
  country_dummies
)
X_raw <- as.matrix(X_raw)
storage.mode(X_raw) <- "numeric"

# 14. MODEL SETTINGS

taus <- c(0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95)
models <- c( "QR", "RQR", "ARQR" )

# 15. ADAPTIVE RIDGE PARAMETERS

gamma <- 1
eps <- 1e-6

# 16. LAMBDA GRID

lambda_grid <- c( 0.001, 0.005, 0.01, 0.025, 0.05, 0.10, 0.25, 0.50, 1, 2, 5, 10, 25, 50, 75, 100, 150, 200, 300, 500, 750, 1000 )

# 17. BOOTSTRAP SETTINGS

B <- 500

# 18. DIMENSIONS

p_cont <- length(
  continuous_names
)
p_total <- ncol(
  X_raw
)
p_fe <- p_total - p_cont
param_names <- c( "Intercept", colnames(X_raw) )

# 19. QUANTILE LOSS FUNCTION

quantile_loss <- function(
    y,
    yhat,
    tau
) {
  u <- y - yhat
  mean(
    u * (tau - (u < 0))
  )
}

# 20. RIDGE/ADAPTIVE RIDGE QUANTILE OBJECTIVE

#
# The objective is:
#
# Q(beta) =
#       Sum rho_tau(y_i - x_i' beta)
#       +
#       (lambda / 2) Sum w_j beta_j^2
#
# The intercept and country fixed effects have w_j = 0.
#

penalized_qr_objective <- function(
    beta,
    X,
    y,
    tau,
    lambda,
    penalty_weights
) {
  fitted <- as.vector(
    X %*% beta
  )
  residuals <- y - fitted
  # Quantile/check loss
  check_loss <- sum(
    residuals *
      (tau - (residuals < 0))
  )
  # Weighted ridge penalty
  ridge_penalty <- (
    lambda / 2
  ) * sum(
    penalty_weights *
      beta^2
  )
  check_loss +
    ridge_penalty
}

# 21. STANDARD QR FIT

fit_QR <- function(
    X,
    y,
    tau
) {
  Xp <- cbind(
    Intercept = 1,
    X
  )
  fit <- rq.fit.fnb(
    Xp,
    y,
    tau = tau
  )
  beta <- fit$coefficients
  beta[is.na(beta)] <- 0
  names(beta) <- colnames(Xp)
  yhat <- as.vector(
    Xp %*% beta
  )
  list(
    beta = beta,
    yhat = yhat
  )
}

# 22. CALCULATE ARQR ADAPTIVE WEIGHTS


# w_j = (|beta_j^QR| + epsilon)^(-gamma)
#
# The weights are normalized by their geometric mean.
#
# This avoids arbitrary truncation such as:

#   pmax(pmin(weights, 10), 0.1)

calculate_adaptive_weights <- function(
    X,
    y,
    tau,
    gamma = 1,
    eps = 1e-6
) {
  Xp <- cbind(
    Intercept = 1,
    X
  )
  qr_fit <- rq.fit.fnb(
    Xp,
    y,
    tau = tau
  )
  beta_qr <- qr_fit$coefficients
  beta_qr[is.na(beta_qr)] <- 0
  # Continuous predictor coefficients only
  beta_cont <- beta_qr[
    2:(p_cont + 1)
  ]
  # Raw adaptive weights
  raw_weights <- (
    abs(beta_cont) + eps
  )^(-gamma)
  # Geometric mean normalization
  geometric_mean <- exp(
    mean(
      log(raw_weights)
    )
  )
  adaptive_weights <- (
    raw_weights /
      geometric_mean
  )
  list(
    beta_qr = beta_qr,
    raw_weights = raw_weights,
    adaptive_weights = adaptive_weights
  )
}

# 23. PENALIZED QUANTILE REGRESSION

fit_penalized <- function(
    X,
    y,
    tau,
    model,
    lambda,
    gamma = 1,
    eps = 1e-6,
    adaptive_weights_external = NULL
) {
  Xp <- cbind(
    Intercept = 1,
    X
  )

  # Initial QR estimates

  qr_fit <- rq.fit.fnb(
    Xp,
    y,
    tau = tau
  )
  beta_qr <- qr_fit$coefficients
  beta_qr[is.na(beta_qr)] <- 0

  # RQR weights
  
  if (model == "RQR") {
    continuous_weights <- rep(
      1,
      p_cont
    )
  }
  # ARQR weights
  
  if (model == "ARQR") {
    if (
      is.null(
        adaptive_weights_external
      )
    ) {
      weight_info <-
        calculate_adaptive_weights(
          X = X,
          y = y,
          tau = tau,
          gamma = gamma,
          eps = eps
        )
      continuous_weights <-
        weight_info$adaptive_weights
    } else {
      continuous_weights <-
        adaptive_weights_external
    }
  }
  
  # COMPLETE PENALTY VECTOR
  
  # Intercept = 0
  # Continuous variables = adaptive/ridge penalty
  # Country fixed effects = 0
  
penalty_weights <- c( 0, continuous_weights, rep( 0, p_fe ) )

  # MULTIPLE STARTING VALUES

  starting_values <- list(
    beta_qr,
    beta_qr * 0.90,
    beta_qr * 0.75,
    beta_qr * 0.50,
    beta_qr * 0.25
  )
  best_value <- Inf
  best_beta <- beta_qr
  
  # NUMERICAL OPTIMIZATION
  
  for (start in starting_values) {
    opt <- try(
      optim(
        par = start,
        fn = penalized_qr_objective,
        X = Xp,
        y = y,
        tau = tau,
        lambda = lambda,
        penalty_weights = penalty_weights,
        method = "Nelder-Mead",
        control = list(
          maxit = 50000,
          reltol = 1e-10
        )
      ),
      silent = TRUE
    )
    if (
      !inherits(
        opt,
        "try-error"
      )
    ) {
      if (
        all(
          is.finite(
            opt$par
          )
        )
      ) {
        if (
          opt$value < best_value
        ) {
          best_value <- opt$value
          best_beta <- opt$par
        }
      }
    }
  }
  beta <- best_beta
  names(beta) <- colnames(Xp)
  yhat <- as.vector(
    Xp %*% beta
  )
  list(
    beta = beta,
    yhat = yhat,
    penalty_weights = penalty_weights,
    objective = best_value
  )
}
# 24. CHRONOLOGICAL SPLIT HELPERS

# Each country is ordered by calendar year. The earliest 80% of observations
# form the training period and the latest 20% form the untouched test period.
# Within the training period, the earliest 75% are used for estimation and the
# latest 25% for validation. No random row selection is used.
chronological_country_split <- function(data, proportion = 0.80) {
  train_ids <- integer(0)
  test_ids <- integer(0)
  for (cc in levels(data$Country)) {
    ids <- which(data$Country == cc)
    ids <- ids[order(data$Year[ids])]
    n <- length(ids)
    n_train <- floor(proportion * n)
    n_train <- max(1L, min(n_train, n - 1L))
    train_ids <- c(train_ids, ids[seq_len(n_train)])
    test_ids <- c(test_ids, ids[(n_train + 1L):n])
  }
  list(train = train_ids, test = test_ids)
}

chronological_train_validation_split <- function(data, train_ids,
                                                 estimation_proportion = 0.75) {
  estimation_ids <- integer(0)
  validation_ids <- integer(0)
  for (cc in levels(data$Country)) {
    ids <- train_ids[data$Country[train_ids] == cc]
    ids <- ids[order(data$Year[ids])]
    n <- length(ids)
    n_est <- floor(estimation_proportion * n)
    n_est <- max(1L, min(n_est, n - 1L))
    estimation_ids <- c(estimation_ids, ids[seq_len(n_est)])
    validation_ids <- c(validation_ids, ids[(n_est + 1L):n])
  }
  list(estimation = estimation_ids, validation = validation_ids)
}

# 25. CHRONOLOGICAL 80/20 TRAIN-TEST SPLIT

split_main <- chronological_country_split(dat, proportion = 0.80)
train_full_idx <- split_main$train
test_idx <- split_main$test

# Keep the row arrays in Country-Year order throughout the analysis.
train_full_idx <- train_full_idx[order(dat$Country[train_full_idx], dat$Year[train_full_idx])]
test_idx <- test_idx[order(dat$Country[test_idx], dat$Year[test_idx])]

# 26. CHRONOLOGICAL ESTIMATION-VALIDATION SPLIT WITHIN TRAINING PERIOD
split_validation <- chronological_train_validation_split(
  dat, train_full_idx, estimation_proportion = 0.75
)
est_idx <- split_validation$estimation
validation_idx <- split_validation$validation
est_idx <- est_idx[order(dat$Country[est_idx], dat$Year[est_idx])]
validation_idx <- validation_idx[order(dat$Country[validation_idx], dat$Year[validation_idx])]

# Explicitly record the calendar-year ranges used for reproducibility.
partition_summary <- do.call(rbind, lapply(levels(dat$Country), function(cc) {
  data.frame(
    Country = cc,
    Train_Start = min(dat$Year[train_full_idx][dat$Country[train_full_idx] == cc]),
    Train_End = max(dat$Year[train_full_idx][dat$Country[train_full_idx] == cc]),
    Validation_Start = min(dat$Year[validation_idx][dat$Country[validation_idx] == cc]),
    Validation_End = max(dat$Year[validation_idx][dat$Country[validation_idx] == cc]),
    Test_Start = min(dat$Year[test_idx][dat$Country[test_idx] == cc]),
    Test_End = max(dat$Year[test_idx][dat$Country[test_idx] == cc])
  )
}))
cat("\nCHRONOLOGICAL PARTITION BY COUNTRY\n")
print(partition_summary, row.names = FALSE)

# 27. RAW DATA SUBSETS

X_est_raw <- X_raw[
  est_idx,
  ,
  drop = FALSE
]
y_est <- y[
  est_idx
]
X_validation_raw <- X_raw[
  validation_idx,
  ,
  drop = FALSE
]
y_validation <- y[
  validation_idx
]
X_train_full_raw <- X_raw[
  train_full_idx,
  ,
  drop = FALSE
]
y_train_full <- y[
  train_full_idx
]
X_test_raw <- X_raw[
  test_idx,
  ,
  drop = FALSE
]
y_test <- y[
  test_idx
]

# 28. SCALE ESTIMATION DATA

# These parameters are used ONLY for lambda selection.
X_est <- X_est_raw
X_validation <- X_validation_raw
est_scaled <- scale(
  X_est[
    ,
    1:p_cont,
    drop = FALSE
  ]
)
est_center <- attr(
  est_scaled,
  "scaled:center"
)
est_scale <- attr(
  est_scaled,
  "scaled:scale"
)
X_est[
  ,
  1:p_cont
] <- est_scaled
X_validation[
  ,
  1:p_cont
] <- scale(
  X_validation[
    ,
    1:p_cont,
    drop = FALSE
  ],
  center = est_center,
  scale = est_scale
)

# 29. STORAGE

lambda_results <- data.frame()
selected_lambda <- data.frame()
master_coefficients <- data.frame()
master_performance <- data.frame()
master_weights <- data.frame()

# 30. LAMBDA SELECTION

# Lambda is selected exclusively from the estimation/validation data.

for (tau in taus) {
  cat(
    "\n\n\n"
  )
  cat(
    "LAMBDA TUNING: TAU =",
    tau,
    "\n"
  )
  cat(
    "\n"
  )
  for (model in c("RQR", "ARQR")) {
    cat(
      "\nTuning",
      model,
      "\n"
    )

    # ARQR adaptive weights from estimation sample only
    
    if (
      model == "ARQR"
    ) {
      weight_info <-
        calculate_adaptive_weights(
          X = X_est,
          y = y_est,
          tau = tau,
          gamma = gamma,
          eps = eps
        )
      tuning_weights <-
        weight_info$adaptive_weights
    } else {
      tuning_weights <- NULL
    }
    validation_loss <- numeric(
      length(lambda_grid)
    )
    
    # Lambda search
    
    for (
      k in seq_along(lambda_grid)
    ) {
      lambda_value <-
        lambda_grid[k]
      fit_lambda <- fit_penalized(
        X = X_est,
        y = y_est,
        tau = tau,
        model = model,
        lambda = lambda_value,
        gamma = gamma,
        eps = eps,
        adaptive_weights_external =
          tuning_weights
      )
      Xp_validation <- cbind(
        Intercept = 1,
        X_validation
      )
      yhat_validation <- as.vector(
        Xp_validation %*%
          fit_lambda$beta
      )
      validation_loss[k] <-
        quantile_loss(
          y_validation,
          yhat_validation,
          tau
        )
      lambda_results <- rbind(
        lambda_results,
        data.frame(
          Tau = tau,
          Model = model,
          Lambda = lambda_value,
          Validation_Quantile_Loss =
            validation_loss[k]
        )
      )
      cat(
        "Lambda =",
        lambda_value,
        "| Validation QL =",
        round(
          validation_loss[k],
          6
        ),
        "\n"
      )
    }
   
    # Select lambda with minimum validation QL
    
    best_position <- which.min(
      validation_loss
    )
    best_lambda <- lambda_grid[
      best_position
    ]
    best_validation_loss <-
      validation_loss[
        best_position
      ]
    selected_lambda <- rbind(
      selected_lambda,
      data.frame(
        Tau = tau,
        Model = model,
        Selected_Lambda =
          best_lambda,
        Validation_Quantile_Loss =
          best_validation_loss
      )
    )
    cat(
      "\nSELECTED:",
      model,
      "| lambda =",
      best_lambda,
      "\n"
    )
  }
}

# 31. DISPLAY SELECTED LAMBDAS

cat(
  "\n\n\n"
)
cat(
  "SELECTED LAMBDA VALUES\n"
)
cat(
  "\n"
)
print.data.frame(
  selected_lambda,
  row.names = FALSE
)

# 32. FINAL MODEL SCALING

# IMPORTANT CORRECTION:
#
# Lambda has now been selected.
#
# We return to the COMPLETE 80% TRAINING SAMPLE.
#
# The scaling parameters are recalculated using the COMPLETE 80% training
# sample, NOT the smaller estimation sample.


X_train_full <- X_train_full_raw
X_test <- X_test_raw
train_scaled <- scale(
  X_train_full[
    ,
    1:p_cont,
    drop = FALSE
  ]
)
train_center <- attr(
  train_scaled,
  "scaled:center"
)
train_scale <- attr(
  train_scaled,
  "scaled:scale"
)
X_train_full[
  ,
  1:p_cont
] <- train_scaled
# Apply training parameters to test data
X_test[
  ,
  1:p_cont
] <- scale(
  X_test[
    ,
    1:p_cont,
    drop = FALSE
  ],
  center = train_center,
  scale = train_scale
)

# 33. FINAL MODEL ESTIMATION

for (tau in taus) {
  for (model in models) {
    cat(
      "\n\n\n"
    )
    cat(
      "FINAL MODEL:",
      model,
      "| TAU =",
      tau,
      "\n"
    )
    cat(
      "\n"
    )

    # STANDARD QR
    
    if (
      model == "QR"
    ) {
      fit_final <- fit_QR(
        X = X_train_full,
        y = y_train_full,
        tau = tau
      )
      lambda_final <- 0
      final_weights <- NULL
    }
   
    # RQR / ARQR
  
    if (
      model %in%
c( "RQR", "ARQR" )
    ) {
      lambda_final <-
        selected_lambda[
          selected_lambda$Tau == tau &
            selected_lambda$Model == model,
          "Selected_Lambda"
        ]
      # ARQR weights recalculated from COMPLETE training sample
     
      if (
        model == "ARQR"
      ) {
        final_weight_info <-
          calculate_adaptive_weights(
            X = X_train_full,
            y = y_train_full,
            tau = tau,
            gamma = gamma,
            eps = eps
          )
        final_weights <-
          final_weight_info$adaptive_weights
        master_weights <- rbind(
          master_weights,
          data.frame(
            Tau = tau,
            Model = model,
            Variable = continuous_names,
            QR_Estimate =
              round(
                final_weight_info$beta_qr[
                  2:(p_cont + 1)
                ],
                6
              ),
            Raw_Weight =
              round(
                final_weight_info$raw_weights,
                6
              ),
            Adaptive_Weight =
              round(
                final_weights,
                6
              )
          )
        )
      } else {
        final_weights <- NULL
      }
      
      # Final penalized model
      
      fit_final <- fit_penalized(
        X = X_train_full,
        y = y_train_full,
        tau = tau,
        model = model,
        lambda = lambda_final,
        gamma = gamma,
        eps = eps,
        adaptive_weights_external =
          final_weights
      )
    }
    
    # TRAIN PREDICTIONS
    
    yhat_train <- fit_final$yhat
    
    # TEST PREDICTIONS
    
    Xp_test <- cbind(
      Intercept = 1,
      X_test
    )
    yhat_test <- as.vector(
      Xp_test %*%
        fit_final$beta
    )
    
    # PERFORMANCE
    
    train_mae <- mean(
      abs(
        y_train_full -
          yhat_train
      )
    )
    train_qloss <- quantile_loss(
      y_train_full,
      yhat_train,
      tau
    )
    test_mae <- mean(
      abs(
        y_test -
          yhat_test
      )
    )
    test_qloss <- quantile_loss(
      y_test,
      yhat_test,
      tau
    )
    
    # REVISED WITHIN-COUNTRY MOVING-BLOCK BOOTSTRAP
    
    # Reviewer revision:
    # - The main 80/20 split and internal validation are now chronological.
    # - The 20% test set remains completely untouched.
    # - Bootstrap resampling is performed separately within country.
    # - Consecutive annual observations are sampled in moving blocks.
    # - Lambda is FIXED at the value selected in the original training analysis.
    # - ARQR adaptive weights are recalculated in every bootstrap sample.
    # - This avoids the very expensive repeated lambda-grid/Nelder-Mead search
    #   inside every bootstrap replication.
    #
    # Every sampled block is verified to contain consecutive calendar years.
    # Blocks cannot cross missing-year gaps or country boundaries.
    

    block_length <- 3L

    # Metadata for the chronological training observations only.
    train_boot_meta <- data.frame(
      RowID = train_full_idx,
      Country = dat$Country[train_full_idx],
      Year = as.integer(dat$Year[train_full_idx])
    )
    train_boot_meta <- train_boot_meta[order(train_boot_meta$Country,
                                             train_boot_meta$Year), , drop = FALSE]

    # Sample a country-specific series by drawing overlapping blocks whose
    # internal calendar years differ by exactly one year. Blocks are never
    # allowed to cross a missing-year gap or a country boundary.
    moving_block_sample_calendar <- function(country_meta, block_length = 3L) {
      country_meta <- country_meta[order(country_meta$Year), , drop = FALSE]
      n_target <- nrow(country_meta)
      yrs <- country_meta$Year
      valid_blocks <- list()
      if (n_target < block_length) {
        stop("Fewer than ", block_length,
             " training observations for country ", as.character(country_meta$Country[1]), ".")
      }
      for (s in seq_len(n_target - block_length + 1L)) {
        positions <- s:(s + block_length - 1L)
        if (all(diff(yrs[positions]) == 1L)) {
          valid_blocks[[length(valid_blocks) + 1L]] <- positions
        }
      }
      if (length(valid_blocks) == 0L) {
        stop("No genuine ", block_length,
             "-year consecutive block exists for country ",
             as.character(country_meta$Country[1]),
             " in the training period. Check missing calendar years.")
      }
      sampled_positions <- integer(0)
      while (length(sampled_positions) < n_target) {
        chosen <- sample.int(length(valid_blocks), size = 1L)
        sampled_positions <- c(sampled_positions, valid_blocks[[chosen]])
      }
      sampled_positions <- sampled_positions[seq_len(n_target)]
      country_meta$RowID[sampled_positions]
    }

    country_groups_boot <- split(train_boot_meta, train_boot_meta$Country)

    boot_beta <- matrix(NA_real_, nrow = B, ncol = length(param_names))

    for (b in seq_len(B)) {
      boot_idx_original <- unlist(
        lapply(country_groups_boot, moving_block_sample_calendar,
               block_length = block_length),
        use.names = FALSE
      )

      # Convert original data row IDs to positions in the chronologically
      # ordered training arrays. The mapping is exact; no rows are discarded.
      boot_positions <- match(boot_idx_original, train_full_idx)
      if (anyNA(boot_positions)) {
        stop("Bootstrap index mapping failed: a sampled row is not in training data.")
      }

      X_b <- X_train_full[boot_positions, , drop = FALSE]
      y_b <- y_train_full[boot_positions]


      # Recalculate ARQR adaptive weights for EVERY bootstrap sample.
      
      if (
        model == "ARQR"
      ) {

        boot_weight_info <- calculate_adaptive_weights(
          X = X_b,
          y = y_b,
          tau = tau,
          gamma = gamma,
          eps = eps
        )

        boot_weights <- boot_weight_info$adaptive_weights

      } else {

        boot_weights <- NULL
      }

      # Refit using the ORIGINAL selected lambda.
      # This preserves the main analysis/tuning procedure and isolates the
      # effect of replacing ordinary bootstrap resampling with block bootstrap.
      
      boot_fit <- try(
        if (
          model == "QR"
        ) {

          fit_QR(
            X = X_b,
            y = y_b,
            tau = tau
          )

        } else {

          fit_penalized(
            X = X_b,
            y = y_b,
            tau = tau,
            model = model,
            lambda = lambda_final,
            gamma = gamma,
            eps = eps,
            adaptive_weights_external = boot_weights
          )
        },
        silent = TRUE
      )

      if (
        !inherits(
          boot_fit,
          "try-error"
        )
      ) {

        if (
          length(
            boot_fit$beta
          ) ==
          length(param_names)
        ) {

          boot_beta[
            b,
            ] <- boot_fit$beta
        }
      }

      if (
        b %% 50 == 0
      ) {

        cat(
          "Block bootstrap",
          b,
          "/",
          B,
          "\n"
        )
      }
    }

    # 95% BOOTSTRAP CONFIDENCE INTERVALS
    
    ci_lower <- apply(
      boot_beta,
      2,
      function(z) {
        if (
          all(is.na(z))
        ) {
          return(NA_real_)
        }
        quantile(
          z,
          probs = 0.025,
          na.rm = TRUE,
          names = FALSE
        )
      }
    )
    ci_upper <- apply(
      boot_beta,
      2,
      function(z) {
        if (
          all(is.na(z))
        ) {
          return(NA_real_)
        }
        quantile(
          z,
          probs = 0.975,
          na.rm = TRUE,
          names = FALSE
        )
      }
    )
    
    # COEFFICIENT RESULTS
    
    coefficient_table <- data.frame(
      Tau = tau,
      Model = model,
      Lambda = lambda_final,
      Parameter = param_names,
      Estimate =
        round(
          fit_final$beta,
          4
        ),
      CI_Lower_95 =
        round(
          ci_lower,
          4
        ),
      CI_Upper_95 =
        round(
          ci_upper,
          4
        )
    )
    master_coefficients <- rbind(
      master_coefficients,
      coefficient_table
    )
    
    # PERFORMANCE RESULTS
    
    performance_table <- data.frame(
      Tau = tau,
      Model = model,
      Lambda = lambda_final,
      Train_MAE =
        round(
          train_mae,
          4
        ),
      Train_Quantile_Loss =
        round(
          train_qloss,
          4
        ),
      Test_MAE =
        round(
          test_mae,
          4
        ),
      Test_Quantile_Loss =
        round(
          test_qloss,
          4
        )
    )
    master_performance <- rbind(
      master_performance,
      performance_table
    )
  
    # DISPLAY FINAL MODEL RESULT
    
    cat(
      "\nSelected lambda:",
      lambda_final,
      "\n"
    )
    cat(
      "Test MAE:",
      round(
        test_mae,
        6
      ),
      "\n"
    )
    cat(
      "Test Quantile Loss:",
      round(
        test_qloss,
        6
      ),
      "\n"
    )
  }
}

# 34. FINAL COEFFICIENT RESULTS
cat(
  "\n\n\n"
)
cat(
  "FINAL COEFFICIENT ESTIMATES WITH 95% BOOTSTRAP CI\n"
)
cat(
  "\n"
)
# Print every coefficient row (15 parameters x 3 models x 7 quantiles).
print.data.frame(
  master_coefficients,
  row.names = FALSE
)

# 35. FINAL PERFORMANCE RESULTS
cat(
  "\n\n\n"
)
cat(
  "FINAL MODEL PERFORMANCE\n"
)
cat(
  "\n"
)
print.data.frame(
  master_performance,
  row.names = FALSE
)

# 36. FINAL ARQR ADAPTIVE WEIGHTS
cat(
  "\n\n\n"
)
cat(
  "FINAL ARQR ADAPTIVE WEIGHTS\n"
)
cat(
  "\n"
)
print.data.frame(
  master_weights,
  row.names = FALSE
)
# 37. BEST MODEL BY QUANTILE

# Model selection is based on OUT-OF-SAMPLE QUANTILE LOSS.

best_models <- do.call(
  rbind,
  lapply(
    taus,
    function(tau_value) {
      tmp <- master_performance[
        master_performance$Tau ==
          tau_value,
        ,
        drop = FALSE
      ]
      tmp[
        which.min(
          tmp$Test_Quantile_Loss
        ),
        ,
        drop = FALSE
      ]
    }
  )
)
cat(
  "\n\n\n"
)
cat(
  "BEST MODEL BY QUANTILE\n"
)
cat(
  "\n"
)
print.data.frame(
  best_models,
  row.names = FALSE
)
# 38. PERCENTAGE IMPROVEMENT RELATIVE TO QR
#
# Positive value = improvement over QR.

qr_reference <- master_performance[
  master_performance$Model == "QR",
c( "Tau", "Test_MAE", "Test_Quantile_Loss" )
]
comparison_results <- merge(
  master_performance,
  qr_reference,
  by = "Tau",
suffixes = c( "", "_QR" )
)
comparison_results$MAE_Improvement_Percent <-
  100 * (
    comparison_results$Test_MAE_QR -
      comparison_results$Test_MAE
  ) /
  comparison_results$Test_MAE_QR
comparison_results$QL_Improvement_Percent <-
  100 * (
    comparison_results$Test_Quantile_Loss_QR -
      comparison_results$Test_Quantile_Loss
  ) /
  comparison_results$Test_Quantile_Loss_QR
comparison_results <- comparison_results[
  comparison_results$Model != "QR",
]
cat(
  "\n\n\n"
)
cat(
  "IMPROVEMENT RELATIVE TO STANDARD QR\n"
)
cat(
  "\n"
)
print.data.frame(
  comparison_results[
    ,
c( "Tau", "Model", "Lambda", "Test_MAE", "Test_Quantile_Loss", "MAE_Improvement_Percent", "QL_Improvement_Percent" )
  ],
  row.names = FALSE
)

# 39. SAVE RESULTS

write.csv(
  selected_lambda,
  "Selected_Lambda_QR_RQR_ARQR_FINAL.csv",
  row.names = FALSE
)
write.csv(
  selected_lambda,
  "Selected_Lambda_QR_RQR_ARQR_COMPLETE.csv",
  row.names = FALSE
)
write.csv(
  lambda_results,
  "Lambda_Validation_QR_RQR_ARQR_FINAL.csv",
  row.names = FALSE
)
write.csv(
  master_coefficients,
  "Coefficients_QR_RQR_ARQR_FINAL.csv",
  row.names = FALSE
)
write.csv(
  master_coefficients,
  "Coefficients_QR_RQR_ARQR_COMPLETE.csv",
  row.names = FALSE
)
write.csv(
  master_performance,
  "Performance_QR_RQR_ARQR_FINAL.csv",
  row.names = FALSE
)
write.csv(
  master_weights,
  "Adaptive_Weights_ARQR_FINAL.csv",
  row.names = FALSE
)
write.csv(
  comparison_results,
  "QR_RQR_ARQR_Improvement_Comparison_FINAL.csv",
  row.names = FALSE
)

# 40. COMPLETION
cat(
  "\n\n\n"
)
cat(
  "FINAL CORRECTED QR / RQR / ARQR ANALYSIS COMPLETED\n"
)
cat(
  "\n"
)

write.csv(partition_summary, "Chronological_Partition_Summary.csv", row.names = FALSE)

# SECTION 2. TEMPORAL-DEPENDENCE DIAGNOSTICS

# SEPARATE TEMPORAL-DEPENDENCE DIAGNOSTICS
# QR / RQR / ARQR: reviewer response
#
# EXECUTION: This section follows the main analysis in this same R script.
# It refits each final model
# (without repeating the bootstrap) to obtain training residuals for the
# temporal-dependence diagnostics.
#
# Diagnostics are calculated separately by country and by uninterrupted
# sequences of consecutive calendar years. Countries and missing-year gaps
# are never joined together.

required_objects <- c(
  "dat", "taus", "models", "train_full_idx", "X_train_full",
  "y_train_full", "selected_lambda", "p_cont", "gamma", "eps",
  "continuous_names", "fit_QR", "fit_penalized",
  "calculate_adaptive_weights"
)
missing_objects <- required_objects[
  !vapply(required_objects, exists, logical(1), envir = .GlobalEnv)
]
if (length(missing_objects) > 0L) {
  stop(
    "Run the complete main QR-RQR-ARQR script first, in this same R session. ",
    "The following required objects are missing: ",
    paste(missing_objects, collapse = ", ")
  )
}

if (!all(c("Country", "Year") %in% names(dat))) {
  stop("The main analysis data must contain Country and Year columns.")
}
if (nrow(X_train_full) != length(y_train_full) ||
    nrow(X_train_full) != length(train_full_idx)) {
  stop("The main training design matrix, response, and row indices do not match.")
}

# 2. FUNCTION: SPLIT RESIDUALS INTO GENUINELY CONSECUTIVE YEAR SEGMENTS

calculate_temporal_diagnostics <- function(
    year,
    residuals,
    minimum_lb_n = 8L,
    maximum_lb_lag = 5L
) {
  if (length(year) != length(residuals)) {
    stop("Year and residual vectors must have equal lengths.")
  }
  if (length(year) == 0L) return(data.frame())

  ord <- order(year)
  year <- as.integer(year[ord])
  residuals <- as.numeric(residuals[ord])

  if (anyDuplicated(year)) {
    stop("Duplicate calendar years found within a country. Resolve these before diagnostics.")
  }

  # A new segment begins whenever the next observation is not exactly
  # one calendar year after the previous observation.
  segment_id <- cumsum(c(TRUE, diff(year) != 1L))
  segment_values <- unique(segment_id)
  results <- vector("list", length(segment_values))

  for (j in seq_along(segment_values)) {
    take <- which(segment_id == segment_values[j])
    yr <- year[take]
    r <- residuals[take]
    n <- length(r)

    acf1 <- NA_real_
    lb_lag <- NA_integer_
    lb_stat <- NA_real_
    lb_p <- NA_real_
    status <- "Too few consecutive annual observations"

    if (n >= 3L && all(is.finite(r)) && is.finite(stats::sd(r)) && stats::sd(r) > 0) {
      acf_fit <- tryCatch(
        stats::acf(r, lag.max = 1L, plot = FALSE, demean = TRUE),
        error = function(e) NULL
      )
      if (!is.null(acf_fit)) {
        acf1 <- as.numeric(acf_fit$acf[2L])
        status <- "ACF(1) computed"
      }
    }

    if (n >= minimum_lb_n && all(is.finite(r)) &&
        is.finite(stats::sd(r)) && stats::sd(r) > 0) {
      lb_lag <- min(as.integer(maximum_lb_lag), as.integer(floor(n / 3L)))
      if (lb_lag >= 1L && lb_lag < n) {
        lb_fit <- tryCatch(
          stats::Box.test(r, lag = lb_lag, type = "Ljung-Box"),
          error = function(e) NULL
        )
        if (!is.null(lb_fit)) {
          lb_stat <- unname(as.numeric(lb_fit$statistic))
          lb_p <- unname(as.numeric(lb_fit$p.value))
          status <- "ACF(1) and Ljung-Box computed"
        } else {
          status <- "ACF(1) computed; Ljung-Box test failed"
        }
      } else {
        status <- "ACF(1) computed; insufficient observations for Ljung-Box lag"
      }
    } else if (n >= 3L && is.finite(acf1)) {
      status <- "ACF(1) computed; segment too short for Ljung-Box"
    } else if (n >= 3L) {
      status <- "Residuals constant/non-finite; diagnostics unavailable"
    }

    results[[j]] <- data.frame(
      Segment = j,
      Year_Start = min(yr),
      Year_End = max(yr),
      N_Years = n,
      ACF_Lag1 = acf1,
      Ljung_Box_Lag = lb_lag,
      Ljung_Box_Statistic = lb_stat,
      Ljung_Box_P_Value = lb_p,
      Diagnostic_Status = status,
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, results)
}
# 3. RE-FIT THE FINAL TRAINING MODELS AND CALCULATE RESIDUAL DIAGNOSTICS

# The final training design matrix and scaling are taken directly from the
# completed main analysis. The selected lambda is reused without retuning.
# ARQR adaptive weights are recalculated from the complete training sample,
# exactly as in the main final-model estimation.

all_diagnostics <- list()
all_residuals <- list()
diag_counter <- 0L
resid_counter <- 0L

train_meta <- data.frame(
  Country = as.character(dat$Country[train_full_idx]),
  Year = as.integer(dat$Year[train_full_idx]),
  stringsAsFactors = FALSE
)

for (tau_value in taus) {
  for (model_name in models) {
    cat("\nTemporal diagnostics: model =", model_name,
        "| tau =", tau_value, "\n")

    if (model_name == "QR") {
      final_fit_diag <- fit_QR(
        X = X_train_full,
        y = y_train_full,
        tau = tau_value
      )
      lambda_used <- 0
    } else {
      lambda_row <- selected_lambda[
        selected_lambda$Tau == tau_value &
          selected_lambda$Model == model_name,
        , drop = FALSE
      ]
      if (nrow(lambda_row) != 1L) {
        stop("Could not identify exactly one selected lambda for ",
             model_name, " at tau = ", tau_value, ".")
      }
      lambda_used <- lambda_row$Selected_Lambda

      adaptive_weights <- NULL
      if (model_name == "ARQR") {
        weight_info <- calculate_adaptive_weights(
          X = X_train_full,
          y = y_train_full,
          tau = tau_value,
          gamma = gamma,
          eps = eps
        )
        adaptive_weights <- weight_info$adaptive_weights
      }

      final_fit_diag <- fit_penalized(
        X = X_train_full,
        y = y_train_full,
        tau = tau_value,
        model = model_name,
        lambda = lambda_used,
        gamma = gamma,
        eps = eps,
        adaptive_weights_external = adaptive_weights
      )
    }

    residual_vec <- as.numeric(y_train_full - final_fit_diag$yhat)
    if (length(residual_vec) != nrow(train_meta)) {
      stop("Residual and training metadata lengths do not match.")
    }

    residual_data <- data.frame(
      Country = train_meta$Country,
      Year = train_meta$Year,
      Residual = residual_vec,
      Tau = tau_value,
      Model = model_name,
      Lambda = lambda_used,
      stringsAsFactors = FALSE
    )
    resid_counter <- resid_counter + 1L
    all_residuals[[resid_counter]] <- residual_data

    for (country_value in unique(residual_data$Country)) {
      country_data <- residual_data[
        residual_data$Country == country_value,
        , drop = FALSE
      ]
      country_diag <- calculate_temporal_diagnostics(
        year = country_data$Year,
        residuals = country_data$Residual,
        minimum_lb_n = 8L,
        maximum_lb_lag = 5L
      )
      if (nrow(country_diag) > 0L) {
        country_diag$Tau <- tau_value
        country_diag$Model <- model_name
        country_diag$Lambda <- lambda_used
        country_diag$Country <- country_value
        country_diag <- country_diag[, c(
          "Tau", "Model", "Lambda", "Country", "Segment",
          "Year_Start", "Year_End", "N_Years", "ACF_Lag1",
          "Ljung_Box_Lag", "Ljung_Box_Statistic",
          "Ljung_Box_P_Value", "Diagnostic_Status"
        )]
        diag_counter <- diag_counter + 1L
        all_diagnostics[[diag_counter]] <- country_diag
      }
    }
  }
}


# 4. COMBINE, DISPLAY, AND SAVE RESULTS

residual_results <- do.call(rbind, all_residuals)
diagnostic_results <- do.call(rbind, all_diagnostics)

cat("\n\n")
cat("COUNTRY-SPECIFIC RESIDUAL TEMPORAL-DEPENDENCE DIAGNOSTICS\n")
cat("ACF(1) and Ljung-Box tests use uninterrupted consecutive calendar years\n")
cat("\n")
print(diagnostic_results, row.names = FALSE)

# Summary: number of country-segments with a computable Ljung-Box test and
# number significant at the 5% level, for each model and quantile.
summary_results <- do.call(rbind, lapply(split(
  diagnostic_results,
  interaction(diagnostic_results$Model, diagnostic_results$Tau, drop = TRUE)
), function(z) {
  valid <- is.finite(z$Ljung_Box_P_Value)
  data.frame(
    Model = z$Model[1],
    Tau = z$Tau[1],
    Country_Segments = nrow(z),
    Ljung_Box_Tests_Computed = sum(valid),
    Significant_At_5_Percent = sum(z$Ljung_Box_P_Value[valid] < 0.05),
    stringsAsFactors = FALSE
  )
}))
summary_results <- summary_results[order(summary_results$Model, summary_results$Tau), ]

cat("\n\n")
cat("SUMMARY OF LJUNG-BOX TESTS BY MODEL AND QUANTILE\n")
cat("\n")
print(summary_results, row.names = FALSE)

write.csv(
  diagnostic_results,
  "Temporal_Dependence_Diagnostics_QR_RQR_ARQR_FINAL.csv",
  row.names = FALSE
)
write.csv(
  summary_results,
  "Temporal_Dependence_Diagnostics_Summary_QR_RQR_ARQR_FINAL.csv",
  row.names = FALSE
)
write.csv(
  residual_results,
  "Training_Residuals_QR_RQR_ARQR_FINAL.csv",
  row.names = FALSE
)

cat("\nSaved three files in the current R working directory:\n")
cat("1. Temporal_Dependence_Diagnostics_QR_RQR_ARQR_FINAL.csv\n")
cat("2. Temporal_Dependence_Diagnostics_Summary_QR_RQR_ARQR_FINAL.csv\n")
cat("3. Training_Residuals_QR_RQR_ARQR_FINAL.csv\n")
cat("\nTemporal-dependence diagnostics completed.\n")

# Interpretation:
# - ACF_Lag1 is the first-order residual autocorrelation estimate.
# - Ljung_Box_P_Value < 0.05 indicates evidence of residual autocorrelation
#   up to the reported lag.
# - Segments shorter than 8 consecutive years are retained in the output,
#   but a Ljung-Box p-value is not calculated for them.
# - These are in-sample training residual diagnostics. They assess remaining
#   temporal dependence; they do not imply that dependence has been removed.

# SECTION 3. SENSITIVITY ANALYSES

# SENSITIVITY ANALYSES FOR THE PANEL QR / RQR / ARQR STUDY
#
# EXECUTION: This section follows the main analysis and temporal diagnostics
# in this same R script. Do not clear the workspace between sections.
#
# Sensitivity A (Comment 2):
#   Compare 2-, 3-, and 4-year within-country moving-block bootstrap intervals.
#   Lambda is held at the value selected in the main analysis.
#   ARQR weights are recalculated in every bootstrap replication.
#
# Sensitivity B (Comment 3):
#   Alternative chronological partition:
#   Training: 1998-2017; testing: 2018-2021.
#   Within training, earliest 75% = estimation, latest 25% = validation.
#   Lambda is reselected using only the alternative estimation/validation data.
#   All scaling is estimated from the relevant training/estimation sample.


#  USER SETTINGS 
set.seed(20261209)

BLOCK_LENGTHS <- c(2L, 3L, 4L)
B_SENS <- 500L
ALT_TRAIN_END_YEAR <- 2017L
ALT_ESTIMATION_PROPORTION <- 0.75

#  CHECK MAIN OBJECTS 
required_objects <- c(
  "dat", "y", "X_raw", "continuous_names", "p_cont", "p_fe",
  "param_names", "taus", "models", "lambda_grid", "selected_lambda",
  "gamma", "eps", "fit_QR", "fit_penalized",
  "calculate_adaptive_weights", "quantile_loss"
)

missing_objects <- required_objects[
  !vapply(required_objects, exists, logical(1), inherits = TRUE)
]

if (length(missing_objects) > 0L) {
  stop(
    "The following objects are missing: ",
    paste(missing_objects, collapse = ", "),
    ". Run the complete main analysis script first, then run this script ",
    "in the same R session."
  )
}

if (!("Year" %in% names(dat))) stop("The data must contain a Year column.")
if (!("Country" %in% names(dat))) stop("The data must contain a Country column.")

scale_from_training <- function(X_train_raw, X_new_raw, p_cont) {
  X_train <- as.matrix(X_train_raw)
  X_new <- as.matrix(X_new_raw)

  mu <- colMeans(X_train[, seq_len(p_cont), drop = FALSE])
  ss <- apply(X_train[, seq_len(p_cont), drop = FALSE], 2, sd)
  ss[!is.finite(ss) | ss == 0] <- 1

  X_train[, seq_len(p_cont)] <- sweep(
    sweep(X_train[, seq_len(p_cont), drop = FALSE], 2, mu, "-"),
    2, ss, "/"
  )
  X_new[, seq_len(p_cont)] <- sweep(
    sweep(X_new[, seq_len(p_cont), drop = FALSE], 2, mu, "-"),
    2, ss, "/"
  )

  list(train = X_train, new = X_new, center = mu, scale = ss)
}

scale_estimation_validation <- function(X_est_raw, X_val_raw, p_cont) {
  X_est <- as.matrix(X_est_raw)
  X_val <- as.matrix(X_val_raw)

  mu <- colMeans(X_est[, seq_len(p_cont), drop = FALSE])
  ss <- apply(X_est[, seq_len(p_cont), drop = FALSE], 2, sd)
  ss[!is.finite(ss) | ss == 0] <- 1

  X_est[, seq_len(p_cont)] <- sweep(
    sweep(X_est[, seq_len(p_cont), drop = FALSE], 2, mu, "-"),
    2, ss, "/"
  )
  X_val[, seq_len(p_cont)] <- sweep(
    sweep(X_val[, seq_len(p_cont), drop = FALSE], 2, mu, "-"),
    2, ss, "/"
  )

  list(est = X_est, validation = X_val)
}

make_country_chronological_split <- function(data, train_end_year) {
  train <- which(data$Year <= train_end_year)
  test <- which(data$Year > train_end_year)

  # Confirm that every country contributes observations to both periods.
  for (cc in levels(data$Country)) {
    ntr <- sum(data$Country[train] == cc)
    nte <- sum(data$Country[test] == cc)
    if (ntr < 4L || nte < 1L) {
      stop("Insufficient training/test observations for country: ", cc)
    }
  }

  list(
    train = train[order(data$Country[train], data$Year[train])],
    test = test[order(data$Country[test], data$Year[test])]
  )
}

make_country_est_validation <- function(data, train_ids, proportion = 0.75) {
  est <- integer(0)
  val <- integer(0)

  for (cc in levels(data$Country)) {
    ids <- train_ids[data$Country[train_ids] == cc]
    ids <- ids[order(data$Year[ids])]
    n <- length(ids)
    ne <- floor(proportion * n)
    ne <- max(1L, min(ne, n - 1L))
    est <- c(est, ids[seq_len(ne)])
    val <- c(val, ids[(ne + 1L):n])
  }

  list(
    estimation = est[order(data$Country[est], data$Year[est])],
    validation = val[order(data$Country[val], data$Year[val])]
  )
}

sample_calendar_blocks <- function(meta, block_length) {
  sampled_ids <- integer(0)

  for (cc in levels(droplevels(meta$Country))) {
    z <- meta[meta$Country == cc, , drop = FALSE]
    z <- z[order(z$Year), , drop = FALSE]
    n <- nrow(z)

    if (n < block_length) {
      stop("Block length ", block_length,
           " exceeds training observations for ", as.character(cc))
    }

    valid <- list()
    for (s in seq_len(n - block_length + 1L)) {
      pos <- s:(s + block_length - 1L)
      if (all(diff(z$Year[pos]) == 1L)) {
        valid[[length(valid) + 1L]] <- pos
      }
    }

    if (length(valid) == 0L) {
      stop("No consecutive calendar block of length ", block_length,
           " for country ", as.character(cc))
    }

    pos_sample <- integer(0)
    while (length(pos_sample) < n) {
      chosen <- sample.int(length(valid), 1L)
      pos_sample <- c(pos_sample, valid[[chosen]])
    }

    pos_sample <- pos_sample[seq_len(n)]
    sampled_ids <- c(sampled_ids, z$RowID[pos_sample])
  }

  sampled_ids
}


# SENSITIVITY A: BOOTSTRAP BLOCK-LENGTH COMPARISON

cat("\n\n")
cat("SENSITIVITY A: MOVING-BLOCK LENGTHS 2, 3 AND 4 YEARS\n")
cat("\n")
cat("Bootstrap replications per model/quantile/block length:", B_SENS, "\n")

block_sensitivity_results <- list()
out_index <- 1L

# Reconstruct the main 80% chronological training set used in the main script.
main_split <- chronological_country_split(dat, proportion = 0.80)
main_train_ids <- main_split$train

# Match the original main analysis' training-sample scaling.
X_main_raw <- X_raw[main_train_ids, , drop = FALSE]
y_main <- y[main_train_ids]
main_scaled <- scale_from_training(X_main_raw, X_main_raw, p_cont)
X_main <- main_scaled$train

main_meta <- data.frame(
  OriginalRow = main_train_ids,
  Country = dat$Country[main_train_ids],
  Year = as.integer(dat$Year[main_train_ids])
)
main_meta <- main_meta[
  order(main_meta$Country, main_meta$Year),
  ,
  drop = FALSE
]

# Reorder design and response consistently with metadata.
main_order <- match(main_meta$OriginalRow, main_train_ids)
X_main <- X_main[main_order, , drop = FALSE]
y_main_ordered <- y_main[main_order]

# RowID must refer to the positions in the chronologically ordered matrices.
main_meta$RowID <- seq_len(nrow(main_meta))

for (tau in taus) {
  for (model in models) {

    cat("\nBlock sensitivity | Model:", model, "| Tau:", tau, "\n")

    lambda_value <- 0
    if (model != "QR") {
      tmp_lambda <- selected_lambda[
        selected_lambda$Tau == tau & selected_lambda$Model == model,
        "Selected_Lambda"
      ]
      if (length(tmp_lambda) != 1L || !is.finite(tmp_lambda)) {
        stop("Could not identify the main-analysis lambda for ",
             model, " at tau = ", tau)
      }
      lambda_value <- as.numeric(tmp_lambda)
    }

    # Point estimate under the main analysis.
    if (model == "QR") {
      point_fit <- fit_QR(X_main, y_main_ordered, tau)
      point_beta <- point_fit$beta
    } else {
      full_weights <- NULL
      if (model == "ARQR") {
        full_weights <- calculate_adaptive_weights(
          X_main, y_main_ordered, tau, gamma, eps
        )$adaptive_weights
      }
      point_fit <- fit_penalized(
        X = X_main, y = y_main_ordered, tau = tau,
        model = model, lambda = lambda_value,
        gamma = gamma, eps = eps,
        adaptive_weights_external = full_weights
      )
      point_beta <- point_fit$beta
    }

    for (bl in BLOCK_LENGTHS) {
      cat("  Block length:", bl, "\n")

      boot_beta <- matrix(
        NA_real_, nrow = B_SENS, ncol = length(param_names)
      )
      colnames(boot_beta) <- param_names

      for (b in seq_len(B_SENS)) {
        sampled_original_rows <- try(
          sample_calendar_blocks(main_meta, bl),
          silent = TRUE
        )
        if (inherits(sampled_original_rows, "try-error")) next

        # RowID in main_meta is the row position in X_main.
        xb <- X_main[sampled_original_rows, , drop = FALSE]
        yb <- y_main_ordered[sampled_original_rows]

        boot_weights <- NULL
        if (model == "ARQR") {
          wi <- try(
            calculate_adaptive_weights(xb, yb, tau, gamma, eps),
            silent = TRUE
          )
          if (inherits(wi, "try-error")) next
          boot_weights <- wi$adaptive_weights
        }

        fb <- try(
          if (model == "QR") {
            fit_QR(xb, yb, tau)
          } else {
            fit_penalized(
              X = xb, y = yb, tau = tau,
              model = model, lambda = lambda_value,
              gamma = gamma, eps = eps,
              adaptive_weights_external = boot_weights
            )
          },
          silent = TRUE
        )

        if (!inherits(fb, "try-error") &&
            length(fb$beta) == length(param_names) &&
            all(is.finite(fb$beta))) {
          boot_beta[b, ] <- fb$beta
        }

        if (b %% 50L == 0L) {
          cat("    Bootstrap:", b, "/", B_SENS, "\n")
          flush.console()
        }
      }

      success_n <- sum(complete.cases(boot_beta))
      if (success_n < 20L) {
        warning("Fewer than 20 successful bootstrap fits for ",
                model, ", tau=", tau, ", block=", bl)
      }

      lo <- apply(boot_beta, 2, function(z) {
        if (all(is.na(z))) return(NA_real_)
        as.numeric(quantile(z, 0.025, na.rm = TRUE, names = FALSE))
      })
      hi <- apply(boot_beta, 2, function(z) {
        if (all(is.na(z))) return(NA_real_)
        as.numeric(quantile(z, 0.975, na.rm = TRUE, names = FALSE))
      })

      block_tab <- data.frame(
        Tau = tau,
        Model = model,
        Block_Length = bl,
        Lambda = lambda_value,
        Parameter = param_names,
        Estimate = as.numeric(point_beta),
        CI_Lower_95 = as.numeric(lo),
        CI_Upper_95 = as.numeric(hi),
        CI_Excludes_Zero = ifelse(
          is.na(lo) | is.na(hi), NA,
          lo > 0 | hi < 0
        ),
        Bootstrap_Success = success_n,
        Bootstrap_Failure = B_SENS - success_n,
        Average_Interval_Length = as.numeric(hi - lo)
      )

      block_sensitivity_results[[out_index]] <- block_tab
      out_index <- out_index + 1L

      cat("    Successful bootstrap fits:", success_n, "/", B_SENS, "\n")
      print(block_tab, row.names = FALSE)
      flush.console()
    }
  }
}

block_sensitivity_table <- do.call(rbind, block_sensitivity_results)

# Compare whether zero-exclusion decisions change relative to the 3-year block.
block_decision_comparison <- do.call(
  rbind,
  lapply(split(
    block_sensitivity_table,
    interaction(block_sensitivity_table$Tau,
                block_sensitivity_table$Model,
                block_sensitivity_table$Parameter,
                drop = TRUE)
  ), function(z) {
    z <- z[order(z$Block_Length), , drop = FALSE]
    data.frame(
      Tau = z$Tau[1],
      Model = z$Model[1],
      Parameter = as.character(z$Parameter[1]),
      Excludes_Zero_Block2 = z$CI_Excludes_Zero[z$Block_Length == 2],
      Excludes_Zero_Block3 = z$CI_Excludes_Zero[z$Block_Length == 3],
      Excludes_Zero_Block4 = z$CI_Excludes_Zero[z$Block_Length == 4],
      Stable_Across_Block_Lengths = if (all(!is.na(z$CI_Excludes_Zero))) {
        length(unique(z$CI_Excludes_Zero)) == 1L
      } else {
        NA
      }
    )
  })
)

cat("\n\nBLOCK-LENGTH SENSITIVITY: SUMMARY OF ZERO-EXCLUSION DECISIONS\n")
print(block_decision_comparison, row.names = FALSE)

write.csv(
  block_sensitivity_table,
  "Sensitivity_Block_Length_All_Coefficients.csv",
  row.names = FALSE
)
write.csv(
  block_decision_comparison,
  "Sensitivity_Block_Length_Zero_Exclusion_Comparison.csv",
  row.names = FALSE
)

# SENSITIVITY B: ALTERNATIVE CHRONOLOGICAL TRAIN/TEST PARTITION

cat("\n\n")
cat("SENSITIVITY B: ALTERNATIVE CHRONOLOGICAL PARTITION\n")
cat("Training through", ALT_TRAIN_END_YEAR,
    "| Testing after", ALT_TRAIN_END_YEAR, "\n")
cat("\n")

alt_split <- make_country_chronological_split(
  dat, train_end_year = ALT_TRAIN_END_YEAR
)
alt_train_ids <- alt_split$train
alt_test_ids <- alt_split$test

alt_inner <- make_country_est_validation(
  dat, alt_train_ids,
  proportion = ALT_ESTIMATION_PROPORTION
)
alt_est_ids <- alt_inner$estimation
alt_val_ids <- alt_inner$validation

alt_partition_summary <- do.call(
  rbind,
  lapply(levels(dat$Country), function(cc) {
    data.frame(
      Country = cc,
      Estimation_Start = min(dat$Year[alt_est_ids][dat$Country[alt_est_ids] == cc]),
      Estimation_End = max(dat$Year[alt_est_ids][dat$Country[alt_est_ids] == cc]),
      Validation_Start = min(dat$Year[alt_val_ids][dat$Country[alt_val_ids] == cc]),
      Validation_End = max(dat$Year[alt_val_ids][dat$Country[alt_val_ids] == cc]),
      Training_End = max(dat$Year[alt_train_ids][dat$Country[alt_train_ids] == cc]),
      Test_Start = min(dat$Year[alt_test_ids][dat$Country[alt_test_ids] == cc]),
      Test_End = max(dat$Year[alt_test_ids][dat$Country[alt_test_ids] == cc])
    )
  })
)

cat("\nALTERNATIVE CHRONOLOGICAL PARTITION BY COUNTRY\n")
print(alt_partition_summary, row.names = FALSE)

# Estimation and validation scaling for tuning.
X_alt_est_raw <- X_raw[alt_est_ids, , drop = FALSE]
X_alt_val_raw <- X_raw[alt_val_ids, , drop = FALSE]
alt_tune_scaled <- scale_estimation_validation(
  X_alt_est_raw, X_alt_val_raw, p_cont
)
X_alt_est <- alt_tune_scaled$est
X_alt_val <- alt_tune_scaled$validation
y_alt_est <- y[alt_est_ids]
y_alt_val <- y[alt_val_ids]

# Retune RQR and ARQR using ONLY the alternative estimation/validation data.
alt_selected_lambda <- data.frame()

for (tau in taus) {
  for (model in c("RQR", "ARQR")) {
    cat("\nAlternative tuning | Model:", model, "| Tau:", tau, "\n")

    tune_weights <- NULL
    if (model == "ARQR") {
      tune_weights <- calculate_adaptive_weights(
        X_alt_est, y_alt_est, tau, gamma, eps
      )$adaptive_weights
    }

    val_loss <- rep(NA_real_, length(lambda_grid))
    for (k in seq_along(lambda_grid)) {
      ff <- try(
        fit_penalized(
          X = X_alt_est, y = y_alt_est, tau = tau,
          model = model, lambda = lambda_grid[k],
          gamma = gamma, eps = eps,
          adaptive_weights_external = tune_weights
        ),
        silent = TRUE
      )

      if (!inherits(ff, "try-error") && all(is.finite(ff$beta))) {
        pred <- as.vector(cbind(1, X_alt_val) %*% ff$beta)
        val_loss[k] <- quantile_loss(y_alt_val, pred, tau)
      }
    }

    if (!any(is.finite(val_loss))) {
      stop("All alternative validation fits failed for ",
           model, " at tau=", tau)
    }

    best_k <- which.min(val_loss)
    alt_selected_lambda <- rbind(
      alt_selected_lambda,
      data.frame(
        Tau = tau,
        Model = model,
        Selected_Lambda = lambda_grid[best_k],
        Validation_Quantile_Loss = val_loss[best_k]
      )
    )
    cat("  Selected lambda:", lambda_grid[best_k],
        "| Validation QL:", val_loss[best_k], "\n")
  }
}

# Refit using the complete alternative training period.
X_alt_train_raw <- X_raw[alt_train_ids, , drop = FALSE]
X_alt_test_raw <- X_raw[alt_test_ids, , drop = FALSE]
alt_final_scaled <- scale_from_training(
  X_alt_train_raw, X_alt_test_raw, p_cont
)
X_alt_train <- alt_final_scaled$train
X_alt_test <- alt_final_scaled$new
y_alt_train <- y[alt_train_ids]
y_alt_test <- y[alt_test_ids]

alt_performance <- list()
alt_coefficients <- list()
alt_index <- 1L

for (tau in taus) {
  for (model in models) {
    cat("\nAlternative test evaluation | Model:", model,
        "| Tau:", tau, "\n")

    lambda_value <- 0
    weights_final <- NULL

    if (model == "QR") {
      ff <- fit_QR(X_alt_train, y_alt_train, tau)
    } else {
      lambda_value <- alt_selected_lambda$Selected_Lambda[
        alt_selected_lambda$Tau == tau &
          alt_selected_lambda$Model == model
      ]

      if (model == "ARQR") {
        weights_final <- calculate_adaptive_weights(
          X_alt_train, y_alt_train, tau, gamma, eps
        )$adaptive_weights
      }

      ff <- fit_penalized(
        X = X_alt_train, y = y_alt_train, tau = tau,
        model = model, lambda = lambda_value,
        gamma = gamma, eps = eps,
        adaptive_weights_external = weights_final
      )
    }

    pred_test <- as.vector(cbind(1, X_alt_test) %*% ff$beta)
    residual <- y_alt_test - pred_test

    mse <- mean(residual^2)
    rmse <- sqrt(mse)
    mae <- mean(abs(residual))
    ql <- quantile_loss(y_alt_test, pred_test, tau)

    alt_performance[[alt_index]] <- data.frame(
      Tau = tau,
      Model = model,
      Lambda = lambda_value,
      Test_Start_Year = min(dat$Year[alt_test_ids]),
      Test_End_Year = max(dat$Year[alt_test_ids]),
      N_Test = length(y_alt_test),
      MSE = mse,
      RMSE = rmse,
      MAE = mae,
      Quantile_Loss = ql
    )

    alt_coefficients[[alt_index]] <- data.frame(
      Tau = tau,
      Model = model,
      Parameter = names(ff$beta),
      Estimate = as.numeric(ff$beta)
    )

    cat("  MSE:", round(mse, 6),
        "| RMSE:", round(rmse, 6),
        "| MAE:", round(mae, 6),
        "| QL:", round(ql, 6), "\n")

    alt_index <- alt_index + 1L
  }
}

alt_performance_table <- do.call(rbind, alt_performance)
alt_coefficient_table <- do.call(rbind, alt_coefficients)

# Refit the main chronological partition to calculate all four metrics
# consistently (the original main script stores MAE and quantile loss only).
main_test_ids <- chronological_country_split(dat, proportion = 0.80)$test
main_test_ids <- main_test_ids[order(dat$Country[main_test_ids],
                                     dat$Year[main_test_ids])]

X_main_train_raw <- X_raw[main_train_ids, , drop = FALSE]
X_main_test_raw <- X_raw[main_test_ids, , drop = FALSE]
main_eval_scaled <- scale_from_training(
  X_main_train_raw, X_main_test_raw, p_cont
)
X_main_eval_train <- main_eval_scaled$train
X_main_eval_test <- main_eval_scaled$new
y_main_eval_train <- y[main_train_ids]
y_main_eval_test <- y[main_test_ids]

main_performance_rows <- list()
main_perf_index <- 1L

for (tau in taus) {
  for (model in models) {
    lambda_value <- 0
    weights_final <- NULL

    if (model == "QR") {
      ff <- fit_QR(X_main_eval_train, y_main_eval_train, tau)
    } else {
      lambda_value <- selected_lambda$Selected_Lambda[
        selected_lambda$Tau == tau &
          selected_lambda$Model == model
      ]

      if (model == "ARQR") {
        weights_final <- calculate_adaptive_weights(
          X_main_eval_train, y_main_eval_train, tau, gamma, eps
        )$adaptive_weights
      }

      ff <- fit_penalized(
        X = X_main_eval_train, y = y_main_eval_train, tau = tau,
        model = model, lambda = lambda_value,
        gamma = gamma, eps = eps,
        adaptive_weights_external = weights_final
      )
    }

    pred_main <- as.vector(cbind(1, X_main_eval_test) %*% ff$beta)
    resid_main <- y_main_eval_test - pred_main
    main_mse <- mean(resid_main^2)

    main_performance_rows[[main_perf_index]] <- data.frame(
      Tau = tau,
      Model = model,
      Main_Lambda = lambda_value,
      Main_Test_MSE = main_mse,
      Main_Test_RMSE = sqrt(main_mse),
      Main_Test_MAE = mean(abs(resid_main)),
      Main_Test_Quantile_Loss = quantile_loss(
        y_main_eval_test, pred_main, tau
      )
    )
    main_perf_index <- main_perf_index + 1L
  }
}

main_performance_sensitivity <- do.call(rbind, main_performance_rows)

partition_performance_comparison <- merge(
  main_performance_sensitivity,
  alt_performance_table,
  by = c("Tau", "Model"),
  all = TRUE
)

cat("\n\nALTERNATIVE CHRONOLOGICAL PARTITION: PREDICTIVE PERFORMANCE\n")
print(alt_performance_table, row.names = FALSE)

cat("\n\nMAIN VERSUS ALTERNATIVE PARTITION COMPARISON\n")
print(partition_performance_comparison, row.names = FALSE)

# SAVE
write.csv(
  alt_partition_summary,
  "Sensitivity_Alternative_Chronological_Partition.csv",
  row.names = FALSE
)
write.csv(
  alt_selected_lambda,
  "Sensitivity_Alternative_Selected_Lambda.csv",
  row.names = FALSE
)
write.csv(
  alt_performance_table,
  "Sensitivity_Alternative_Test_Performance.csv",
  row.names = FALSE
)
write.csv(
  main_performance_sensitivity,
  "Sensitivity_Main_Test_Performance_Recalculated.csv",
  row.names = FALSE
)
write.csv(
  alt_coefficient_table,
  "Sensitivity_Alternative_Coefficients.csv",
  row.names = FALSE
)
write.csv(
  partition_performance_comparison,
  "Sensitivity_Main_vs_Alternative_Partition.csv",
  row.names = FALSE
)

cat("\n\n")
cat("BOTH SENSITIVITY ANALYSES COMPLETED\n")
cat("Files saved in:", getwd(), "\n")
cat("\n")
