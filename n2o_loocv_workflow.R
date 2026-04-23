# N2O modelling workflow for regular-grid vs geophysically informed sampling
# -----------------------------------------------------------------------
# This script:
#  1) Loads required packages (installs if missing)
#  2) Reads the Excel file
#  3) Standardizes/renames key columns and splits data by design
#  4) Performs automated predictor selection on the informed dataset
#  5) Runs LOOCV for ordinary kriging (OK), linear model (LM), and regression kriging (RK)
#  6) Computes performance metrics
#  7) Bootstraps a 95% CI for MAE difference (OK - RK)
#  8) Runs repeated subsampling experiments and summarizes mean metrics

# -----------------------------
# 1) Package setup
# -----------------------------
required_pkgs <- c("readxl", "dplyr", "sf", "gstat", "mgcv", "purrr", "randomForest", "terra")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  install.packages(missing_pkgs)
}

# Load packages
library(readxl)
library(dplyr)
library(sf)
library(gstat)
library(mgcv)
library(purrr)
library(randomForest)
library(terra)

# -----------------------------
# 2) Read data and convert design to factor
# -----------------------------
excel_path <- "C:/Users/au760175/OneDrive - Aarhus universitet/Documents/N2O Project/Modelling/Field_A/cumulative_EMI_GRS_Simplified.xlsx"
raw_df <- read_excel(excel_path)

# Study area shapefile used to define spatial prediction extent
study_area_path <- "C:/Users/au760175/OneDrive - Aarhus universitet/Documents/N2O Project/Paper Draft/first paper folder/first paper data/study_area.shp"
study_area <- st_read(study_area_path, quiet = TRUE)

# Use raster predictors directly (instead of predictor values from the tabular dataset)
use_raster_predictors <- TRUE
raster_predictor_paths <- c(
  th232 = "C:/Users/au760175/OneDrive - Aarhus universitet/Documents/N2O Project/Paper Draft/first paper folder/first paper data/th232.tif",
  u236 = "C:/Users/au760175/OneDrive - Aarhus universitet/Documents/N2O Project/Paper Draft/first paper folder/first paper data/U236.tif",
  countrate = "C:/Users/au760175/OneDrive - Aarhus universitet/Documents/N2O Project/Paper Draft/first paper folder/first paper data/CRT.tif",
  dem = "C:/Users/au760175/OneDrive - Aarhus universitet/Documents/N2O Project/Paper Draft/first paper folder/first paper data/DEM.tif",
  hcp1m = "C:/Users/au760175/OneDrive - Aarhus universitet/Documents/N2O Project/Paper Draft/first paper folder/first paper data/HCP1m.tif",
  hcp2m = "C:/Users/au760175/OneDrive - Aarhus universitet/Documents/N2O Project/Paper Draft/first paper folder/first paper data/HCP2m.tif",
  hcphm = "C:/Users/au760175/OneDrive - Aarhus universitet/Documents/N2O Project/Paper Draft/first paper folder/first paper data/HCPHm.tif",
  k40 = "C:/Users/au760175/OneDrive - Aarhus universitet/Documents/N2O Project/Paper Draft/first paper folder/first paper data/K40.tif",
  prp1m = "C:/Users/au760175/OneDrive - Aarhus universitet/Documents/N2O Project/Paper Draft/first paper folder/first paper data/PRP1m.tif",
  prp2m = "C:/Users/au760175/OneDrive - Aarhus universitet/Documents/N2O Project/Paper Draft/first paper folder/first paper data/PRP2m.tif",
  prphm = "C:/Users/au760175/OneDrive - Aarhus universitet/Documents/N2O Project/Paper Draft/first paper folder/first paper data/PRPHm.tif"
)
predictor_rasters <- NULL
if (use_raster_predictors) {
  predictor_rasters <- lapply(raster_predictor_paths, terra::rast)
} else {
  stop("This workflow is configured to use raster predictors. Set `use_raster_predictors <- TRUE`.")
}

# Standardize names to lower case to make downstream logic robust to capitalization
names(raw_df) <- tolower(names(raw_df))

# Harmonize key column names based on your file structure
# - grid -> design
# - long -> x, lat -> y
# - n2o_cumulative_recalculated (or n2o_n_kg_ha) -> cum_n2o
if (!"design" %in% names(raw_df) && "grid" %in% names(raw_df)) {
  raw_df <- raw_df %>% rename(design = grid)
}
if (!"x" %in% names(raw_df) && "long" %in% names(raw_df)) {
  raw_df <- raw_df %>% rename(x = long)
}
if (!"y" %in% names(raw_df) && "lat" %in% names(raw_df)) {
  raw_df <- raw_df %>% rename(y = lat)
}
if (!"cum_n2o" %in% names(raw_df) && "n2o_cumulative_recalculated" %in% names(raw_df)) {
  raw_df <- raw_df %>% rename(cum_n2o = n2o_cumulative_recalculated)
}
if (!"cum_n2o" %in% names(raw_df) && "n2o_n_kg_ha" %in% names(raw_df)) {
  raw_df <- raw_df %>% rename(cum_n2o = n2o_n_kg_ha)
}

# Convert design labels to lower-case and map "irregular" to "informed"
# so both naming conventions are accepted
raw_df <- raw_df %>%
  mutate(
    design = tolower(as.character(design)),
    design = ifelse(design %in% c("irregular", "informed"), "informed", design),
    design = factor(design)
  )

# Basic checks
required_cols <- c("design", "x", "y", "cum_n2o")
missing_required <- setdiff(required_cols, names(raw_df))
if (length(missing_required) > 0) {
  stop(sprintf("Missing required columns after renaming: %s", paste(missing_required, collapse = ", ")))
}

# -----------------------------
# 3) Split into regular and informed datasets
# -----------------------------
regular <- raw_df %>%
  filter(design == "regular") %>%
  select(x, y, cum_n2o)

informed_raw <- raw_df %>%
  filter(design == "informed")

# Keep core cols + all geophysical predictors (DO NOT drop rows with NA)
informed_raw <- informed_raw %>%
  select(x, y, cum_n2o, design, everything()) %>%
  distinct()

# Inspect data retained before modelling
cat("\n=== Data inspection before modelling ===\n")
cat(sprintf("Rows in regular dataset: %d\n", nrow(regular)))
cat(sprintf("Rows in informed dataset retained (no NA-row removal): %d\n", nrow(informed_raw)))
cat(sprintf("Rows with any NA in informed dataset: %d\n", sum(!stats::complete.cases(informed_raw))))
cat("\nPreview of retained regular data:\n")
print(utils::head(regular, 10))
cat("\nPreview of retained informed data:\n")
print(utils::head(informed_raw, 10))
cat("\nSummary of retained informed data:\n")
print(summary(informed_raw))

if (anyNA(regular$cum_n2o) || anyNA(informed_raw$cum_n2o)) {
  stop("Missing values found in cum_n2o. Response values cannot be NA for LOOCV modelling.")
}

# If enabled, overwrite informed predictor values using raster extraction at sample points
if (use_raster_predictors) {
  informed_sf <- st_as_sf(informed_raw, coords = c("x", "y"), remove = FALSE, crs = st_crs(study_area))
  informed_vect <- terra::vect(informed_sf)
  # Replace/add predictor columns using raster-based extraction one raster at a time
  for (nm in names(predictor_rasters)) {
    ext_vals <- terra::extract(predictor_rasters[[nm]], informed_vect)
    informed_raw[[tolower(nm)]] <- ext_vals[[2]]
  }
}

# -----------------------------
# 4) Automated predictor selection on informed dataset
#    (correlation filtering + backward stepwise AIC)
# -----------------------------
# Candidate predictors explicitly requested by user
requested_predictors <- tolower(c(
  "COUNTRATE", "HCP1m", "HCP2m", "HCPHm", "K40",
  "PRP1m", "PRP2m", "PRPHm", "TH232", "U236", "DEM"
))

# Manual predictor selection option:
# - Set `use_manual_predictors <- TRUE` and edit `manual_predictors` as needed.
# - Set `use_manual_predictors <- FALSE` to use automated selection.
use_manual_predictors <- TRUE
manual_predictors <- tolower(c(
  "countrate", "hcp1m", "hcp2m", "hcphm", "k40",
  "prp1m", "prp2m", "prphm", "th232", "u236", "dem"
))

# Keep only available requested predictors in informed_raw
candidate_predictors <- intersect(requested_predictors, names(informed_raw))
missing_requested <- setdiff(requested_predictors, candidate_predictors)
if (length(missing_requested) > 0) {
  warning(sprintf(
    "Requested predictors missing from informed_raw and excluded: %s",
    paste(missing_requested, collapse = ", ")
  ))
}

if (length(candidate_predictors) == 0) {
  stop("None of the requested candidate predictors were found in informed_raw.")
}

if (use_manual_predictors) {
  candidate_predictors <- intersect(manual_predictors, candidate_predictors)
  if (length(candidate_predictors) == 0) {
    stop("Manual predictor list is enabled, but none of those predictors exist in the dataset.")
  }
}

# Ensure all candidate predictors are numeric
non_numeric <- candidate_predictors[!vapply(informed_raw[candidate_predictors], is.numeric, logical(1))]
if (length(non_numeric) > 0) {
  stop(sprintf("Requested predictors are not numeric: %s", paste(non_numeric, collapse = ", ")))
}

# Median-impute candidate predictors so rows with NA are retained in modelling workflow
median_impute <- function(df, cols, stats_list = NULL) {
  out <- df
  if (is.null(stats_list)) {
    stats_list <- lapply(cols, function(nm) median(out[[nm]], na.rm = TRUE))
    names(stats_list) <- cols
  }
  for (nm in cols) {
    med <- stats_list[[nm]]
    if (!is.finite(med)) med <- 0
    miss <- is.na(out[[nm]])
    if (any(miss)) out[[nm]][miss] <- med
  }
  list(data = out, stats = stats_list)
}

informed_imputed_all <- median_impute(informed_raw, candidate_predictors)
informed_raw_for_model <- informed_imputed_all$data

# Correlation matrix among candidate predictors
pred_mat <- informed_raw_for_model %>% select(all_of(candidate_predictors))
cor_mat <- abs(cor(pred_mat, use = "pairwise.complete.obs"))

# Remove highly collinear predictors (|r| > 0.8),
# keeping predictor with stronger |cor| with cum_n2o
selected_predictors <- candidate_predictors
if (!use_manual_predictors) {
  repeat {
    if (length(selected_predictors) <= 1) break

    cm <- cor_mat[selected_predictors, selected_predictors, drop = FALSE]
    diag(cm) <- 0
    high_pairs <- which(cm > 0.8, arr.ind = TRUE)

    if (nrow(high_pairs) == 0) break

    # pick first unique pair i < j
    high_pairs <- high_pairs[high_pairs[, 1] < high_pairs[, 2], , drop = FALSE]
    if (nrow(high_pairs) == 0) break

    i <- high_pairs[1, 1]
    j <- high_pairs[1, 2]
    var_i <- colnames(cm)[i]
    var_j <- colnames(cm)[j]

    cor_i <- abs(cor(informed_raw_for_model[[var_i]], informed_raw_for_model$cum_n2o, use = "pairwise.complete.obs"))
    cor_j <- abs(cor(informed_raw_for_model[[var_j]], informed_raw_for_model$cum_n2o, use = "pairwise.complete.obs"))

    drop_var <- if (is.na(cor_i) && !is.na(cor_j)) {
      var_i
    } else if (!is.na(cor_i) && is.na(cor_j)) {
      var_j
    } else if (is.na(cor_i) && is.na(cor_j)) {
      var_j
    } else if (cor_i >= cor_j) {
      var_j
    } else {
      var_i
    }

    selected_predictors <- setdiff(selected_predictors, drop_var)
  }
}

if (length(selected_predictors) == 0) {
  stop("No predictors remained after correlation filtering.")
}

# Full model with remaining predictors, then backward stepwise (AIC)
# If manual predictor mode is enabled, we keep the manual list directly.
if (use_manual_predictors) {
  final_terms <- selected_predictors
} else {
  full_formula <- as.formula(paste("cum_n2o ~", paste(selected_predictors, collapse = " + ")))
  full_lm <- lm(full_formula, data = informed_raw_for_model)
  step_lm <- step(full_lm, direction = "backward", trace = 0)
  final_terms <- attr(terms(step_lm), "term.labels")
  if (length(final_terms) == 0) {
    stop("Stepwise procedure returned an intercept-only model. No predictors selected.")
  }
}

# Clean informed dataset with only chosen predictors
informed <- informed_raw %>%
  select(x, y, cum_n2o, all_of(final_terms))

# Re-apply median imputation on the final selected terms to preserve all rows
informed <- median_impute(informed, final_terms, informed_imputed_all$stats)$data

# -----------------------------
# 4b) Normalize modelling predictors before running LM/RK
# -----------------------------
normalize_numeric_cols <- function(df, cols) {
  out <- df
  for (nm in cols) {
    s <- stats::sd(out[[nm]], na.rm = TRUE)
    m <- mean(out[[nm]], na.rm = TRUE)
    if (!is.finite(s) || s == 0) {
      out[[nm]] <- 0
    } else {
      out[[nm]] <- (out[[nm]] - m) / s
    }
  }
  out
}

informed_norm <- normalize_numeric_cols(informed, final_terms)

cat("Predictors retained after correlation filtering:\n")
print(selected_predictors)
cat(ifelse(use_manual_predictors,
           "Predictors selected manually (stepwise skipped):\n",
           "Predictors retained after stepwise AIC:\n"))
print(final_terms)
cat("Predictors normalized before LM/RK modelling:\n")
print(final_terms)

# -----------------------------
# 5) LOOCV functions
# -----------------------------

# Robust variogram fitting helper used by kriging-based LOOCV functions.
# Falls back to a valid spherical model when fit.variogram is singular/unstable.
safe_fit_variogram <- function(v_emp, values_vec, model = "Sph") {
  # Starting values that are always positive
  psill0 <- stats::var(values_vec, na.rm = TRUE)
  if (!is.finite(psill0) || psill0 <= 0) psill0 <- 1e-6

  if ("dist" %in% names(v_emp)) {
    range0 <- max(v_emp$dist, na.rm = TRUE) / 3
  } else {
    range0 <- NA_real_
  }
  if (!is.finite(range0) || range0 <= 0) range0 <- 1

  nugget0 <- max(min(v_emp$gamma, na.rm = TRUE), 0)
  if (!is.finite(nugget0)) nugget0 <- 0

  initial_model <- vgm(psill = psill0, model = model, range = range0, nugget = nugget0)

  v_fit <- tryCatch(
    fit.variogram(v_emp, model = initial_model),
    error = function(e) NULL,
    warning = function(w) {
      suppressWarnings(tryCatch(fit.variogram(v_emp, model = initial_model), error = function(e) NULL))
    }
  )

  # Accept fit only if the model range is strictly positive
  if (is.null(v_fit) || any(!is.finite(v_fit$range)) || any(v_fit$range <= 0)) {
    # Fallback to a guaranteed positive-range model
    v_fit <- vgm(psill = psill0, model = model, range = max(range0, 1e-6), nugget = nugget0)
  }

  v_fit
}

# Automated variogram-model optimization for (residual) kriging:
# selects the variogram model with the lowest LOOCV RMSE on residuals.
optimize_variogram_model <- function(train_sf, formula_obj = resid ~ 1, models = c("Sph", "Exp", "Gau", "Mat")) {
  v_emp <- variogram(formula_obj, data = train_sf)
  response_name <- all.vars(formula_obj)[1]
  best_model <- NULL
  best_rmse <- Inf

  for (m in models) {
    kappas <- if (m == "Mat") c(0.3, 0.5, 1.0, 1.5) else NA_real_
    for (k in kappas) {
      initial <- if (is.na(k)) vgm(model = m) else vgm(model = m, kappa = k)
      fitted <- tryCatch(fit.variogram(v_emp, initial), error = function(e) NULL)
      if (is.null(fitted) || any(!is.finite(fitted$range)) || any(fitted$range <= 0)) {
        fitted <- safe_fit_variogram(v_emp, train_sf[[response_name]], model = m)
      }

      cv_rmse <- tryCatch(
        {
          cv <- krige.cv(formula_obj, locations = train_sf, model = fitted, nfold = nrow(train_sf))
          sqrt(mean(cv$residual^2, na.rm = TRUE))
        },
        error = function(e) Inf
      )

      if (is.finite(cv_rmse) && cv_rmse < best_rmse) {
        best_rmse <- cv_rmse
        best_model <- fitted
      }
    }
  }

  if (is.null(best_model)) {
    best_model <- safe_fit_variogram(v_emp, train_sf[[response_name]], model = "Sph")
  }

  best_model
}

# a) Ordinary Kriging LOOCV (regular data)
loocv_ok <- function(df, coord_cols = c("x", "y"), value_col = "cum_n2o") {
  n <- nrow(df)
  if (n < 5) stop("Need at least 5 points for robust variogram/LOOCV in loocv_ok().")

  observed <- numeric(n)
  predicted <- numeric(n)
  x_coord <- numeric(n)
  y_coord <- numeric(n)

  for (i in seq_len(n)) {
    train <- df[-i, , drop = FALSE]
    test <- df[i, , drop = FALSE]

    train_sf <- st_as_sf(train, coords = coord_cols, remove = FALSE)
    test_sf <- st_as_sf(test, coords = coord_cols, remove = FALSE)

    names(train_sf)[names(train_sf) == value_col] <- "value"
    names(test_sf)[names(test_sf) == value_col] <- "value"

    v_emp <- variogram(value ~ 1, data = train_sf)
    v_fit <- safe_fit_variogram(v_emp, train_sf$value, model = "Sph")

    kr_pred <- tryCatch(
      {
        kr <- krige(value ~ 1, locations = train_sf, newdata = test_sf, model = v_fit)
        as.numeric(kr$var1.pred)
      },
      error = function(e) mean(train_sf$value, na.rm = TRUE)
    )

    observed[i] <- test[[value_col]]
    predicted[i] <- kr_pred
    x_coord[i] <- test[[coord_cols[1]]]
    y_coord[i] <- test[[coord_cols[2]]]
  }

  tibble::tibble(
    x = x_coord,
    y = y_coord,
    observed = observed,
    predicted = predicted,
    error = observed - predicted
  )
}

# b) Linear model LOOCV (informed data)
loocv_lm <- function(df, response = "cum_n2o", coord_cols = c("x", "y")) {
  pred_cols <- setdiff(names(df), c(response, coord_cols))
  if (length(pred_cols) == 0) stop("No predictors available for loocv_lm().")

  fml <- as.formula(paste(response, "~", paste(pred_cols, collapse = " + ")))
  n <- nrow(df)

  observed <- numeric(n)
  predicted <- numeric(n)
  x_coord <- numeric(n)
  y_coord <- numeric(n)

  for (i in seq_len(n)) {
    train <- df[-i, , drop = FALSE]
    test <- df[i, , drop = FALSE]

    # Fold-wise imputation keeps all rows without deleting NA records
    imp <- median_impute(train, pred_cols)
    train <- imp$data
    test <- median_impute(test, pred_cols, imp$stats)$data

    fit <- lm(fml, data = train)
    pred <- predict(fit, newdata = test)

    observed[i] <- test[[response]]
    predicted[i] <- as.numeric(pred)
    x_coord[i] <- test[[coord_cols[1]]]
    y_coord[i] <- test[[coord_cols[2]]]
  }

  tibble::tibble(
    x = x_coord,
    y = y_coord,
    observed = observed,
    predicted = predicted,
    error = observed - predicted
  )
}

# c) Regression Kriging LOOCV (informed data)
loocv_rk <- function(df, response = "cum_n2o", coord_cols = c("x", "y")) {
  pred_cols <- setdiff(names(df), c(response, coord_cols))
  if (length(pred_cols) == 0) stop("No predictors available for loocv_rk().")

  fml <- as.formula(paste(response, "~", paste(pred_cols, collapse = " + ")))
  n <- nrow(df)

  observed <- numeric(n)
  predicted <- numeric(n)
  x_coord <- numeric(n)
  y_coord <- numeric(n)

  for (i in seq_len(n)) {
    train <- df[-i, , drop = FALSE]
    test <- df[i, , drop = FALSE]

    # Fold-wise imputation keeps all rows without deleting NA records
    imp <- median_impute(train, pred_cols)
    train <- imp$data
    test <- median_impute(test, pred_cols, imp$stats)$data

    # 1) Regression part
    lm_fit <- lm(fml, data = train)
    reg_pred_test <- as.numeric(predict(lm_fit, newdata = test))

    # 2) Residual kriging part
    train$resid <- residuals(lm_fit)

    train_sf <- st_as_sf(train, coords = coord_cols, remove = FALSE)
    test_sf <- st_as_sf(test, coords = coord_cols, remove = FALSE)

    v_fit <- optimize_variogram_model(train_sf, formula_obj = resid ~ 1)

    kr_resid_pred <- tryCatch(
      {
        kr_res <- krige(resid ~ 1, locations = train_sf, newdata = test_sf, model = v_fit)
        as.numeric(kr_res$var1.pred)
      },
      error = function(e) 0
    )
    rk_pred <- reg_pred_test + kr_resid_pred

    observed[i] <- test[[response]]
    predicted[i] <- as.numeric(rk_pred)
    x_coord[i] <- test[[coord_cols[1]]]
    y_coord[i] <- test[[coord_cols[2]]]
  }

  tibble::tibble(
    x = x_coord,
    y = y_coord,
    observed = observed,
    predicted = predicted,
    error = observed - predicted
  )
}

# d) Random Forest Kriging LOOCV (informed data)
loocv_rfk <- function(df, response = "cum_n2o", coord_cols = c("x", "y")) {
  pred_cols <- setdiff(names(df), c(response, coord_cols))
  if (length(pred_cols) == 0) stop("No predictors available for loocv_rfk().")

  n <- nrow(df)
  observed <- numeric(n)
  predicted <- numeric(n)
  x_coord <- numeric(n)
  y_coord <- numeric(n)

  for (i in seq_len(n)) {
    train <- df[-i, , drop = FALSE]
    test <- df[i, , drop = FALSE]

    imp <- median_impute(train, pred_cols)
    train <- imp$data
    test <- median_impute(test, pred_cols, imp$stats)$data
    train_x <- as.data.frame(train[, pred_cols, drop = FALSE])
    test_x <- as.data.frame(test[, pred_cols, drop = FALSE])
    train_x[] <- lapply(train_x, function(x) if (is.factor(x)) x else as.numeric(x))
    test_x[] <- lapply(test_x, function(x) if (is.factor(x)) x else as.numeric(x))

    rf_fit <- randomForest::randomForest(
      x = train_x,
      y = train[[response]]
    )
    rf_pred_test <- as.numeric(predict(rf_fit, newdata = test_x))

    train$resid <- train[[response]] - as.numeric(predict(rf_fit, newdata = train_x))
    train_sf <- st_as_sf(train, coords = coord_cols, remove = FALSE)
    test_sf <- st_as_sf(test, coords = coord_cols, remove = FALSE)

    v_fit <- optimize_variogram_model(train_sf, formula_obj = resid ~ 1)

    kr_resid_pred <- tryCatch(
      {
        kr_res <- krige(resid ~ 1, locations = train_sf, newdata = test_sf, model = v_fit)
        as.numeric(kr_res$var1.pred)
      },
      error = function(e) 0
    )

    observed[i] <- test[[response]]
    predicted[i] <- rf_pred_test + kr_resid_pred
    x_coord[i] <- test[[coord_cols[1]]]
    y_coord[i] <- test[[coord_cols[2]]]
  }

  tibble::tibble(
    x = x_coord,
    y = y_coord,
    observed = observed,
    predicted = predicted,
    error = observed - predicted
  )
}

# -----------------------------
# 6) Performance metrics helper
# -----------------------------
performance_metrics <- function(cv_df) {
  obs <- cv_df$observed
  pred <- cv_df$predicted
  err <- cv_df$error

  rmse <- sqrt(mean(err^2, na.rm = TRUE))
  mae <- mean(abs(err), na.rm = TRUE)
  me <- mean(err, na.rm = TRUE)

  sst <- sum((obs - mean(obs, na.rm = TRUE))^2, na.rm = TRUE)
  sse <- sum((obs - pred)^2, na.rm = TRUE)
  r2 <- ifelse(sst == 0, NA_real_, 1 - sse / sst)

  tibble::tibble(RMSE = rmse, MAE = mae, ME = me, R2 = r2)
}

# -----------------------------
# 6b) Visualization helpers: correlation, predictions, and error matrix
# -----------------------------
plot_correlation_matrix <- function(df, predictors, file_path) {
  if (length(predictors) < 2) return(invisible(NULL))
  corr <- cor(df %>% select(all_of(predictors)), use = "pairwise.complete.obs")
  png(filename = file_path, width = 1200, height = 1000, res = 140)
  op <- par(no.readonly = TRUE)
  on.exit({
    par(op)
    dev.off()
  }, add = TRUE)
  par(mar = c(10, 10, 4, 2))
  image(
    1:ncol(corr), 1:nrow(corr), t(corr[nrow(corr):1, ]),
    col = colorRampPalette(c("navy", "white", "firebrick"))(100),
    xaxt = "n", yaxt = "n", xlab = "", ylab = "", main = "Predictor correlation matrix"
  )
  axis(1, at = 1:ncol(corr), labels = colnames(corr), las = 2, cex.axis = 0.8)
  axis(2, at = 1:nrow(corr), labels = rev(rownames(corr)), las = 2, cex.axis = 0.8)
}

plot_cv_outputs <- function(cv_df, model_name, out_dir = "model_outputs") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  xlab_std <- expression("Observed cumulative N"[2]*"O ("*kg~N~ha^-1*")")
  ylab_std <- expression("Predicted cumulative N"[2]*"O ("*kg~N~ha^-1*")")
  title_prefix <- paste("LOOCV diagnostics:", gsub("_", " ", model_name))

  # Observed vs predicted
  png(file.path(out_dir, paste0("observed_vs_predicted_", model_name, ".png")), width = 1000, height = 800, res = 130)
  plot(cv_df$observed, cv_df$predicted,
       pch = 19, col = "steelblue",
       xlab = xlab_std, ylab = ylab_std,
       main = paste(title_prefix, "\nObserved vs Predicted"))
  abline(0, 1, col = "red", lwd = 2, lty = 2)
  legend("topleft", legend = c("Predictions", "1:1 line"), pch = c(19, NA), lty = c(NA, 2),
         col = c("steelblue", "red"), bty = "n")
  dev.off()

  # Error matrix (observed, predicted, error) pair plot
  png(file.path(out_dir, paste0("error_matrix_", model_name, ".png")), width = 1200, height = 1000, res = 130)
  pairs(
    data.frame(observed = cv_df$observed, predicted = cv_df$predicted, error = cv_df$error),
    main = paste(title_prefix, "\nError matrix (Observed, Predicted, Error)"),
    pch = 19, col = rgb(30, 100, 180, maxColorValue = 255, alpha = 140)
  )
  dev.off()

  # Error distribution
  png(file.path(out_dir, paste0("error_histogram_", model_name, ".png")), width = 1000, height = 800, res = 130)
  hist(cv_df$error, breaks = 20, col = "grey70", border = "white",
       main = paste(title_prefix, "\nPrediction error distribution"),
       xlab = expression("Error ("*kg~N~ha^-1*") = Observed - Predicted"))
  abline(v = 0, col = "red", lwd = 2, lty = 2)
  legend("topright", legend = c("Zero error"), lty = 2, col = "red", bty = "n")
  dev.off()
}

plot_cv_maps <- function(cv_df, model_name, out_dir = "model_outputs") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  if (!all(c("x", "y", "observed", "predicted", "error") %in% names(cv_df))) return(invisible(NULL))

  bb <- st_bbox(study_area)
  template <- terra::rast(
    xmin = bb["xmin"], xmax = bb["xmax"], ymin = bb["ymin"], ymax = bb["ymax"],
    ncols = 200, nrows = 200, crs = sf::st_crs(study_area)$wkt
  )
  terra::values(template) <- 1
  template <- terra::mask(template, terra::vect(study_area))

  # Robustly align point CRS with study-area CRS:
  # if coordinates look like lon/lat and study area is projected, transform from EPSG:4326.
  looks_lonlat <- max(abs(cv_df$x), na.rm = TRUE) <= 180 && max(abs(cv_df$y), na.rm = TRUE) <= 90
  area_is_projected <- !sf::st_is_longlat(study_area)
  pts_crs <- if (looks_lonlat && area_is_projected) 4326 else st_crs(study_area)
  pts_sf <- st_as_sf(cv_df, coords = c("x", "y"), remove = FALSE, crs = pts_crs)
  if (sf::st_crs(pts_sf) != sf::st_crs(study_area)) {
    pts_sf <- sf::st_transform(pts_sf, sf::st_crs(study_area))
  }

  # Build interpolation targets from template cells inside study area
  grid_pts <- terra::as.points(template, values = FALSE, na.rm = TRUE)
  grid_sf <- sf::st_as_sf(grid_pts)

  # IDW interpolation for each map layer, then map predictions back to raster template
  interp_to_raster <- function(var_name) {
    idw_sf <- gstat::idw(as.formula(paste0(var_name, " ~ 1")), locations = pts_sf, newdata = grid_sf, idp = 2.0)
    xy <- st_coordinates(idw_sf)
    xyz <- data.frame(x = xy[, 1], y = xy[, 2], z = idw_sf$var1.pred)
    r <- terra::rasterize(xyz[, c("x", "y")], template, field = xyz$z, fun = "mean")
    terra::focal(r, w = matrix(1, 3, 3), fun = mean, na.policy = "omit")
  }

  obs_r <- interp_to_raster("observed")
  pred_r <- interp_to_raster("predicted")
  err_r <- interp_to_raster("error")

  png(file.path(out_dir, paste0("spatial_output_map_", model_name, ".png")),
      width = 1800, height = 650, res = 130)
  op <- par(no.readonly = TRUE)
  on.exit({
    par(op)
    dev.off()
  }, add = TRUE)
  par(mfrow = c(1, 3), mar = c(4, 4, 3, 5))

  terra::plot(obs_r, main = paste("Observed surface (IDW) -", model_name),
              xlab = "X coordinate (m)", ylab = "Y coordinate (m)",
              col = hcl.colors(50, "YlOrRd"),
              plg = list(title = expression(kg~N~ha^-1)))
  plot(st_geometry(study_area), add = TRUE, border = "black", lwd = 1)

  terra::plot(pred_r, main = paste("Predicted surface (IDW) -", model_name),
              xlab = "X coordinate (m)", ylab = "Y coordinate (m)",
              col = hcl.colors(50, "YlGnBu"),
              plg = list(title = expression(kg~N~ha^-1)))
  plot(st_geometry(study_area), add = TRUE, border = "black", lwd = 1)

  terra::plot(err_r, main = paste("Error surface (IDW) -", model_name),
              xlab = "X coordinate (m)", ylab = "Y coordinate (m)",
              col = colorRampPalette(c("navy", "white", "firebrick"))(50),
              plg = list(title = expression(kg~N~ha^-1)))
  plot(st_geometry(study_area), add = TRUE, border = "black", lwd = 1)
}

# Build prediction grid constrained by the study-area shapefile extent
build_prediction_grid <- function(study_area_sf, n_cells = 120) {
  bb <- st_bbox(study_area_sf)
  cellsize <- max((bb$xmax - bb$xmin), (bb$ymax - bb$ymin)) / n_cells
  grid <- st_make_grid(study_area_sf, cellsize = cellsize, what = "centers")
  grid_sf <- st_sf(geometry = grid)
  valid_area <- st_make_valid(study_area_sf)
  inside <- as.vector(st_within(grid_sf, valid_area, sparse = FALSE))
  grid_sf[inside, , drop = FALSE]
}

# IDW interpolation for predictors so full-extent surfaces can be generated
interpolate_predictors_to_grid <- function(informed_df, predictors, grid_sf, coord_cols = c("x", "y")) {
  if (use_raster_predictors) {
    # Use raster values directly at grid points
    out <- grid_sf
    grid_vect <- terra::vect(out)
    for (p in predictors) {
      ext_vals <- terra::extract(predictor_rasters[[p]], grid_vect)
      out[[p]] <- ext_vals[[2]]
    }
    out$x <- st_coordinates(out)[, 1]
    out$y <- st_coordinates(out)[, 2]
    return(out)
  } else {
    # Fallback: interpolate predictors from sample points (IDW)
    pts <- st_as_sf(informed_df, coords = coord_cols, remove = FALSE, crs = st_crs(study_area))
    out <- grid_sf
    out$x <- st_coordinates(out)[, 1]
    out$y <- st_coordinates(out)[, 2]

    for (p in predictors) {
      idw_pred <- gstat::idw(as.formula(paste0(p, " ~ 1")), locations = pts, newdata = out, idp = 2.0)
      out[[p]] <- idw_pred$var1.pred
    }
    return(out)
  }
}

# Create full-extent prediction maps over study area (not only sampled points)
predict_surfaces_on_extent <- function(regular_df, informed_df, final_predictors, out_dir = "model_outputs") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  grid_sf <- build_prediction_grid(study_area)

  # Ordinary kriging surface from regular design
  reg_sf <- st_as_sf(regular_df, coords = c("x", "y"), remove = FALSE, crs = st_crs(study_area))
  names(reg_sf)[names(reg_sf) == "cum_n2o"] <- "value"
  v_emp_ok <- variogram(value ~ 1, reg_sf)
  v_fit_ok <- safe_fit_variogram(v_emp_ok, reg_sf$value, model = "Sph")
  ok_surface <- krige(value ~ 1, reg_sf, grid_sf, model = v_fit_ok)

  # Interpolate predictors to the grid for informed-design models
  grid_cov <- interpolate_predictors_to_grid(informed_df, final_predictors, grid_sf)

  # LM surface
  lm_formula <- as.formula(paste("cum_n2o ~", paste(final_predictors, collapse = " + ")))
  lm_fit <- lm(lm_formula, data = informed_df)
  grid_cov_df <- as.data.frame(sf::st_drop_geometry(grid_cov))
  grid_cov_df <- grid_cov_df[, final_predictors, drop = FALSE]
  # Impute missing grid predictors using training medians
  pred_medians <- vapply(informed_df[, final_predictors, drop = FALSE], function(x) median(x, na.rm = TRUE), numeric(1))
  for (nm in final_predictors) {
    med <- pred_medians[[nm]]
    if (!is.finite(med)) med <- 0
    miss <- is.na(grid_cov_df[[nm]])
    if (any(miss)) grid_cov_df[[nm]][miss] <- med
  }
  grid_cov$lm_pred <- as.numeric(predict(lm_fit, newdata = grid_cov_df))

  # RK surface (LM + kriged residuals)
  informed_lm <- informed_df
  informed_lm$resid <- residuals(lm_fit)
  informed_sf <- st_as_sf(informed_lm, coords = c("x", "y"), remove = FALSE, crs = st_crs(study_area))
  v_fit_rk <- optimize_variogram_model(informed_sf, formula_obj = resid ~ 1)
  rk_resid <- krige(resid ~ 1, informed_sf, grid_cov, model = v_fit_rk)
  grid_cov$rk_pred <- grid_cov$lm_pred + rk_resid$var1.pred

  # RFK surface (RF + kriged residuals)
  rf_train_x <- as.data.frame(informed_df[, final_predictors, drop = FALSE])
  rf_train_x[] <- lapply(rf_train_x, function(x) if (is.factor(x)) x else as.numeric(x))
  rf_fit <- randomForest::randomForest(
    x = rf_train_x,
    y = informed_df$cum_n2o
  )
  informed_rf <- informed_df
  informed_rf$resid <- informed_rf$cum_n2o - as.numeric(predict(rf_fit, newdata = rf_train_x))
  informed_rf_sf <- st_as_sf(informed_rf, coords = c("x", "y"), remove = FALSE, crs = st_crs(study_area))
  rf_grid_x <- as.data.frame(sf::st_drop_geometry(grid_cov))
  rf_grid_x <- rf_grid_x[, final_predictors, drop = FALSE]
  rf_grid_x[] <- lapply(rf_grid_x, function(x) if (is.factor(x)) x else as.numeric(x))
  # Random forest does not accept NA in newdata: median-impute from training set
  for (nm in final_predictors) {
    med <- pred_medians[[nm]]
    if (!is.finite(med)) med <- 0
    miss <- is.na(rf_grid_x[[nm]])
    if (any(miss)) rf_grid_x[[nm]][miss] <- med
  }
  if (anyNA(rf_grid_x)) {
    bad_cols <- names(which(colSums(is.na(rf_grid_x)) > 0))
    stop(sprintf("RF prediction grid still contains NA after imputation in columns: %s", paste(bad_cols, collapse = ", ")))
  }
  grid_cov$rf_pred <- as.numeric(predict(rf_fit, newdata = rf_grid_x))
  v_fit_rfk <- optimize_variogram_model(informed_rf_sf, formula_obj = resid ~ 1)
  rfk_resid <- krige(resid ~ 1, informed_rf_sf, grid_cov, model = v_fit_rfk)
  grid_cov$rfk_pred <- grid_cov$rf_pred + rfk_resid$var1.pred

  # Build continuous raster surfaces and standardized map figure
  grid_xy <- st_coordinates(grid_cov)
  if (use_raster_predictors) {
    # Use full raster extent from predictor rasters for prediction outputs
    template <- predictor_rasters[[1]]
  } else {
    bb <- st_bbox(study_area)
    template <- terra::rast(
      xmin = bb["xmin"], xmax = bb["xmax"], ymin = bb["ymin"], ymax = bb["ymax"],
      ncols = 200, nrows = 200, crs = sf::st_crs(study_area)$wkt
    )
    terra::values(template) <- 1
    template <- terra::mask(template, terra::vect(study_area))
  }

  ok_xy <- st_coordinates(ok_surface)
  ok_xyz <- data.frame(x = ok_xy[, 1], y = ok_xy[, 2], z = ok_surface$var1.pred)
  lm_xyz <- data.frame(x = grid_xy[, 1], y = grid_xy[, 2], z = grid_cov$lm_pred)
  rk_xyz <- data.frame(x = grid_xy[, 1], y = grid_xy[, 2], z = grid_cov$rk_pred)
  rfk_xyz <- data.frame(x = grid_xy[, 1], y = grid_xy[, 2], z = grid_cov$rfk_pred)

  ok_r <- terra::rasterize(ok_xyz[, c("x", "y")], template, field = ok_xyz$z)
  lm_r <- terra::rasterize(lm_xyz[, c("x", "y")], template, field = lm_xyz$z)
  rk_r <- terra::rasterize(rk_xyz[, c("x", "y")], template, field = rk_xyz$z)
  rfk_r <- terra::rasterize(rfk_xyz[, c("x", "y")], template, field = rfk_xyz$z)

  # Smooth to visually continuous surfaces
  w <- matrix(1, nrow = 3, ncol = 3)
  ok_r <- terra::focal(ok_r, w = w, fun = mean, na.policy = "omit")
  lm_r <- terra::focal(lm_r, w = w, fun = mean, na.policy = "omit")
  rk_r <- terra::focal(rk_r, w = w, fun = mean, na.policy = "omit")
  rfk_r <- terra::focal(rfk_r, w = w, fun = mean, na.policy = "omit")

  png(file.path(out_dir, "prediction_surfaces_study_area.png"), width = 1800, height = 1300, res = 140)
  op <- par(no.readonly = TRUE)
  on.exit({
    par(op)
    dev.off()
  }, add = TRUE)
  par(mfrow = c(2, 2), mar = c(4, 4, 3, 5))
  terra::plot(ok_r, main = "Cumulative N2O prediction surface - OK", xlab = "X coordinate (m)", ylab = "Y coordinate (m)",
              col = hcl.colors(50, "YlOrRd"), plg = list(title = expression(kg~N~ha^-1)))
  plot(st_geometry(study_area), add = TRUE, border = "black", lwd = 1)
  terra::plot(lm_r, main = "Cumulative N2O prediction surface - LM", xlab = "X coordinate (m)", ylab = "Y coordinate (m)",
              col = hcl.colors(50, "YlGnBu"), plg = list(title = expression(kg~N~ha^-1)))
  plot(st_geometry(study_area), add = TRUE, border = "black", lwd = 1)
  terra::plot(rk_r, main = "Cumulative N2O prediction surface - RK", xlab = "X coordinate (m)", ylab = "Y coordinate (m)",
              col = hcl.colors(50, "Plasma"), plg = list(title = expression(kg~N~ha^-1)))
  plot(st_geometry(study_area), add = TRUE, border = "black", lwd = 1)
  terra::plot(rfk_r, main = "Cumulative N2O prediction surface - RFK", xlab = "X coordinate (m)", ylab = "Y coordinate (m)",
              col = hcl.colors(50, "Viridis"), plg = list(title = expression(kg~N~ha^-1)))
  plot(st_geometry(study_area), add = TRUE, border = "black", lwd = 1)

  terra::writeRaster(ok_r, file.path(out_dir, "cum_n2o_ok_extent.tif"), overwrite = TRUE)
  terra::writeRaster(lm_r, file.path(out_dir, "cum_n2o_lm_extent.tif"), overwrite = TRUE)
  terra::writeRaster(rk_r, file.path(out_dir, "cum_n2o_rk_extent.tif"), overwrite = TRUE)
  terra::writeRaster(rfk_r, file.path(out_dir, "cum_n2o_rfk_extent.tif"), overwrite = TRUE)

  return(list(grid = grid_cov, ok = ok_surface, ok_raster = ok_r, lm_raster = lm_r, rk_raster = rk_r, rfk_raster = rfk_r))
}

# -----------------------------
# 7) Run LOOCV and print metrics
# -----------------------------
cv_ok <- loocv_ok(regular)
cv_lm <- loocv_lm(informed_norm)
cv_rk <- loocv_rk(informed_norm)
cv_rfk <- loocv_rfk(informed_norm)

metrics_ok <- performance_metrics(cv_ok)
metrics_lm <- performance_metrics(cv_lm)
metrics_rk <- performance_metrics(cv_rk)
metrics_rfk <- performance_metrics(cv_rfk)

cat("\n=== LOOCV Performance: Ordinary Kriging (Regular) ===\n")
print(metrics_ok)

cat("\n=== LOOCV Performance: Linear Model (Informed) ===\n")
print(metrics_lm)

cat("\n=== LOOCV Performance: Regression Kriging (Informed) ===\n")
print(metrics_rk)
cat("\n=== LOOCV Performance: Random Forest Kriging (Informed) ===\n")
print(metrics_rfk)

# Generate visual outputs for model predictions/errors and predictor correlation
dir.create("model_outputs", recursive = TRUE, showWarnings = FALSE)
plot_correlation_matrix(informed_raw, candidate_predictors, file.path("model_outputs", "candidate_predictor_correlation.png"))
plot_correlation_matrix(informed_norm, final_terms, file.path("model_outputs", "selected_predictor_correlation.png"))
plot_cv_outputs(cv_ok, "ordinary_kriging_regular", out_dir = "model_outputs")
plot_cv_outputs(cv_lm, "linear_model_informed", out_dir = "model_outputs")
plot_cv_outputs(cv_rk, "regression_kriging_informed", out_dir = "model_outputs")
plot_cv_outputs(cv_rfk, "random_forest_kriging_informed", out_dir = "model_outputs")
plot_cv_maps(cv_ok, "ordinary_kriging_regular", out_dir = "model_outputs")
plot_cv_maps(cv_lm, "linear_model_informed", out_dir = "model_outputs")
plot_cv_maps(cv_rk, "regression_kriging_informed", out_dir = "model_outputs")
plot_cv_maps(cv_rfk, "random_forest_kriging_informed", out_dir = "model_outputs")

# Build full-extent prediction surfaces constrained by the provided study-area shapefile
extent_surfaces <- predict_surfaces_on_extent(
  regular_df = regular,
  informed_df = informed_norm,
  final_predictors = final_terms,
  out_dir = "model_outputs"
)

# -----------------------------
# 8) Bootstrap 95% CI for MAE difference (OK - RK)
# -----------------------------
bootstrap_mae_diff <- function(cv_regular, cv_rk, n_boot = 2000, seed = 123) {
  set.seed(seed)

  abs_err_reg <- abs(cv_regular$error)
  abs_err_rk <- abs(cv_rk$error)

  n_reg <- length(abs_err_reg)
  n_rk <- length(abs_err_rk)

  boot_diffs <- replicate(n_boot, {
    mae_reg_b <- mean(sample(abs_err_reg, size = n_reg, replace = TRUE), na.rm = TRUE)
    mae_rk_b <- mean(sample(abs_err_rk, size = n_rk, replace = TRUE), na.rm = TRUE)
    mae_reg_b - mae_rk_b
  })

  tibble::tibble(
    mae_diff_observed = mean(abs_err_reg, na.rm = TRUE) - mean(abs_err_rk, na.rm = TRUE),
    ci_lower_95 = as.numeric(quantile(boot_diffs, 0.025, na.rm = TRUE)),
    ci_upper_95 = as.numeric(quantile(boot_diffs, 0.975, na.rm = TRUE))
  )
}

mae_diff_ci <- bootstrap_mae_diff(cv_ok, cv_rk, n_boot = 2000, seed = 123)
cat("\n=== Bootstrap 95% CI for MAE Difference (OK - RK) ===\n")
print(mae_diff_ci)

# -----------------------------
# 9) Subsampling experiment
# -----------------------------
subsample_compare <- function(regular_df,
                              informed_df,
                              sizes = c(48, 36, 24, 16),
                              n_iter = 100,
                              seed = 123) {
  set.seed(seed)

  all_results <- purrr::map_dfr(sizes, function(sz) {
    purrr::map_dfr(seq_len(n_iter), function(iter) {
      reg_n <- nrow(regular_df)
      inf_n <- nrow(informed_df)

      if (sz > reg_n || sz > inf_n) {
        return(tibble::tibble(
          sample_size = sz,
          iteration = iter,
          strategy = c("OK_regular", "RK_informed", "RFK_informed"),
          RMSE = NA_real_,
          MAE = NA_real_,
          ME = NA_real_,
          R2 = NA_real_
        ))
      }

      reg_sub <- regular_df[sample(seq_len(reg_n), size = sz, replace = FALSE), , drop = FALSE]
      inf_sub <- informed_df[sample(seq_len(inf_n), size = sz, replace = FALSE), , drop = FALSE]

      cv_reg <- tryCatch(loocv_ok(reg_sub), error = function(e) NULL)
      cv_inf <- tryCatch(loocv_rk(inf_sub), error = function(e) NULL)
      cv_inf_rfk <- tryCatch(loocv_rfk(inf_sub), error = function(e) NULL)

      met_reg <- if (!is.null(cv_reg)) performance_metrics(cv_reg) else tibble::tibble(RMSE = NA_real_, MAE = NA_real_, ME = NA_real_, R2 = NA_real_)
      met_inf <- if (!is.null(cv_inf)) performance_metrics(cv_inf) else tibble::tibble(RMSE = NA_real_, MAE = NA_real_, ME = NA_real_, R2 = NA_real_)
      met_inf_rfk <- if (!is.null(cv_inf_rfk)) performance_metrics(cv_inf_rfk) else tibble::tibble(RMSE = NA_real_, MAE = NA_real_, ME = NA_real_, R2 = NA_real_)

      bind_rows(
        tibble::tibble(sample_size = sz, iteration = iter, strategy = "OK_regular") %>% bind_cols(met_reg),
        tibble::tibble(sample_size = sz, iteration = iter, strategy = "RK_informed") %>% bind_cols(met_inf),
        tibble::tibble(sample_size = sz, iteration = iter, strategy = "RFK_informed") %>% bind_cols(met_inf_rfk)
      )
    })
  })

  summary_tbl <- all_results %>%
    group_by(sample_size, strategy) %>%
    summarise(
      mean_RMSE = mean(RMSE, na.rm = TRUE),
      mean_MAE = mean(MAE, na.rm = TRUE),
      mean_ME = mean(ME, na.rm = TRUE),
      mean_R2 = mean(R2, na.rm = TRUE),
      .groups = "drop"
    )

  list(raw = all_results, summary = summary_tbl)
}

subsample_out <- subsample_compare(
  regular_df = regular,
  informed_df = informed_norm,
  sizes = c(48, 36, 24, 16),
  n_iter = 100,
  seed = 123
)

# -----------------------------
# 10) Print final summary table
# -----------------------------
cat("\n=== Subsampling Summary (mean metrics by sample size and strategy) ===\n")
print(subsample_out$summary)

# Optionally return objects when sourcing interactively
results <- list(
  regular = regular,
  informed_raw = informed_raw,
  informed = informed,
  informed_norm = informed_norm,
  selected_predictors_after_correlation = selected_predictors,
  selected_predictors_after_step = final_terms,
  cv_ok = cv_ok,
  cv_lm = cv_lm,
  cv_rk = cv_rk,
  cv_rfk = cv_rfk,
  metrics_ok = metrics_ok,
  metrics_lm = metrics_lm,
  metrics_rk = metrics_rk,
  metrics_rfk = metrics_rfk,
  mae_diff_ci = mae_diff_ci,
  extent_surfaces = extent_surfaces,
  subsampling_summary = subsample_out$summary,
  subsampling_raw = subsample_out$raw
)

invisible(results)
