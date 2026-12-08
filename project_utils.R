# Shared data handling, grouped validation and classifier helpers.

am_project_packages <- function(packages, install_missing = TRUE) {
  user_library <- Sys.getenv("AM_PROJECT_R_LIB", unset = "")
  if (!nzchar(user_library)) {
    user_library <- file.path(
      Sys.getenv("LOCALAPPDATA", unset = path.expand("~")),
      "R", "win-library",
      paste(R.version$major, strsplit(R.version$minor, "\\.")[[1]][1], sep = ".")
    )
  }
  if (!dir.exists(user_library)) dir.create(user_library, recursive = TRUE, showWarnings = FALSE)
  .libPaths(c(user_library, .libPaths()))

  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) && install_missing) {
    package_type <- if (.Platform$OS.type == "windows") "binary" else getOption("pkgType")
    install.packages(missing, lib = user_library, repos = "https://cloud.r-project.org",
                     type = package_type)
  }
  still_missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(still_missing)) {
    stop("Required R packages are unavailable: ", paste(still_missing, collapse = ", "))
  }
  invisible(user_library)
}

am_read_mouse_data <- function(path = "Data_Cortex_Nuclear.xls") {
  if (!file.exists(path)) path <- file.choose()
  read_path <- file.path(tempdir(), "Data_Cortex_Nuclear_for_analysis.xls")
  if (!file.copy(path, read_path, overwrite = TRUE)) {
    stop("Could not copy the source workbook to a temporary path for reading.")
  }
  data <- as.data.frame(readxl::read_excel(read_path, na = c("NA", "")))
  names(data) <- trimws(names(data))

  metadata_names <- c("MouseID", "Genotype", "Treatment", "Behavior", "class")
  missing_names <- setdiff(metadata_names, names(data))
  if (length(missing_names)) {
    stop("Expected metadata columns not found: ", paste(missing_names, collapse = ", "))
  }
  data$MeasurementID <- as.character(data$MouseID)
  data$MouseID <- sub("_[0-9]+$", "", data$MeasurementID)
  if (anyNA(data$MouseID) || any(!nzchar(data$MouseID)) || anyDuplicated(data$MeasurementID)) {
    stop("Measurement identifiers must be present and unique in the source workbook.")
  }
  readings_per_mouse <- table(data$MouseID)
  if (any(readings_per_mouse != 15L)) {
    stop("Expected 15 assay readings for every mouse; check the selected workbook version.")
  }
  for (variable in c("Genotype", "Treatment", "Behavior", "class")) {
    data[[variable]] <- factor(data[[variable]])
  }

  protein_names <- setdiff(names(data), c(metadata_names, "MeasurementID"))
  non_numeric <- protein_names[!vapply(data[protein_names], is.numeric, logical(1))]
  if (length(non_numeric)) {
    stop("Protein columns must be numeric: ", paste(non_numeric, collapse = ", "))
  }
  list(data = data, protein_names = protein_names,
       metadata_names = metadata_names, source_path = normalizePath(path, winslash = "/"))
}

am_mouse_metadata <- function(data) {
  metadata <- data[!duplicated(data$MouseID),
                   c("MouseID", "Genotype", "Treatment", "Behavior", "class"),
                   drop = FALSE]
  rownames(metadata) <- metadata$MouseID
  for (variable in c("Genotype", "Treatment", "Behavior", "class")) {
    number_of_levels <- tapply(as.character(data[[variable]]), data$MouseID,
                               function(values) length(unique(na.omit(values))))
    if (any(number_of_levels > 1)) {
      stop("Metadata variable changes within MouseID: ", variable)
    }
  }
  metadata
}

# The arithmetic mean is a transparent per-mouse workbook summary. In the source
# RPPA experiment, the 15 readings comprise a five-point dilution series printed
# in triplicate (Ahmed et al., 2015, doi:10.1371/journal.pone.0119491); this mean
# is not a mean of 15 biological replicates.
am_mouse_means <- function(data, protein_names, mouse_ids = unique(data$MouseID)) {
  # This small assay matrix is dense; grouped row sums avoid repeated data-frame scans without sparse-matrix overhead.
  protein_matrix <- as.matrix(data[, protein_names, drop = FALSE])
  storage.mode(protein_matrix) <- "double"
  mouse_group <- factor(as.character(data$MouseID), levels = mouse_ids)
  if (anyNA(mouse_group)) stop("Some measurement rows do not match the requested mouse IDs.")

  observed <- !is.na(protein_matrix)
  protein_matrix[!observed] <- 0
  totals <- rowsum(protein_matrix, mouse_group, reorder = FALSE)
  counts <- rowsum(1.0 * observed, mouse_group, reorder = FALSE)
  mouse_rows <- match(as.character(mouse_ids), rownames(totals))
  if (anyNA(mouse_rows)) stop("Could not aggregate every requested mouse.")

  totals <- totals[mouse_rows, , drop = FALSE]
  counts <- counts[mouse_rows, , drop = FALSE]
  result <- totals / counts
  result[counts == 0] <- NA_real_
  dimnames(result) <- list(as.character(mouse_ids), protein_names)
  result
}

# These intervals describe observed assay-reading spread within each mouse. They
# are neither confidence intervals nor estimates of biological variability.
am_mouse_intervals <- function(data, protein_names, mouse_ids = unique(data$MouseID),
                               lower_probability = 0.10, upper_probability = 0.90,
                               bounds = c("central80", "minmax")) {
  bounds <- match.arg(bounds)
  centre <- radius <- lower <- upper <- matrix(
    NA_real_, nrow = length(mouse_ids), ncol = length(protein_names),
    dimnames = list(mouse_ids, protein_names)
  )
  observed_count <- matrix(0L, nrow = length(mouse_ids), ncol = length(protein_names),
                           dimnames = list(mouse_ids, protein_names))

  for (i in seq_along(mouse_ids)) {
    rows <- data$MouseID == mouse_ids[i]
    for (j in seq_along(protein_names)) {
      values <- data[[protein_names[j]]][rows]
      values <- values[is.finite(values)]
      observed_count[i, j] <- length(values)
      if (!length(values)) next
      if (bounds == "central80") {
        limits <- stats::quantile(values,
                                  probs = c(lower_probability, upper_probability),
                                  names = FALSE, type = 7)
      } else {
        limits <- range(values)
      }
      lower[i, j] <- limits[1]
      upper[i, j] <- limits[2]
      centre[i, j] <- mean(limits)
      radius[i, j] <- diff(limits) / 2
    }
  }
  list(lower = lower, upper = upper, centre = centre, radius = radius,
       observed_count = observed_count, bounds = bounds)
}

# Compare two plausible workbook orderings of the five-point dilution series.
# This is an empirical diagnostic, not a verified laboratory spot map.
am_compare_candidate_spot_layouts <- function(data, protein_names,
                                               mouse_ids = unique(data$MouseID),
                                               bootstrap_strata = NULL,
                                               bootstrap_reps = 5000L,
                                               seed = 20261208L) {
  if (!"MeasurementID" %in% names(data)) {
    stop("MeasurementID is required to compare candidate spot orderings.")
  }
  suffix <- as.integer(sub("^.*_([0-9]+)$", "\\1", as.character(data$MeasurementID)))
  if (anyNA(suffix)) stop("MeasurementID values must end in a numeric suffix.")
  rows_by_mouse <- split(seq_len(nrow(data)), factor(data$MouseID, levels = mouse_ids))
  valid_suffixes <- vapply(rows_by_mouse, function(rows) {
    identical(sort(suffix[rows]), seq_len(15L))
  }, logical(1))
  if (any(!valid_suffixes)) {
    stop("Each mouse must have exactly one measurement for each suffix 1 to 15.")
  }
  if (is.null(bootstrap_strata)) {
    bootstrap_strata <- factor(rep("All mice", length(mouse_ids)))
  } else {
    if (length(bootstrap_strata) != length(mouse_ids) || anyNA(bootstrap_strata)) {
      stop("Bootstrap strata must contain one non-missing label per mouse, in mouse_ids order.")
    }
    bootstrap_strata <- factor(bootstrap_strata)
  }

  candidate_groups <- list(
    "Three blocks of five" = lapply(seq_len(5L), function(position) {
      position + 5L * (0:2)
    }),
    "Five consecutive triplets" = lapply(seq_len(5L), function(position) {
      (3L * position - 2L):(3L * position)
    })
  )
  profile_rows <- vector("list", length(mouse_ids) * length(protein_names) * 2L)
  row_index <- 0L
  for (mouse_index in seq_along(mouse_ids)) {
    rows <- rows_by_mouse[[mouse_index]]
    for (protein in protein_names) {
      values <- data[[protein]][rows]
      measurement_suffix <- suffix[rows]
      overall_iqr <- stats::IQR(values, na.rm = TRUE)
      for (layout_name in names(candidate_groups)) {
        groups <- candidate_groups[[layout_name]]
        group_medians <- vapply(groups, function(indices) {
          group_values <- values[measurement_suffix %in% indices]
          group_values <- group_values[is.finite(group_values)]
          if (length(group_values)) stats::median(group_values) else NA_real_
        }, numeric(1))
        observed_groups <- which(is.finite(group_medians))
        monotonicity <- NA_real_
        spearman <- NA_real_
        if (length(observed_groups) >= 3L) {
          changes <- diff(group_medians[observed_groups])
          total_change <- sum(abs(changes))
          if (total_change > 0) monotonicity <- abs(sum(changes)) / total_change
          if (stats::sd(group_medians[observed_groups]) > 0) {
            spearman <- suppressWarnings(stats::cor(
              observed_groups, group_medians[observed_groups], method = "spearman"
            ))
          }
        }
        group_mads <- vapply(groups, function(indices) {
          group_values <- values[measurement_suffix %in% indices]
          group_values <- group_values[is.finite(group_values)]
          if (length(group_values) >= 2L) stats::mad(group_values, constant = 1) else NA_real_
        }, numeric(1))
        relative_spread <- if (is.finite(overall_iqr) && overall_iqr > 0 &&
                               any(is.finite(group_mads))) {
          stats::median(group_mads, na.rm = TRUE) / overall_iqr
        } else NA_real_
        row_index <- row_index + 1L
        profile_rows[[row_index]] <- data.frame(
          MouseID = as.character(mouse_ids[mouse_index]), protein = protein,
          candidate_layout = layout_name, monotonicity = monotonicity,
          spearman_rho = spearman, relative_within_group_MAD = relative_spread,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  profiles <- do.call(rbind, profile_rows)

  layout_summary <- do.call(rbind, lapply(names(candidate_groups), function(layout_name) {
    rows <- profiles[profiles$candidate_layout == layout_name, , drop = FALSE]
    data.frame(
      candidate_layout = layout_name,
      median_monotonicity = stats::median(rows$monotonicity, na.rm = TRUE),
      median_relative_within_group_MAD = stats::median(rows$relative_within_group_MAD,
                                                       na.rm = TRUE),
      estimable_mouse_protein_profiles = sum(is.finite(rows$monotonicity)),
      stringsAsFactors = FALSE
    )
  }))

  mouse_summary <- do.call(rbind, lapply(as.character(mouse_ids), function(mouse) {
    rows <- profiles[profiles$MouseID == mouse, , drop = FALSE]
    wide <- lapply(c("monotonicity", "relative_within_group_MAD"), function(metric) {
      values <- lapply(names(candidate_groups), function(layout_name) {
        z <- rows[[metric]][rows$candidate_layout == layout_name]
        if (any(is.finite(z))) mean(z, na.rm = TRUE) else NA_real_
      })
      names(values) <- names(candidate_groups)
      values
    })
    names(wide) <- c("monotonicity", "relative_within_group_MAD")
    data.frame(
      MouseID = mouse,
      monotonicity_three_triplets = wide$monotonicity[["Five consecutive triplets"]],
      monotonicity_blocks_of_five = wide$monotonicity[["Three blocks of five"]],
      spread_three_triplets = wide$relative_within_group_MAD[["Five consecutive triplets"]],
      spread_blocks_of_five = wide$relative_within_group_MAD[["Three blocks of five"]],
      stringsAsFactors = FALSE
    )
  }))
  mouse_summary$monotonicity_advantage_triplets <-
    mouse_summary$monotonicity_three_triplets - mouse_summary$monotonicity_blocks_of_five
  mouse_summary$spread_advantage_triplets <-
    mouse_summary$spread_blocks_of_five - mouse_summary$spread_three_triplets

  finite_mouse_rows <- is.finite(mouse_summary$monotonicity_advantage_triplets) &
    is.finite(mouse_summary$spread_advantage_triplets)
  bootstrap_data <- mouse_summary[finite_mouse_rows, , drop = FALSE]
  bootstrap_groups <- split(seq_len(nrow(bootstrap_data)),
                            droplevels(bootstrap_strata[finite_mouse_rows]))
  if (!nrow(bootstrap_data)) stop("No mouse-level layout comparisons could be estimated.")
  set.seed(seed)
  bootstrap <- replicate(as.integer(bootstrap_reps), {
    sampled <- unlist(lapply(bootstrap_groups, function(indices) {
      sample(indices, length(indices), replace = TRUE)
    }), use.names = FALSE)
    c(
      monotonicity_advantage_triplets = mean(
        bootstrap_data$monotonicity_advantage_triplets[sampled]
      ),
      spread_advantage_triplets = mean(bootstrap_data$spread_advantage_triplets[sampled])
    )
  })
  bootstrap_summary <- data.frame(
    criterion = rownames(bootstrap),
    mean_difference = rowMeans(bootstrap),
    lower_95 = apply(bootstrap, 1, stats::quantile, probs = 0.025, names = FALSE),
    upper_95 = apply(bootstrap, 1, stats::quantile, probs = 0.975, names = FALSE),
    mice_favouring_triplets = c(
      sum(mouse_summary$monotonicity_advantage_triplets > 0, na.rm = TRUE),
      sum(mouse_summary$spread_advantage_triplets > 0, na.rm = TRUE)
    ),
    mice_compared = c(
      sum(is.finite(mouse_summary$monotonicity_advantage_triplets)),
      sum(is.finite(mouse_summary$spread_advantage_triplets))
    ),
    stringsAsFactors = FALSE
  )
  list(profiles = profiles, layout_summary = layout_summary,
       mouse_summary = mouse_summary, bootstrap_summary = bootstrap_summary)
}

# Summarise each candidate consecutive triplet separately, preserving five ordered positions.
am_candidate_triplet_profiles <- function(data, protein_names,
                                           mouse_ids = unique(data$MouseID)) {
  if (!"MeasurementID" %in% names(data)) {
    stop("MeasurementID is required to construct candidate triplet profiles.")
  }
  suffix <- as.integer(sub("^.*_([0-9]+)$", "\\1", as.character(data$MeasurementID)))
  if (anyNA(suffix)) stop("MeasurementID values must end in a numeric suffix.")
  rows_by_mouse <- split(seq_len(nrow(data)), factor(data$MouseID, levels = mouse_ids))
  valid_suffixes <- vapply(rows_by_mouse, function(rows) {
    identical(sort(suffix[rows]), seq_len(15L))
  }, logical(1))
  if (any(!valid_suffixes)) {
    stop("Each mouse must have exactly one measurement for each suffix 1 to 15.")
  }

  feature_names <- unlist(lapply(seq_len(5L), function(position) {
    paste0("Candidate_triplet_", position, "__", protein_names)
  }), use.names = FALSE)
  result <- matrix(NA_real_, nrow = length(mouse_ids), ncol = length(feature_names),
                   dimnames = list(as.character(mouse_ids), feature_names))
  for (mouse_index in seq_along(mouse_ids)) {
    rows <- rows_by_mouse[[mouse_index]]
    measurement_suffix <- suffix[rows]
    for (position in seq_len(5L)) {
      group <- (3L * position - 2L):(3L * position)
      group_rows <- rows[measurement_suffix %in% group]
      columns <- ((position - 1L) * length(protein_names) + 1L):
        (position * length(protein_names))
      for (protein_index in seq_along(protein_names)) {
        values <- data[[protein_names[protein_index]]][group_rows]
        result[mouse_index, columns[protein_index]] <-
          if (any(is.finite(values))) mean(values, na.rm = TRUE) else NA_real_
      }
    }
  }
  result
}

am_exact_duplicate_columns <- function(x) {
  if (ncol(x) < 2L) return(character())
  duplicates <- character()
  for (j in seq_len(ncol(x) - 1L)) {
    for (k in seq.int(j + 1L, ncol(x))) {
      if (identical(unname(x[[j]]), unname(x[[k]]))) {
        duplicates <- c(duplicates, names(x)[k])
      }
    }
  }
  unique(duplicates)
}

am_make_group_folds <- function(metadata, target, groups = metadata$MouseID,
                                folds = 5L, seed = 20261117L) {
  target <- factor(target)
  if (length(target) != nrow(metadata) || length(groups) != nrow(metadata)) {
    stop("Targets and group identifiers must have one value per metadata row.")
  }
  group_table <- data.frame(group = as.character(groups), target = as.character(target),
                            stringsAsFactors = FALSE)
  group_label_counts <- tapply(group_table$target, group_table$group,
                               function(values) length(unique(values)))
  if (any(group_label_counts != 1L)) stop("A group has more than one target label.")
  group_table <- group_table[!duplicated(group_table$group), , drop = FALSE]
  group_table$fold <- NA_integer_

  set.seed(seed)
  for (level in levels(target)) {
    indices <- which(group_table$target == level)
    if (length(indices) < folds) {
      stop("There are fewer groups than folds for target class: ", level)
    }
    assignment <- sample(rep(seq_len(folds), length.out = length(indices)))
    group_table$fold[indices] <- assignment
  }
  lapply(seq_len(folds), function(fold) {
    held_out_groups <- group_table$group[group_table$fold == fold]
    which(as.character(groups) %in% held_out_groups)
  })
}

am_preprocess_fold <- function(x_train, x_test,
                               missing_strategy = c("retain", "remove_sparse"),
                               representation = c("raw", "pca90"),
                               missing_threshold = 0.05) {
  missing_strategy <- match.arg(missing_strategy)
  representation <- match.arg(representation)
  x_train <- as.data.frame(x_train, check.names = FALSE)
  x_test <- as.data.frame(x_test, check.names = FALSE)
  if (!identical(names(x_train), names(x_test))) stop("Training and test features do not match.")

  duplicate_columns <- am_exact_duplicate_columns(x_train)
  if (length(duplicate_columns)) {
    x_train <- x_train[, !names(x_train) %in% duplicate_columns, drop = FALSE]
    x_test <- x_test[, !names(x_test) %in% duplicate_columns, drop = FALSE]
  }
  if (missing_strategy == "remove_sparse") {
    missing_fraction <- colMeans(is.na(x_train))
    remove <- names(missing_fraction)[missing_fraction > missing_threshold]
    x_train <- x_train[, !names(x_train) %in% remove, drop = FALSE]
    x_test <- x_test[, !names(x_test) %in% remove, drop = FALSE]
  } else {
    remove <- character()
  }

  all_missing <- names(x_train)[vapply(x_train, function(values) all(is.na(values)), logical(1))]
  if (length(all_missing)) {
    x_train <- x_train[, !names(x_train) %in% all_missing, drop = FALSE]
    x_test <- x_test[, !names(x_test) %in% all_missing, drop = FALSE]
  }
  medians <- vapply(x_train, stats::median, numeric(1), na.rm = TRUE)
  for (variable in names(x_train)) {
    x_train[[variable]][is.na(x_train[[variable]])] <- medians[[variable]]
    x_test[[variable]][is.na(x_test[[variable]])] <- medians[[variable]]
  }

  training_sd <- vapply(x_train, stats::sd, numeric(1))
  constant <- names(training_sd)[!is.finite(training_sd) | training_sd <= 1e-12]
  if (length(constant)) {
    x_train <- x_train[, !names(x_train) %in% constant, drop = FALSE]
    x_test <- x_test[, !names(x_test) %in% constant, drop = FALSE]
  }
  if (!ncol(x_train)) stop("No usable predictors remain after fold-specific preprocessing.")

  x_train <- as.matrix(x_train)
  x_test <- as.matrix(x_test)
  number_components <- NA_integer_
  if (representation == "pca90") {
    if (nrow(x_train) < 3L) stop("At least three training mice are needed for PCA.")
    pca_fit <- stats::prcomp(x_train, center = TRUE, scale. = TRUE)
    variance <- pca_fit$sdev^2 / sum(pca_fit$sdev^2)
    number_components <- which(cumsum(variance) >= 0.90)[1]
    if (is.na(number_components)) number_components <- length(variance)
    number_components <- max(1L, min(number_components, ncol(pca_fit$x)))
    x_train <- pca_fit$x[, seq_len(number_components), drop = FALSE]
    x_test <- stats::predict(pca_fit, newdata = x_test)[, seq_len(number_components), drop = FALSE]
    colnames(x_train) <- colnames(x_test) <- paste0("PC", seq_len(number_components))
  }

  list(x_train = x_train, x_test = x_test,
       removed_sparse = remove, removed_duplicates = duplicate_columns,
       removed_all_missing = all_missing, removed_constant = constant,
       number_components = number_components)
}

am_standardise_fold <- function(x_train, x_test) {
  centre <- colMeans(x_train)
  scale <- apply(x_train, 2, stats::sd)
  scale[!is.finite(scale) | scale <= 1e-12] <- 1
  list(x_train = sweep(sweep(x_train, 2, centre, `-`), 2, scale, `/`),
       x_test = sweep(sweep(x_test, 2, centre, `-`), 2, scale, `/`),
       centre = centre, scale = scale)
}

am_standardise_interval_fold <- function(x_train, x_test) {
  if (is.null(colnames(x_train)) ||
      !any(grepl("^C__", colnames(x_train))) ||
      !any(grepl("^R__", colnames(x_train)))) {
    return(am_standardise_fold(x_train, x_test))
  }
  used <- character()
  for (centre_name in colnames(x_train)[grepl("^C__", colnames(x_train))]) {
    protein <- sub("^C__", "", centre_name)
    radius_name <- paste0("R__", protein)
    if (!radius_name %in% colnames(x_train)) next
    centre_mean <- mean(x_train[, centre_name])
    centre_sd <- stats::sd(x_train[, centre_name])
    if (!is.finite(centre_sd) || centre_sd <= 1e-12) centre_sd <- 1
    # Apply one training-fold scale to each centre/radius pair to preserve its interval geometry.
    x_train[, centre_name] <- (x_train[, centre_name] - centre_mean) / centre_sd
    x_test[, centre_name] <- (x_test[, centre_name] - centre_mean) / centre_sd
    x_train[, radius_name] <- x_train[, radius_name] / centre_sd
    x_test[, radius_name] <- x_test[, radius_name] / centre_sd
    used <- c(used, centre_name, radius_name)
  }
  remaining <- setdiff(colnames(x_train), used)
  if (length(remaining)) {
    scaled <- am_standardise_fold(x_train[, remaining, drop = FALSE],
                                  x_test[, remaining, drop = FALSE])
    x_train[, remaining] <- scaled$x_train
    x_test[, remaining] <- scaled$x_test
  }
  list(x_train = x_train, x_test = x_test)
}

am_classification_metrics <- function(observed, predicted,
                                      class_levels = levels(factor(observed))) {
  observed <- factor(as.character(observed), levels = class_levels)
  predicted <- factor(as.character(predicted), levels = class_levels)
  confusion <- table(Observed = observed, Predicted = predicted)
  recall <- diag(confusion) / pmax(rowSums(confusion), 1)
  precision <- diag(confusion) / pmax(colSums(confusion), 1)
  f1 <- ifelse(recall + precision == 0, 0, 2 * recall * precision / (recall + precision))
  metrics <- c(accuracy = sum(diag(confusion)) / sum(confusion),
               balanced_accuracy = mean(recall), macro_f1 = mean(f1))
  metrics
}

# Report precision, recall and F1 separately for each class so that the macro
# summaries cannot hide a class that the fitted procedure predicts poorly.
am_classification_metrics_by_class <- function(observed, predicted,
                                               class_levels = levels(factor(observed))) {
  observed <- factor(as.character(observed), levels = class_levels)
  predicted <- factor(as.character(predicted), levels = class_levels)
  confusion <- table(Observed = observed, Predicted = predicted)
  true_positive <- diag(confusion)
  recall <- true_positive / pmax(rowSums(confusion), 1)
  precision <- true_positive / pmax(colSums(confusion), 1)
  f1 <- ifelse(precision + recall == 0, 0,
               2 * precision * recall / (precision + recall))
  data.frame(class = class_levels, precision = as.numeric(precision),
             recall = as.numeric(recall), f1 = as.numeric(f1),
             support = as.integer(rowSums(confusion)),
             stringsAsFactors = FALSE)
}

# Select the complete modelling pipeline using inner-fold scores only, then
# collect its untouched outer-fold predictions to estimate that selection procedure.
am_nested_selection_results <- function(results, target_name, class_levels) {
  relevant <- Filter(function(result) {
    nrow(result$tuning) && any(result$tuning$target == target_name)
  }, results)
  if (!length(relevant)) stop("No fitted configurations found for target: ", target_name)

  tuning <- do.call(rbind, lapply(relevant, function(result) {
    result$tuning[result$tuning$target == target_name, , drop = FALSE]
  }))
  predictions <- do.call(rbind, lapply(relevant, function(result) {
    result$predictions[result$predictions$target == target_name, , drop = FALSE]
  }))
  split_keys <- unique(tuning[, c("repeat_id", "fold"), drop = FALSE])
  selected_rows <- lapply(seq_len(nrow(split_keys)), function(index) {
    repeat_id <- split_keys$repeat_id[index]
    fold <- split_keys$fold[index]
    candidate_rows <- tuning[tuning$repeat_id == repeat_id & tuning$fold == fold,
                             , drop = FALSE]
    configuration_key <- paste(candidate_rows$missing_strategy,
                               candidate_rows$representation,
                               candidate_rows$classifier, sep = "\r")
    if (anyDuplicated(configuration_key)) {
      stop("A modelling configuration occurs more than once in an outer fold.")
    }
    candidate_rows <- candidate_rows[order(
      -candidate_rows$inner_macro_f1,
      -candidate_rows$inner_balanced_accuracy,
      candidate_rows$classifier,
      candidate_rows$missing_strategy,
      candidate_rows$representation
    ), , drop = FALSE]
    selected <- candidate_rows[1, , drop = FALSE]
    held_out <- predictions[
      predictions$repeat_id == repeat_id & predictions$fold == fold &
        predictions$missing_strategy == selected$missing_strategy &
        predictions$representation == selected$representation &
        predictions$classifier == selected$classifier, , drop = FALSE
    ]
    if (!nrow(held_out) || anyDuplicated(held_out$MouseID)) {
      stop("The selected outer-fold predictions are missing or duplicated.")
    }
    held_out$selected_parameters <- selected$selected_parameters
    held_out$inner_macro_f1 <- selected$inner_macro_f1
    held_out$inner_balanced_accuracy <- selected$inner_balanced_accuracy
    held_out$selected_configuration <- paste(
      selected$missing_strategy, selected$representation,
      selected$classifier, sep = " | "
    )
    held_out
  })
  selected_predictions <- do.call(rbind, selected_rows)
  rownames(selected_predictions) <- NULL

  repeated <- split(selected_predictions, selected_predictions$repeat_id)
  repeat_metrics <- do.call(rbind, lapply(repeated, function(rows) {
    if (anyDuplicated(rows$MouseID)) {
      stop("A mouse received more than one selected out-of-fold prediction in a repeat.")
    }
    metrics <- am_classification_metrics(rows$observed, rows$predicted,
                                         class_levels = class_levels)
    data.frame(repeat_id = rows$repeat_id[1], t(metrics),
               row.names = NULL, check.names = FALSE)
  }))
  classwise_repeats <- do.call(rbind, lapply(repeated, function(rows) {
    result <- am_classification_metrics_by_class(
      rows$observed, rows$predicted, class_levels = class_levels
    )
    result$repeat_id <- rows$repeat_id[1]
    result
  }))
  classwise_summary <- do.call(rbind, lapply(split(classwise_repeats,
                                                   classwise_repeats$class), function(rows) {
    data.frame(class = rows$class[1], support = rows$support[1],
               mean_precision = mean(rows$precision), sd_precision = stats::sd(rows$precision),
               mean_recall = mean(rows$recall), sd_recall = stats::sd(rows$recall),
               mean_f1 = mean(rows$f1), sd_f1 = stats::sd(rows$f1),
               stringsAsFactors = FALSE)
  }))
  rownames(classwise_summary) <- NULL
  summary <- data.frame(
    target = target_name, repeats = nrow(repeat_metrics),
    mean_accuracy = mean(repeat_metrics$accuracy),
    sd_accuracy = stats::sd(repeat_metrics$accuracy),
    mean_balanced_accuracy = mean(repeat_metrics$balanced_accuracy),
    sd_balanced_accuracy = stats::sd(repeat_metrics$balanced_accuracy),
    mean_macro_f1 = mean(repeat_metrics$macro_f1),
    sd_macro_f1 = stats::sd(repeat_metrics$macro_f1),
    stringsAsFactors = FALSE
  )
  selected_fold_configurations <- unique(selected_predictions[
    , c("repeat_id", "fold", "selected_configuration"), drop = FALSE
  ])
  configuration_counts <- as.data.frame(
    table(selected_fold_configurations$selected_configuration),
    stringsAsFactors = FALSE
  )
  names(configuration_counts) <- c("configuration", "outer_fold_count")
  configuration_counts <- configuration_counts[configuration_counts$outer_fold_count > 0L,
                                               , drop = FALSE]
  configuration_counts <- configuration_counts[
    order(-configuration_counts$outer_fold_count, configuration_counts$configuration),
    , drop = FALSE
  ]

  list(predictions = selected_predictions,
       repeat_metrics = repeat_metrics,
       summary = summary,
       classwise_repeats = classwise_repeats,
       classwise_summary = classwise_summary,
       configuration_counts = configuration_counts)
}

am_classifier_grid <- function(method) {
  lambda_fractions <- c(1, 0.1, 0.01)
  switch(method,
    SVM = expand.grid(C = c(0.5, 4), sigma_multiplier = c(0.5, 2),
                      KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE),
    RandomForest = expand.grid(mtry_rule = c("sqrt", "third"),
                               min_node_size = c(2L, 5L),
                               KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE),
    RegularisedLogistic = expand.grid(alpha = c(0, 0.5, 1),
                                      lambda_fraction = lambda_fractions,
                                      KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE),
    kNN = data.frame(k = c(3L, 5L, 7L)),
    stop("Unknown classifier: ", method)
  )
}

am_fit_predict <- function(x_train, x_test, y_train, method, parameters, seed = 1L,
                           glmnet_cache = NULL) {
  y_train <- droplevels(factor(y_train))
  if (nlevels(y_train) < 2L) stop("A training fold contains fewer than two classes.")
  set.seed(seed)
  if (method %in% c("SVM", "RegularisedLogistic", "kNN")) {
    # Refit scaling on training data; after PCA this gives retained scores unit variance (whitening).
    # Tree-based Random Forest uses scale-invariant splits and does not need this step.
    has_interval_features <- !is.null(colnames(x_train)) &&
      any(grepl("^C__", colnames(x_train))) && any(grepl("^R__", colnames(x_train)))
    scaled <- if (has_interval_features && method %in% c("SVM", "kNN")) {
      am_standardise_interval_fold(x_train, x_test)
    } else {
      am_standardise_fold(x_train, x_test)
    }
    x_train <- scaled$x_train
    x_test <- scaled$x_test
  }

  if (method == "SVM") {
    sigma_estimates <- kernlab::sigest(x_train, frac = 1)
    base_sigma <- as.numeric(sigma_estimates[2])
    if (!is.finite(base_sigma) || base_sigma <= 0) base_sigma <- 1 / ncol(x_train)
    class_counts <- table(y_train)
    class_weights <- length(y_train) / (nlevels(y_train) * class_counts)
    fit <- kernlab::ksvm(
      x = x_train, y = y_train, type = "C-svc",
      kernel = kernlab::rbfdot(sigma = base_sigma * parameters$sigma_multiplier),
      C = parameters$C, scaled = FALSE,
      class.weights = as.numeric(class_weights) |> stats::setNames(names(class_counts)),
      prob.model = FALSE
    )
    predicted <- as.character(kernlab::predict(fit, x_test))
    return(list(predicted = predicted, number_components = ncol(x_train)))
  }

  if (method == "RandomForest") {
    mtry <- if (parameters$mtry_rule == "sqrt") {
      max(1L, floor(sqrt(ncol(x_train))))
    } else {
      max(1L, floor(ncol(x_train) / 3))
    }
    class_counts <- table(y_train)
    class_weights <- length(y_train) / (nlevels(y_train) * class_counts)
    names(class_weights) <- names(class_counts)
    fit <- ranger::ranger(
      x = as.data.frame(x_train), y = y_train, num.trees = 300L,
      mtry = min(mtry, ncol(x_train)), min.node.size = parameters$min_node_size,
      classification = TRUE, probability = FALSE, class.weights = class_weights,
      importance = "none", seed = seed, num.threads = 1L
    )
    predictions <- stats::predict(fit, data = as.data.frame(x_test))$predictions
    return(list(predicted = as.character(predictions),
                number_components = ncol(x_train)))
  }

  if (method == "RegularisedLogistic") {
    class_counts <- table(y_train)
    observation_weights <- length(y_train) / (nlevels(y_train) * class_counts[as.character(y_train)])
    if (nlevels(y_train) == 2L) {
      glmnet_target <- as.integer(y_train == levels(y_train)[2])
      family <- "binomial"
    } else {
      glmnet_target <- y_train
      family <- "multinomial"
    }
    if (is.null(glmnet_cache)) glmnet_cache <- new.env(parent = emptyenv())
    cache_key <- paste(family, parameters$alpha, sep = "_")
    if (exists(cache_key, envir = glmnet_cache, inherits = FALSE)) {
      fit <- get(cache_key, envir = glmnet_cache, inherits = FALSE)
    } else {
      # Stop at the weakest penalty assessed by the grid to avoid an unused, poorly converged tail.
      fit_call <- function() glmnet::glmnet(
        x = x_train, y = glmnet_target, family = family, alpha = parameters$alpha,
        weights = as.numeric(observation_weights), standardize = FALSE,
        nlambda = 100L, lambda.min.ratio = 0.01
      )
      if (family == "multinomial") {
        # The warning concerns low class counts in these folds; the path remains fit on training data only.
        fit <- withCallingHandlers(fit_call(), warning = function(warning) {
          if (grepl("class has fewer than 8", conditionMessage(warning), fixed = TRUE)) {
            invokeRestart("muffleWarning")
          }
        })
      } else {
        fit <- fit_call()
      }
      assign(cache_key, fit, envir = glmnet_cache)
    }
    # Express penalty strength relative to the training-fold path so each fold uses a comparable search.
    lambda_value <- max(fit$lambda) * parameters$lambda_fraction
    if (family == "binomial") {
      probabilities <- as.numeric(stats::predict(fit, newx = x_test, s = lambda_value,
                                                  type = "response"))
      predicted <- ifelse(probabilities >= 0.5, levels(y_train)[2], levels(y_train)[1])
    } else {
      predicted <- as.character(stats::predict(fit, newx = x_test, s = lambda_value,
                                                type = "class"))
    }
    return(list(predicted = as.character(predicted),
                number_components = ncol(x_train)))
  }

  if (method == "kNN") {
    distances <- as.matrix(stats::dist(rbind(x_train, x_test)))
    training_rows <- seq_len(nrow(x_train))
    test_rows <- nrow(x_train) + seq_len(nrow(x_test))
    class_levels <- levels(y_train)
    class_counts <- table(y_train)
    class_weights <- length(y_train) / (nlevels(y_train) * class_counts)
    predicted <- vapply(seq_along(test_rows), function(test_index) {
      row <- test_rows[test_index]
      distance <- distances[row, training_rows]
      neighbours <- order(distance)[seq_len(min(parameters$k, length(distance)))]
      neighbour_classes <- as.character(y_train[neighbours])
      neighbour_weights <- 1 / pmax(distance[neighbours], 1e-8) *
        as.numeric(class_weights[neighbour_classes])
      votes <- vapply(class_levels, function(level) {
        sum(neighbour_weights[neighbour_classes == level])
      }, numeric(1))
      tied <- class_levels[votes == max(votes)]
      if (length(tied) == 1L) tied else {
        first_tied_neighbour <- which(as.character(y_train[neighbours]) %in% tied)[1]
        as.character(y_train[neighbours[first_tied_neighbour]])
      }
    }, character(1))
    return(list(predicted = predicted, number_components = ncol(x_train)))
  }
  stop("Unknown classifier: ", method)
}

am_run_nested_group_cv <- function(x, metadata, target_name,
                                   missing_strategy = c("retain", "remove_sparse"),
                                   representation = c("raw", "pca90"),
                                   method = c("SVM", "RandomForest", "RegularisedLogistic", "kNN"),
                                   repeats = 5L, outer_folds = 5L, inner_folds = 3L,
                                   seed = 20261117L, verbose = TRUE,
                                   stratify_name = target_name) {
  missing_strategy <- match.arg(missing_strategy)
  representation <- match.arg(representation)
  method <- match.arg(method)
  metadata <- metadata[match(rownames(x), metadata$MouseID), , drop = FALSE]
  if (anyNA(metadata$MouseID)) stop("Mouse profiles and metadata are not aligned.")
  target <- factor(metadata[[target_name]])
  if (anyNA(target)) stop("Target labels cannot be missing.")
  if (length(stratify_name) != 1L || !stratify_name %in% names(metadata)) {
    stop("The requested fold-stratification variable is not present in the mouse metadata.")
  }
  fold_strata <- factor(metadata[[stratify_name]])
  if (anyNA(fold_strata)) stop("Fold-stratification labels cannot be missing.")
  if (nrow(x) != nrow(metadata) || anyDuplicated(metadata$MouseID)) {
    stop("Classification data must contain one profile per unique mouse.")
  }

  candidate_grid <- am_classifier_grid(method)
  prediction_results <- list()
  tuning_results <- list()
  error_count <- 0L
  error_messages <- character()
  result_index <- 0L
  tuning_index <- 0L
  for (repeat_id in seq_len(repeats)) {
    outer <- am_make_group_folds(metadata, fold_strata, metadata$MouseID, outer_folds,
                                 seed + repeat_id * 1000L)
    for (fold_id in seq_along(outer)) {
      test_index <- outer[[fold_id]]
      train_index <- setdiff(seq_len(nrow(metadata)), test_index)
      train_meta <- metadata[train_index, , drop = FALSE]
      train_target <- target[train_index]
      inner_strata <- factor(train_meta[[stratify_name]])
      inner <- am_make_group_folds(train_meta, inner_strata, train_meta$MouseID,
                                   inner_folds,
                                   seed + repeat_id * 1000L + fold_id * 31L)
      inner_prepared <- lapply(seq_along(inner), function(inner_fold) {
        inner_valid <- inner[[inner_fold]]
        inner_train <- setdiff(seq_len(nrow(train_meta)), inner_valid)
        am_preprocess_fold(
          x[train_index[inner_train], , drop = FALSE],
          x[train_index[inner_valid], , drop = FALSE],
          missing_strategy = missing_strategy, representation = representation
        )
      })
      inner_glmnet_caches <- lapply(seq_along(inner), function(inner_fold) {
        new.env(parent = emptyenv())
      })
      candidate_scores <- rep(-Inf, nrow(candidate_grid))
      candidate_balanced <- rep(-Inf, nrow(candidate_grid))

      for (candidate_id in seq_len(nrow(candidate_grid))) {
        inner_observed <- character()
        inner_predicted <- character()
        candidate <- as.list(candidate_grid[candidate_id, , drop = FALSE])
        candidate_description <- paste(names(candidate), unlist(candidate),
                                       sep = "=", collapse = "; ")
        candidate_failed <- FALSE
        for (inner_fold in seq_along(inner)) {
          inner_valid <- inner[[inner_fold]]
          inner_train <- setdiff(seq_len(nrow(train_meta)), inner_valid)
          try_result <- tryCatch({
            fitted <- am_fit_predict(
              inner_prepared[[inner_fold]]$x_train,
              inner_prepared[[inner_fold]]$x_test,
              train_target[inner_train], method,
              candidate, seed + repeat_id * 10000L + fold_id * 100L +
                inner_fold,
              glmnet_cache = inner_glmnet_caches[[inner_fold]]
            )
            if (length(fitted$predicted) != length(inner_valid) ||
                anyNA(fitted$predicted) ||
                !all(fitted$predicted %in% levels(target))) {
              stop("The classifier returned missing or invalid predictions.")
            }
            list(predicted = fitted$predicted,
                 observed = as.character(train_target[inner_valid]))
          }, error = function(error) {
            candidate_failed <<- TRUE
            error_count <<- error_count + 1L
            error_messages <<- c(
              error_messages,
              paste0("target=", target_name, "; missing=", missing_strategy,
                     "; representation=", representation, "; classifier=", method,
                     "; repeat=", repeat_id, "; outer_fold=", fold_id,
                     "; inner_fold=", inner_fold, "; candidate=", candidate_description,
                     "; error=", conditionMessage(error))
            )
            NULL
          })
          if (is.null(try_result)) break
          inner_observed <- c(inner_observed, try_result$observed)
          inner_predicted <- c(inner_predicted, try_result$predicted)
        }
        if (!candidate_failed && length(inner_observed) == length(train_target)) {
          scores <- am_classification_metrics(inner_observed, inner_predicted,
                                              class_levels = levels(target))
          candidate_scores[candidate_id] <- scores[["macro_f1"]]
          candidate_balanced[candidate_id] <- scores[["balanced_accuracy"]]
        }
      }
      if (all(!is.finite(candidate_scores))) {
        stop("Every inner-CV candidate failed for target ", target_name,
             " and classifier ", method, ". First error: ",
             if (length(error_messages)) error_messages[1] else "no candidate score was produced.")
      }
      best_candidate <- order(-candidate_scores, -candidate_balanced)[1]
      selected_parameters <- as.list(candidate_grid[best_candidate, , drop = FALSE])

      try_result <- tryCatch({
        prepared <- am_preprocess_fold(
          x[train_index, , drop = FALSE], x[test_index, , drop = FALSE],
          missing_strategy = missing_strategy, representation = representation
        )
        fitted <- am_fit_predict(prepared$x_train, prepared$x_test, target[train_index],
                                 method, selected_parameters,
                                 seed + repeat_id * 100000L + fold_id)
        if (length(fitted$predicted) != length(test_index) ||
            anyNA(fitted$predicted) ||
            !all(fitted$predicted %in% levels(target))) {
          stop("The classifier returned missing or invalid predictions.")
        }
        fitted$prepared <- prepared
        fitted
      }, error = function(error) {
        error_count <<- error_count + 1L
      error_messages <<- c(error_messages, conditionMessage(error))
        stop("Outer-fold model failed (", target_name, ", ", method, ", repeat ",
             repeat_id, ", fold ", fold_id, "): ", conditionMessage(error))
      })
      result_index <- result_index + 1L
      prediction_row <- data.frame(
        target = target_name, missing_strategy = missing_strategy,
        representation = representation, classifier = method,
        repeat_id = repeat_id, fold = fold_id,
        MouseID = metadata$MouseID[test_index],
        observed = as.character(target[test_index]),
        predicted = fitted$predicted,
        components = fitted$prepared$number_components,
        stringsAsFactors = FALSE
      )
      prediction_results[[result_index]] <- prediction_row
      tuning_index <- tuning_index + 1L
      tuning_results[[tuning_index]] <- data.frame(
        target = target_name, missing_strategy = missing_strategy,
        representation = representation, classifier = method,
        repeat_id = repeat_id, fold = fold_id,
        selected_parameters = paste(names(selected_parameters),
                                    unlist(selected_parameters), sep = "=", collapse = "; "),
        inner_macro_f1 = candidate_scores[best_candidate],
        inner_balanced_accuracy = candidate_balanced[best_candidate],
        components = fitted$prepared$number_components,
        stringsAsFactors = FALSE
      )
      if (verbose) {
        cat(sprintf("  %s | %s | %s | repeat %d/%d, fold %d/%d: macro-F1 %.3f\n",
                    target_name, missing_strategy, method, repeat_id, repeats,
                    fold_id, outer_folds,
                    am_classification_metrics(target[test_index], fitted$predicted,
                                              class_levels = levels(target))[["macro_f1"]]))
      }
    }
  }

  predictions <- do.call(rbind, prediction_results)
  repeat_results <- lapply(split(predictions, predictions$repeat_id), function(rows) {
    metrics <- am_classification_metrics(rows$observed, rows$predicted,
                                         class_levels = levels(target))
    data.frame(target = target_name, missing_strategy = missing_strategy,
               representation = representation, classifier = method,
               repeat_id = rows$repeat_id[1], t(metrics), row.names = NULL,
               check.names = FALSE)
  })
  list(predictions = predictions,
       repeat_metrics = do.call(rbind, repeat_results),
       tuning = do.call(rbind, tuning_results),
       errors = error_count,
       error_messages = unique(error_messages))
}

am_summarise_cv_results <- function(results) {
  metrics <- do.call(rbind, lapply(results, `[[`, "repeat_metrics"))
  grouping <- interaction(metrics$target, metrics$missing_strategy,
                          metrics$representation, metrics$classifier, drop = TRUE)
  summary <- do.call(rbind, lapply(split(metrics, grouping), function(rows) {
    data.frame(target = rows$target[1], missing_strategy = rows$missing_strategy[1],
               representation = rows$representation[1], classifier = rows$classifier[1],
               mean_accuracy = mean(rows$accuracy), sd_accuracy = stats::sd(rows$accuracy),
               mean_balanced_accuracy = mean(rows$balanced_accuracy),
               sd_balanced_accuracy = stats::sd(rows$balanced_accuracy),
               mean_macro_f1 = mean(rows$macro_f1), sd_macro_f1 = stats::sd(rows$macro_f1),
               stringsAsFactors = FALSE)
  }))
  rownames(summary) <- NULL
  summary[order(summary$target, -summary$mean_macro_f1), , drop = FALSE]
}
