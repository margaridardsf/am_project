options(stringsAsFactors = FALSE, scipen = 999)
if (!interactive()) grDevices::pdf(NULL)

if (!file.exists("project_utils.R")) {
  stop("Run this script with the project folder as the working directory.")
}
source("project_utils.R")
am_project_packages(c("readxl", "ggplot2", "kernlab", "ranger", "glmnet"))

plot_output_dir <- "plots_classification_mouse_level"
if (!dir.exists(plot_output_dir)) dir.create(plot_output_dir, recursive = TRUE)
save_ggplot <- function(plot_object, filename, width = 10, height = 7) {
  print(plot_object)
  ggplot2::ggsave(file.path(plot_output_dir, filename), plot = plot_object,
                  width = width, height = height, units = "in", dpi = 220,
                  bg = "white")
}

source_data <- am_read_mouse_data("Data_Cortex_Nuclear.xls")
raw_data <- source_data$data
protein_names <- source_data$protein_names
mouse_metadata <- am_mouse_metadata(raw_data)
mouse_profiles <- am_mouse_means(raw_data, protein_names, mouse_metadata$MouseID)
mouse_metadata <- mouse_metadata[match(rownames(mouse_profiles), mouse_metadata$MouseID), , drop = FALSE]

if (nrow(raw_data) != 1080L || nrow(mouse_profiles) != 72L ||
    ncol(mouse_profiles) != 77L || anyDuplicated(mouse_metadata$MouseID)) {
  stop("Expected the project workbook version with 1,080 rows, 72 mice and 77 proteins.")
}
cat("MOUSE-LEVEL CLASSIFICATION: NESTED, MOUSE-GROUPED CROSS-VALIDATION\n")
cat("Source workbook:", source_data$source_path, "\n")
cat("One arithmetic mean profile of up to 15 assay readings per mouse:", nrow(mouse_profiles), "mice x",
    ncol(mouse_profiles), "proteins.\n")
cat("The source study describes three technical replicates across five dilution levels per mouse. The workbook lacks explicit dilution/replicate identifiers, so these means are pragmatic baseline features, not biological means from 15 independent replicates.\n")
cat("No class labels, behaviour labels, treatment labels or mouse IDs are predictors.\n")
cat("Each validation fold holds out whole mouse profiles; preprocessing and tuning are refitted within training folds.\n")
cat("The same class-stratified mouse folds are reused across targets so their scores are paired on the same held-out mice.\n")
cat("Comparison: all predictors with training-fold median imputation versus removal of proteins with >5% missing mouse averages; direct profiles versus PCA retaining 90% of training variance.\n")
cat("Classifiers: RBF SVM, Random Forest and ridge/elastic-net/lasso-regularised logistic regression, all using inverse-frequency weights estimated from the training fold.\n")
cat("Logistic penalty strength is searched as a fraction (1, 0.1, 0.01) of a glmnet lambda path fitted within each training fold; the path is reused across fractions for efficiency.\n")
cat("Class imbalance is mild (7-10 mice per eight-class group; 34-38 for the binary factors), so no synthetic oversampling is used.\n")
cat("R-squared is not defined for these nominal targets; PCA explained variance is a different quantity. We report accuracy, balanced accuracy, macro-F1 and per-class precision, recall and F1. F-beta beyond F1 would require a pre-specified asymmetric precision-recall cost.\n")
cat("The eight-class logistic model is an exploratory comparator: inner training folds contain fewer than eight mice per class, so its estimates may be unstable.\n")
cat("The behaviour target is the experimental protocol label; it does not indicate whether a mouse actually learnt.\n\n")

targets <- c("class", "Genotype", "Behavior")
target_display <- c(class = "Eight-class label", Genotype = "Genotype",
                    Behavior = "Behaviour protocol")
missing_strategies <- c("retain", "remove_sparse")
representations <- c("raw", "pca90")
classifiers_by_target <- list(
  class = c("SVM", "RandomForest", "RegularisedLogistic"),
  Genotype = c("SVM", "RandomForest", "RegularisedLogistic"),
  Behavior = c("SVM", "RandomForest", "RegularisedLogistic")
)
repeats <- suppressWarnings(as.integer(Sys.getenv("AM_PROJECT_CV_REPEATS", "5")))
if (is.na(repeats) || repeats < 1L) stop("AM_PROJECT_CV_REPEATS must be a positive integer.")
outer_folds <- 5L
inner_folds <- 3L
analysis_results <- list()
result_index <- 0L
analysis_start <- proc.time()[["elapsed"]]
total_analyses <- sum(vapply(targets, function(target_name) {
  length(missing_strategies) * length(representations) *
    length(classifiers_by_target[[target_name]])
}, numeric(1)))

for (target_name in targets) {
  for (missing_strategy in missing_strategies) {
    for (representation in representations) {
      for (classifier in classifiers_by_target[[target_name]]) {
        result_index <- result_index + 1L
        cat(sprintf("[%02d/%02d] %s | %s | %s | %s\n",
                    result_index, total_analyses, target_name,
                    missing_strategy, representation, classifier))
        analysis_results[[result_index]] <- am_run_nested_group_cv(
          x = mouse_profiles, metadata = mouse_metadata,
          target_name = target_name,
          missing_strategy = missing_strategy,
          representation = representation,
          method = classifier,
          repeats = repeats, outer_folds = outer_folds,
          inner_folds = inner_folds, stratify_name = "class",
          seed = 20261117L, verbose = FALSE
        )
      }
    }
  }
}

model_summary <- am_summarise_cv_results(analysis_results)
model_summary_print <- model_summary
metric_columns <- grep("^(mean|sd)_", names(model_summary_print), value = TRUE)
model_summary_print[metric_columns] <- lapply(model_summary_print[metric_columns], round, 3)
cat("\nRepeated outer-fold performance (mean and SD across complete grouped-CV repeats):\n")
print(model_summary_print, row.names = FALSE)
cat("\nThe eight-class task is primary; genotype and behaviour-protocol tasks are secondary factor-wise comparisons.\n")
cat("Balanced accuracy (the macro-average of class recall) and macro-F1 give equal importance to every class; accuracy is reported for context. Per-class precision, recall and F1 are also reported below.\n")
cat("The reported SD measures variation across repeated partitions, not a formal confidence interval.\n")
cat("Outer-CV summaries by fixed candidate pipeline are descriptive comparisons. The full pipeline-selection procedure is evaluated separately, with its pipeline selected using inner CV within each outer training set.\n")
cat("Reference balanced-accuracy levels are 1/8 for the eight-class task and 1/2 for each binary task.\n")
for (target_name in targets) {
  target_counts <- table(mouse_metadata[[target_name]])
  cat(sprintf("  %s: %s mice per class; majority-class accuracy reference %.3f.\n",
              target_display[[target_name]],
              paste(paste(names(target_counts), as.integer(target_counts), sep = "="),
                    collapse = ", "),
              max(target_counts) / sum(target_counts)))
}
failed_candidate_fits <- sum(vapply(analysis_results, `[[`, integer(1), "errors"))
cat("Failed inner-fold candidate fits handled during tuning:", failed_candidate_fits, "\n")
if (failed_candidate_fits > 0L) {
  failure_messages <- unique(unlist(lapply(analysis_results, `[[`, "error_messages")))
  cat("Distinct candidate-fit messages:\n")
  print(failure_messages)
}
cat(sprintf("Nested-CV analysis elapsed time: %.1f minutes.\n",
            (proc.time()[["elapsed"]] - analysis_start) / 60))

performance_long <- rbind(
  data.frame(model_summary[, c("target", "missing_strategy", "representation", "classifier")],
             metric = "Balanced accuracy", mean = model_summary$mean_balanced_accuracy,
             sd = model_summary$sd_balanced_accuracy),
  data.frame(model_summary[, c("target", "missing_strategy", "representation", "classifier")],
             metric = "Macro-F1", mean = model_summary$mean_macro_f1,
             sd = model_summary$sd_macro_f1)
)
performance_long$target_plot <- factor(
  unname(target_display[performance_long$target]),
  levels = unname(target_display[targets])
)
performance_plot <- ggplot2::ggplot(
  performance_long,
  ggplot2::aes(x = classifier, y = mean, colour = missing_strategy,
               shape = representation, group = interaction(missing_strategy, representation))
) +
  ggplot2::geom_point(position = ggplot2::position_dodge(width = 0.55), size = 2.7) +
  ggplot2::geom_errorbar(
    ggplot2::aes(ymin = pmax(0, mean - sd), ymax = pmin(1, mean + sd)),
    position = ggplot2::position_dodge(width = 0.55), width = 0.16
  ) +
  ggplot2::facet_grid(metric ~ target_plot) +
  ggplot2::scale_colour_manual(
    values = c(retain = "#0072B2", remove_sparse = "#D55E00"),
    labels = c(retain = "All predictors, median imputation",
               remove_sparse = "Remove predictors >5% missing")
  ) +
  ggplot2::scale_shape_manual(values = c(raw = 16, pca90 = 17),
                              labels = c(raw = "Protein profiles", pca90 = "PCA (90%)")) +
  ggplot2::scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2),
                              expand = ggplot2::expansion(mult = c(0, 0.02))) +
  ggplot2::labs(
    title = "Mouse-level classification performance",
    subtitle = "Mouse-level means; error bars show SD across five grouped-CV runs; use nested selection below for pipeline-level performance",
    x = NULL, y = "Performance", colour = "Missing-data strategy", shape = "Predictor representation"
  ) +
  ggplot2::theme_minimal(base_size = 10) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    panel.grid.major.x = ggplot2::element_blank(),
    axis.text.x = ggplot2::element_text(angle = 30, hjust = 1),
    legend.position = "bottom",
    legend.box = "vertical",
    plot.title = ggplot2::element_text(face = "bold")
  )
  save_ggplot(performance_plot, "01_model_performance_comparison.png", 17, 9)

for (target_name in targets) {
  selection <- am_nested_selection_results(
    analysis_results, target_name, levels(mouse_metadata[[target_name]])
  )
  selected_predictions <- selection$predictions
  summary_print <- selection$summary
  summary_print[grep("^(mean|sd)_", names(summary_print), value = TRUE)] <-
    lapply(summary_print[grep("^(mean|sd)_", names(summary_print), value = TRUE)], round, 3)
  cat(sprintf("\nNested pipeline-selection performance for %s (outer-CV estimate of the full inner-selection procedure):\n",
              target_display[[target_name]]))
  print(summary_print, row.names = FALSE)
  classwise <- selection$classwise_summary
  classwise_print <- data.frame(
    Class = classwise$class,
    Mice_per_repeat = classwise$support,
    Precision_mean_SD = sprintf("%.3f ± %.3f", classwise$mean_precision, classwise$sd_precision),
    Recall_mean_SD = sprintf("%.3f ± %.3f", classwise$mean_recall, classwise$sd_recall),
    F1_mean_SD = sprintf("%.3f ± %.3f", classwise$mean_f1, classwise$sd_f1),
    check.names = FALSE
  )
  cat("Per-class precision, recall and F1 (mean ± SD across complete repeats; SD is not a confidence interval):\n")
  print(classwise_print, row.names = FALSE)
  cat("Pipelines selected using inner CV across outer folds (selection frequency, not a ranking of outer-test performance):\n")
  print(selection$configuration_counts, row.names = FALSE)
  levels_target <- levels(mouse_metadata[[target_name]])
  confusion <- table(
    Observed = factor(selected_predictions$observed, levels = levels_target),
    Predicted = factor(selected_predictions$predicted, levels = levels_target)
  )
  row_proportions <- prop.table(confusion, margin = 1)
  confusion_data <- as.data.frame(as.table(confusion), stringsAsFactors = FALSE)
  names(confusion_data) <- c("observed", "predicted", "count")
  confusion_data$proportion <- as.vector(row_proportions)
  confusion_data$label <- sprintf("%d\n%.0f%%", confusion_data$count,
                                  100 * confusion_data$proportion)
  confusion_plot <- ggplot2::ggplot(
    confusion_data,
    ggplot2::aes(x = predicted, y = observed, fill = proportion)
  ) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.4) +
    ggplot2::geom_text(ggplot2::aes(label = label), size = if (target_name == "class") 2.8 else 3.8,
                       colour = "#202020", lineheight = 0.9) +
    ggplot2::scale_fill_gradient(low = "#F7FBFF", high = "#2166AC", limits = c(0, 1),
                                 breaks = seq(0, 1, 0.25), labels = scales::percent) +
    ggplot2::scale_y_discrete(limits = rev(levels_target)) +
    ggplot2::coord_equal() +
    ggplot2::labs(
      title = paste("Out-of-fold confusion matrix:",
                    target_display[[target_name]]),
      subtitle = "Inner-CV-selected pipeline; one held-out prediction per mouse per repeat",
      x = "Predicted class", y = "Observed class", fill = "Within-class\nproportion"
    ) +
    ggplot2::theme_minimal(base_size = if (target_name == "class") 9 else 11) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 35, hjust = 1),
      plot.title = ggplot2::element_text(face = "bold")
    )
  save_ggplot(confusion_plot, paste0("02_confusion_", target_name, ".png"),
              if (target_name == "class") 10 else 7,
              if (target_name == "class") 8 else 6)
  cat("The confusion matrix describes out-of-fold predictions from the full inner-selected procedure, not one fixed classifier configuration.\n")
}

selected_parameters <- do.call(rbind, lapply(analysis_results, `[[`, "tuning"))
cat("\nMost frequently selected hyperparameter settings within each candidate pipeline (by outer fold):\n")
parameter_counts <- as.data.frame(table(
  selected_parameters$target, selected_parameters$missing_strategy,
  selected_parameters$representation, selected_parameters$classifier,
  selected_parameters$selected_parameters
), stringsAsFactors = FALSE)
names(parameter_counts) <- c("target", "missing_strategy", "representation",
                             "classifier", "parameters", "fold_count")
parameter_counts <- parameter_counts[parameter_counts$fold_count > 0, , drop = FALSE]
parameter_counts <- parameter_counts[order(parameter_counts$target,
                                           parameter_counts$classifier,
                                           -parameter_counts$fold_count), , drop = FALSE]
print(utils::head(parameter_counts, 20), row.names = FALSE)

cat("\nNo separate holdout cohort is available. Treat these grouped nested-CV results as internal estimates for a small dataset, and report their variability and class-wise errors.\n")
cat("Saved classification figures in:", normalizePath(plot_output_dir, winslash = "/"), "\n")
