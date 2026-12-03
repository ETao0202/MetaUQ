#!/usr/bin/env Rscript
# Refit the published baseline and compare corrections on the authors' Zymo DRAM tables.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript benchmark_external_module_fullness.R EISENHOFER_REPO OUTPUT_DIR")
}
upstream <- normalizePath(args[1L], mustWork = TRUE)
dir.create(args[2L], recursive = TRUE, showWarnings = FALSE)
destination <- normalizePath(args[2L], mustWork = TRUE)
revision <- system2("git", c("-C", shQuote(upstream), "rev-parse", "HEAD"), stdout = TRUE)
stopifnot(identical(revision, "22966c3867c8172646d29b1e6724bbfa638886b0"))

refit_published_models <- function() {
  stage <- tempfile("module-fullness-")
  dir.create(stage)
  previous <- setwd(stage)
  on.exit({
    setwd(previous)
    unlink(stage, recursive = TRUE)
  })
  stopifnot(file.symlink(file.path(upstream, "data"), "input-data"))
  dir.create("data")
  stopifnot(file.symlink("../input-data/mag_data", "data/mag_data"))
  stopifnot(file.symlink("../input-data/genome_stats.csv", "data/genome_stats.csv"))
  source_lines <- readLines(file.path(upstream, "code", "Step1_Load_and_Prepare_Data.R"))
  # R may remove the UTF-8 BOM from this CSV header, depending on the local R build.
  source_lines <- sub("quality\\$ď.żAccession", "quality[[1L]]", source_lines)
  fit <- new.env()
  invisible(utils::capture.output(eval(parse(text = source_lines), envir = fit)))
  stopifnot(all(fit$Explanatory_dataset$Completeness > 0),
            identical(colnames(fit$dram_product_ColRed), fit$n_steps_RowRed$ModuleID))
  source(file.path(upstream, "code", "Step2_Fit_Fullness-Completeness_GLMMs.R"), local = fit)
  setNames(fit$models_list, colnames(fit$dram_product_ColRed))
}

models <- refit_published_models()
zymo <- file.path(upstream, "data", "zymo_MAG_data")
modules <- read.delim(gzfile(file.path(zymo, "simulated_zymo_all_distillate_product.tsv.gz")))
metadata <- read.delim(file.path(zymo, "checkM_stats_zymo_subsampled.tsv"))
stopifnot(!anyDuplicated(modules$genome), !anyDuplicated(metadata$bin_id),
          setequal(metadata$bin_id, modules$genome))
modules <- modules[match(metadata$bin_id, modules$genome), ]
module_ids <- intersect(grep("M0", names(modules), value = TRUE), names(models))
target <- grepl("_complete_genome$", metadata$bin_id)
references <- setNames(which(target), sub("_complete_genome$", "", metadata$bin_id[target]))
test <- metadata[which(metadata$subsample_rate %in% c(70, 80, 90)), ]
stopifnot(nrow(test) == 240L, length(references) == 8L, !anyDuplicated(names(references)),
          all(test$source %in% names(references)), all(test$completeness > 0),
          all(test$completeness <= 100), length(module_ids) > 0L)
observed <- as.matrix(modules[match(test$bin_id, modules$genome), module_ids])
truth <- as.matrix(modules[references[test$source], module_ids])
stopifnot(all(observed >= 0 & observed <= 1), all(truth >= 0 & truth <= 1))

test_phylum <- ifelse(grepl("^(Escherichia|Pseudomonas|Salmonella)_", test$source),
                       "Proteobacteria", "Firmicutes")
actual <- data.frame(Phylum = test_phylum, Completeness = test$completeness)
complete <- transform(actual, Completeness = 100)
observed_mean <- vapply(models[module_ids], predict, numeric(nrow(test)),
                        newdata = actual, type = "response")
complete_mean <- vapply(models[module_ids], predict, numeric(nrow(test)),
                        newdata = complete, type = "response")
stopifnot(all(is.finite(observed_mean)), all(is.finite(complete_mean)))

clamp <- function(x) pmax(pmin(x, 1), 0)
inverse_completeness <- 100 / test$completeness
# Preserve the authors' rounding before taking the difference (Step 5).
published <- clamp(observed + round(complete_mean, 1) - round(observed_mean, 1))
# Use the same fitted models. Scale supporting evidence by their expected under-recovery,
# capped at inverse completeness. A zero remains zero without observed module evidence.
ratio <- complete_mean / pmax(observed_mean, .Machine$double.eps)
gain <- pmin(pmax(ratio, 1), inverse_completeness)
methods <- list(raw = observed, inverse_completeness = clamp(observed * inverse_completeness),
                eisenhofer = published, observed_module_scaling = clamp(observed * gain))

scores <- do.call(rbind, lapply(names(methods), function(method) {
  data.frame(method = method, bin_id = test$bin_id, source = test$source,
             subsample_rate = test$subsample_rate, checkm_completeness = test$completeness,
             module = rep(module_ids, each = nrow(test)), observed = as.vector(observed),
             truth = as.vector(truth), prediction = as.vector(methods[[method]]))
}))
scores$error <- scores$prediction - scores$truth
scores$absolute_error <- abs(scores$error)
scores$squared_error <- scores$error^2
scores$false_positive <- as.integer(scores$prediction > 0)

metrics <- function(data, groups) {
  grouped <- split(data, data[groups], drop = TRUE)
  do.call(rbind, lapply(grouped, function(block) {
    absent <- block$truth == 0
    no_evidence <- block$observed == 0
    present <- !absent
    data.frame(block[1L, groups, drop = FALSE], n_bins = length(unique(block$bin_id)),
               n_source_genomes = length(unique(block$source)), n_module_values = nrow(block),
               mae = mean(block$absolute_error), rmse = sqrt(mean(block$squared_error)),
               bias = mean(block$error), mae_truth_present = mean(block$absolute_error[present]),
               absent_module_false_positive_rate = mean(block$false_positive[absent]),
               n_truth_present_observed_zero = sum(present & no_evidence),
               mae_truth_present_observed_zero = mean(block$absolute_error[present & no_evidence]),
               row.names = NULL)
  }))
}

write_tsv <- function(data, name) {
  write.table(data, file.path(destination, name), sep = "\t", row.names = FALSE, quote = FALSE)
}
overall <- metrics(scores, c("method"))
write_tsv(overall, "metrics.tsv")
write_tsv(metrics(scores, c("method", "source")), "metrics_by_source.tsv")
write_tsv(metrics(scores, c("method", "subsample_rate")), "metrics_by_subsample_rate.tsv")
connection <- gzfile(file.path(destination, "module_predictions.tsv.gz"), "wt")
write.table(scores[c("method", "bin_id", "source", "subsample_rate", "checkm_completeness",
                     "module", "observed", "truth", "prediction")], connection,
            sep = "\t", row.names = FALSE, quote = FALSE)
close(connection)
print(overall, row.names = FALSE)
