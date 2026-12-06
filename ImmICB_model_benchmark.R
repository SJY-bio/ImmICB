# ImmICB development, selected benchmarks, and external ROC plots
#
# Training requires data.table, caret, kernlab, pROC, MASS, randomForest, and ggplot2.
# Run: Rscript ImmICB_model_benchmark.R path/to/seed_42_10cohorts [output_dir]
# The input directory must contain prepared_inputs/<Cohort>/ImmICB_input.txt.
# These tables contain one pretreatment sample per patient, response labels
# (R or NR), and prepared expression columns named by HGNC symbols.
# Expression is log2(TPM + 1) except for the supplied NanoString scale in
# GSE140901. Keep unassayed genes as NA and measured zeros as zero.
#
# To score an existing locked model using data.table only:
# Rscript ImmICB_model_benchmark.R --predict AICSig_locked.rds input.tsv predictions.tsv
# The prediction input needs a unique Sample column and prepared gene columns.

genes <- c("AQR", "ARID4B", "CD84", "PSME4", "APBB1IP", "P2RY10", "OSGEP", "CYTH4", "IL2RB", "FNBP4", "ZNF142", "WIPF1",
           "PLEK", "ASH1L", "GON4L", "SMG7", "CD2", "CD48", "NCKAP1L", "ZNF236", "GIMAP4", "IREB2", "USP8", "POGZ",
           "UBAP2L", "PHIP", "RBMX", "PAXBP1", "PCNT", "METTL17", "SRRM2", "PRDM10", "BPTF", "GIMAP7", "EP400", "SH2D1A",
           "RBM33", "PRPF39", "EVI2B", "CXCR3", "TLR7", "SPN", "ZNF587", "CD274", "CTLA4", "CD47", "LAG3", "TIGIT",
           "ICOS", "GPR65", "ARIH1", "PTPN2", "CCR8", "SOX4")
classes <- c("R", "NR")
seed <- 42L
development <- "GSE218989"
cohorts <- c("GSE78220", "GSE91061", "GSE115821", "GSE126044", "GSE140901", "GSE207422",
             "Gide2019", "GSE166449", "Kim2018", "IMmotion150")
preprocessing <- list(Median = c("zv", "medianImpute"), Center_scale = c("zv", "medianImpute", "center", "scale"))
c_grid <- data.frame(C = c(0.01, 0.1, 1, 10))

read_input <- function(input_dir, cohort) {
  meta <- c("Cohort", "Sample", "Patient", "Timing", "Index_sample", "Response")
  file <- file.path(input_dir, "prepared_inputs", cohort, "ImmICB_input.txt")
  d <- data.table::fread(file = file, sep = "\t", select = c(meta, genes),
                         colClasses = list(character = setdiff(meta, "Index_sample"), numeric = genes))
  stopifnot(all(c(meta, genes) %in% names(d)), all(d$Cohort == cohort),
            all(d$Timing == "Pre"), all(d$Index_sample), all(d$Response %in% classes),
            all(classes %in% d$Response), !anyNA(d$Sample), !anyNA(d$Patient),
            all(nzchar(d$Sample)), all(nzchar(d$Patient)), !anyDuplicated(d$Sample), !anyDuplicated(d$Patient))
  x <- as.data.frame(d[, ..genes], row.names = d$Sample)
  list(x = x, y = factor(d$Response, levels = classes))
}

roc_curve <- function(y, p) pROC::roc(y, p, levels = c("NR", "R"), direction = "<", quiet = TRUE)
auc <- function(y, p) as.numeric(roc_curve(y, p)$auc)
probability_r <- function(fit, x) {
  p <- as.numeric(stats::predict(fit, newdata = x, type = "prob")[, "R"])
  stopifnot(length(p) == nrow(x), all(is.finite(p)))
  p
}

make_folds <- function(y, rng) {
  set.seed(rng)
  caret::createFolds(y, k = 5L)
}

cv_control <- function(y, folds) {
  train <- lapply(folds, function(i) setdiff(seq_along(y), i))
  caret::trainControl(method = "cv", number = length(folds), index = train, indexOut = folds,
    classProbs = TRUE, returnResamp = "final", returnData = FALSE, allowParallel = FALSE,
    summaryFunction = function(d, ...) c(ROC = if (all(is.finite(d$R))) auc(d$obs, d$R) else NA_real_))
}

# Use the original parameter grids and seed offsets for the selected classifiers.
model_specs <- function() {
  spec <- function(method, offset, grid = NULL, prep = "Median", args = list())
    list(method = method, offset = offset, grid = grid, prep = prep, args = args)
  both <- names(preprocessing)
  list(Logistic = spec("glm", 10L, prep = "Center_scale", args = list(family = stats::binomial())),
       SVM_Linear = spec("svmLinear", 20L, c_grid, both, list(scaled = FALSE)),
       Fisher_LDA = spec("lda", 30L, prep = both),
       RandomForest = spec("rf", 80L, data.frame(mtry = c(4, 8, 16)), args = list(ntree = 400)))
}

tune_models <- function(specs, x, y, folds, rng) {
  control <- cv_control(y, folds)
  lapply(specs, function(spec) {
    variants <- lapply(spec$prep, function(prep) {
      set.seed(rng + spec$offset + match(prep, names(preprocessing)))
      fit <- do.call(caret::train, c(list(x = x, y = y, method = spec$method, metric = "ROC",
        trControl = control, tuneGrid = spec$grid, tuneLength = 1L, preProcess = preprocessing[[prep]]), spec$args))
      stopifnot(length(fit$resample$ROC) == length(folds), all(is.finite(fit$resample$ROC)))
      list(fit = fit, prep = prep, cv_auc = mean(fit$resample$ROC))
    })
    variants[[which.max(vapply(variants, `[[`, numeric(1), "cv_auc"))]]
  })
}

# Store the trained preprocessing, R-oriented margin, and fitted probability map.
lock_linear_svm <- function(fit, prep) {
  k <- fit$finalModel
  sv <- kernlab::xmatrix(k)[[1]]
  stopifnot(identical(kernlab::lev(k), classes), setequal(colnames(sv), genes))
  w <- setNames(-drop(crossprod(kernlab::coef(k)[[1]], sv)), colnames(sv))
  pp <- fit$preProcess
  cal <- kernlab::prob.model(k)[[1]]
  list(genes = genes, weight = w[genes], intercept = kernlab::b(k)[1], C = fit$bestTune$C,
       center = if (is.null(pp$mean)) setNames(numeric(length(genes)), genes) else pp$mean[genes],
       scale = if (is.null(pp$std)) setNames(rep(1, length(genes)), genes) else pp$std[genes],
       median = pp$median[genes], preprocessing = prep,
       probability_slope = -cal$A, probability_intercept = cal$B, seed = seed, positive_class = "R")
}

locked_predict <- function(model, expression) {
  features <- model$genes
  missing <- setdiff(features, names(expression))
  expression[missing] <- rep(list(rep(NA_real_, nrow(expression))), length(missing))
  x <- expression[features]
  stopifnot(all(vapply(x, function(v) is.numeric(v) || all(is.na(v)), logical(1))))
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  z <- sweep(sweep(x, 2, model$center[features], "-"), 2, model$scale[features], "/")
  bad <- which(!is.finite(z), arr.ind = TRUE)
  z[bad] <- model$median[features][bad[, 2]]
  margin <- drop(z %*% model$weight[features]) + model$intercept
  list(Margin_R = margin, Probability_R = stats::plogis(model$probability_slope * margin + model$probability_intercept))
}

auc_table <- function(curves, label) {
  values <- do.call(rbind, lapply(curves, function(r) vapply(r, function(x) as.numeric(x$auc), numeric(1))))
  d <- data.table::as.data.table(values, keep.rownames = label)
  d$Mean_AUC <- rowMeans(values)
  d[order(-d$Mean_AUC, d[[label]])]
}

run_benchmark <- function(input_dir, output_dir = "immicb_results") {
  library(ggplot2)
  rng <- RNGkind()
  on.exit(do.call(RNGkind, as.list(rng)), add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
  write_tsv <- function(d, name) data.table::fwrite(d, file.path(output_dir, name), sep = "\t")
  save_plot <- function(p, name, width, height)
    ggsave(file.path(output_dir, name), p, device = pdf_device, width = width, height = height)

  dev <- read_input(input_dir, development)
  external <- setNames(lapply(cohorts, function(cohort) read_input(input_dir, cohort)), cohorts)
  stopifnot(identical(as.integer(table(dev$y)), c(168L, 187L)), all(is.finite(as.matrix(dev$x))),
            sum(vapply(external, function(d) length(d$y), integer(1))) == 452L,
            sum(vapply(external, function(d) sum(d$y == "R"), numeric(1))) == 160L)
  specs <- model_specs()
  folds <- make_folds(dev$y, seed)

  # Select settings within the development set and refit on all development patients.
  message("Fitting the full development cohort")
  full <- tune_models(specs, dev$x, dev$y, folds, seed)
  fitted <- full$SVM_Linear
  locked <- lock_linear_svm(fitted$fit, fitted$prep)
  stopifnot(all(is.finite(unlist(locked[c("weight", "center", "scale", "median")]))),
            all(locked$scale > 0), locked$probability_slope > 0)
  saveRDS(locked, file.path(output_dir, "AICSig_locked.rds"))

  # For each outer fold, repeat preprocessing selection and tuning on its training patients.
  cv <- setNames(lapply(seq_along(folds), function(i) {
    message("Evaluating outer fold ", i, " of ", length(folds))
    holdout <- folds[[i]]
    x <- dev$x[-holdout, , drop = FALSE]
    y <- dev$y[-holdout]
    fold_seed <- seed + 1000L * i
    inner <- tune_models(specs, x, y, make_folds(y, fold_seed), fold_seed)
    vapply(inner, function(m) auc(dev$y[holdout], probability_r(m$fit, dev$x[holdout, , drop = FALSE])), numeric(1))
  }), names(folds))
  cv <- do.call(cbind, cv)
  write_tsv(data.frame(Model = rownames(cv), cv, Mean_AUC = rowMeans(cv)), "Nested_CV_AUC.tsv")

  # Evaluate every full-development fit on the same archived external cohorts.
  # These ten cohorts were retained after an exploratory subset comparison.
  score <- function(fit, features) {
    lapply(external, function(d) roc_curve(d$y, probability_r(fit, d$x[, features, drop = FALSE])))
  }
  algorithm_roc <- lapply(full, function(m) score(m$fit, genes))
  algorithm_auc <- auc_table(algorithm_roc, "Model")
  write_tsv(algorithm_auc, "External_Algorithm_AUC.tsv")
  for (d in external) {
    p <- locked_predict(locked, d$x)$Probability_R
    stopifnot(max(abs(p - probability_r(fitted$fit, d$x))) < 1e-7)
  }

  # Compare AICSig with the ten highest-ranked univariate genes and CD274 alone.
  # Rank features using development data. Use the original fixed C for AICSig-lite.
  importance <- caret::filterVarImp(dev$x, dev$y)[genes, "R"]
  top10 <- head(genes[order(-importance, genes)], 10L)
  prep <- preprocessing[[fitted$prep]]
  set.seed(64L)
  lite <- caret::train(dev$x[, top10, drop = FALSE], dev$y, method = "svmLinear",
    tuneGrid = data.frame(C = locked$C), scaled = FALSE, preProcess = prep,
    trControl = caret::trainControl(method = "none", classProbs = TRUE, returnData = FALSE))
  pdl1_control <- cv_control(dev$y, folds)
  set.seed(seed + specs$SVM_Linear$offset + match(fitted$prep, names(preprocessing)))
  pdl1 <- caret::train(dev$x[, "CD274", drop = FALSE], dev$y, method = "svmLinear",
    trControl = pdl1_control, metric = "ROC", tuneGrid = c_grid, preProcess = prep, scaled = FALSE)
  signatures <- list(AICSig = algorithm_roc$SVM_Linear, `AICSig-lite` = score(lite, top10),
                     `PD-L1-only` = score(pdl1, "CD274"))
  signature_auc <- auc_table(signatures, "Signature")
  write_tsv(signature_auc, "External_Signature_AUC.tsv")
  write_tsv(data.frame(Rank = seq_along(top10), Gene = top10), "AICSig_lite_genes.tsv")
  write_tsv(data.table::rbindlist(lapply(full, function(m) data.frame(
    Preprocessing = m$prep, CV_AUC = m$cv_auc,
    Tuning = paste(names(m$fit$bestTune), unlist(m$fit$bestTune), sep = "=", collapse = ", "))),
    idcol = "Model"), "Selected_Model_Settings.tsv")

  # Plot cohort-level ImmICB ROC curves and equal-weight external benchmarks.
  curves <- algorithm_roc$SVM_Linear
  roc_data <- data.table::rbindlist(lapply(curves, function(r) {
    data.table::data.table(FPR = 1 - r$specificities, TPR = r$sensitivities)
  }), idcol = "Cohort")
  roc_labels <- sprintf("%s (%.3f)", cohorts, unlist(algorithm_auc[Model == "SVM_Linear", ..cohorts]))
  cohort_colours <- setNames(c("#007584", "#AD3152", "#4A54A4", "#B95815", "#438139",
                               "#793971", "#2385BC", "#97633A", "#BF617E", "#293848"), cohorts)
  p_roc <- ggplot(roc_data, aes(FPR, TPR, colour = Cohort)) +
    geom_abline(linetype = "dashed", colour = "grey65") +
    geom_path(linewidth = 0.75) + coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    scale_colour_manual(values = cohort_colours, breaks = cohorts, labels = roc_labels) +
    labs(x = "1 - Specificity", y = "Sensitivity", colour = "Cohort (AUC)") + theme_classic(base_size = 11)
  save_plot(p_roc, "ImmICB_external_ROC.pdf", 7, 4.5)

  colours <- c(Logistic = "#46a7a2", SVM_Linear = "#c25469", Fisher_LDA = "#c6d9df", RandomForest = "#f1aab2")
  algorithm_auc$Model <- factor(algorithm_auc$Model, levels = algorithm_auc$Model)
  p_algorithm <- ggplot(algorithm_auc, aes(Model, Mean_AUC, colour = Model)) +
    geom_line(aes(group = 1), colour = "grey65", linewidth = 0.4) +
    geom_point(shape = 18, size = 5) + scale_colour_manual(values = colours, guide = "none") +
    scale_x_discrete(labels = function(x) gsub("_", " ", x)) +
    labs(x = NULL, y = "Mean external ROC AUC") + theme_bw(base_size = 11)
  save_plot(p_algorithm, "Algorithm_mean_external_AUC.pdf", 5.5, 3)

  signature_auc$Highest_AUC <- apply(signature_auc[, ..cohorts], 1, max)
  signature_auc$Signature <- factor(signature_auc$Signature, levels = rev(signature_auc$Signature))
  points <- data.table::melt(signature_auc, id.vars = "Signature", measure.vars = c("Mean_AUC", "Highest_AUC"),
                              variable.name = "Statistic", value.name = "AUC")
  p_signature <- ggplot(signature_auc, aes(y = Signature)) +
    geom_segment(aes(x = 0, xend = Mean_AUC, yend = Signature), colour = "#ABA9CD", linewidth = 0.7) +
    geom_point(data = points, aes(x = AUC, shape = Statistic, colour = Statistic), size = 3) +
    scale_colour_manual(values = c(Mean_AUC = "#D8882C", Highest_AUC = "#439CA8"), labels = c("Mean", "Highest")) +
    scale_shape_manual(values = c(Mean_AUC = 16, Highest_AUC = 17), labels = c("Mean", "Highest")) +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
    labs(x = "External ROC AUC", y = NULL, colour = NULL, shape = NULL) +
    theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(), legend.position = "bottom")
  save_plot(p_signature, "Signature_external_AUC.pdf", 5.4, 2.6)
  writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
  message("Results written to ", output_dir)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args) || identical(args[1], "--help")) {
    cat("Rscript ImmICB_model_benchmark.R input_dir [output_dir]\n",
        "Rscript ImmICB_model_benchmark.R --predict model.rds input.tsv predictions.tsv\n", sep = "")
  } else if (identical(args[1], "--predict")) {
    stopifnot(length(args) == 4L)
    d <- data.table::fread(file = args[3], sep = "\t", colClasses = c(Sample = "character"))
    stopifnot(nrow(d) > 0L, "Sample" %in% names(d), !anyDuplicated(names(d)),
              !anyNA(d$Sample), all(nzchar(d$Sample)), !anyDuplicated(d$Sample))
    p <- locked_predict(readRDS(args[2]), as.data.frame(d))
    data.table::fwrite(data.frame(Sample = d$Sample, p), file = args[4], sep = "\t")
  } else {
    stopifnot(length(args) <= 2L)
    do.call(run_benchmark, as.list(args))
  }
}
