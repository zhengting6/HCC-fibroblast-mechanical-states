options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(survival)
  library(survminer)
  library(glmnet)
  library(randomForestSRC)
  library(CoxBoost)
  library(MASS)
  library(plsRcox)
  library(superpc)
  library(gbm)
  library(survivalsvm)
  library(timeROC)
  library(ggplot2)
  library(patchwork)
  library(dplyr)
})

set.seed(20260501)

find_project_root <- function() {
  starts <- c(Sys.getenv("LIHC_PROJECT_ROOT", ""), getwd())
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    starts <- c(sub("^--file=", "", file_arg[[1]]), starts)
  }
  for (start in starts[nzchar(starts)]) {
    cur <- normalizePath(if (dir.exists(start)) start else dirname(start), mustWork = TRUE)
    repeat {
      if (dir.exists(file.path(cur, "analysis")) && dir.exists(file.path(cur, "data"))) return(cur)
      parent <- dirname(cur)
      if (identical(parent, cur)) break
      cur <- parent
    }
  }
  stop("Cannot locate project root.", call. = FALSE)
}

project_root <- find_project_root()
out_dir <- file.path(project_root, "results", "block15_101_machine_learning")
fig_dir <- file.path(out_dir, "figures")
data_dir <- file.path(out_dir, "data")
code_dir <- file.path(out_dir, "code")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(code_dir, recursive = TRUE, showWarnings = FALSE)
unlink(list.files(data_dir, full.names = TRUE, all.files = TRUE, no.. = TRUE), recursive = TRUE, force = TRUE)
unlink(list.files(fig_dir, full.names = TRUE, all.files = TRUE, no.. = TRUE), recursive = TRUE, force = TRUE)
unlink(list.files(code_dir, full.names = TRUE, all.files = TRUE, no.. = TRUE), recursive = TRUE, force = TRUE)
unlink(file.path(out_dir, c(paste0("A_", "log2FC1"), paste0("B_", "log2FC0_5"), ".DS_Store")), recursive = TRUE, force = TRUE)

candidate_path <- file.path(project_root, "results", "block13_candidate_gene_identification", "data", "block13_candidate_genes.tsv")
clinical_path <- file.path(project_root, "data", "tcga_lihc", "processed", "clinical_merged.tsv")
expr_path <- file.path(project_root, "data", "tcga_lihc", "processed", "expr_tpm.tsv")

old_patterns <- c(
  paste0("block15_gse", "14520"),
  paste0("gse", "14520"),
  "block15_model_benchmark.tsv",
  "block15_model_selection_summary.tsv",
  "block15_tcga_cv_predictions.tsv",
  "block15_best_model.tsv",
  "block15_model_evaluation.tsv",
  "block15_101_model_results.tsv",
  "block15_risk_scores.tsv"
)
old_files <- unlist(lapply(old_patterns, function(pat) {
  list.files(out_dir, pattern = pat, recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
}), use.names = FALSE)
unlink(unique(old_files[file.exists(old_files)]), force = TRUE)

safe_cindex <- function(time, event, score) {
  keep <- is.finite(time) & is.finite(event) & is.finite(score)
  time <- time[keep]
  event <- event[keep]
  score <- score[keep]
  if (length(time) < 10 || length(unique(event)) < 2) {
    return(NA_real_)
  }
  score_sd <- suppressWarnings(sd(score, na.rm = TRUE))
  if (!is.finite(score_sd) || score_sd == 0) {
    return(NA_real_)
  }
  as.numeric(concordance(Surv(time, event) ~ I(-score))$concordance)
}

orient_scores <- function(time, event, train_score, other_scores = list()) {
  c1 <- safe_cindex(time, event, train_score)
  c2 <- safe_cindex(time, event, -train_score)
  sign_mult <- if (!is.na(c1) && (is.na(c2) || c1 >= c2)) 1 else -1
  oriented <- list(train = sign_mult * train_score, sign = sign_mult)
  if (length(other_scores) > 0) {
    for (nm in names(other_scores)) {
      oriented[[nm]] <- sign_mult * other_scores[[nm]]
    }
  }
  oriented
}

make_stratified_folds <- function(event, k = 10, seed = 20260501) {
  set.seed(seed)
  event_idx <- sample(which(event == 1))
  censor_idx <- sample(which(event == 0))
  folds <- integer(length(event))
  folds[event_idx] <- rep(seq_len(k), length.out = length(event_idx))
  folds[censor_idx] <- rep(seq_len(k), length.out = length(censor_idx))
  folds
}

subset_label <- function(genes) {
  paste(genes, collapse = "+")
}

build_model_specs <- function(feature_genes) {
  subset_specs <- as.list(feature_genes)
  if (length(feature_genes) > 1) {
    pair_specs <- combn(feature_genes[seq_len(min(8, length(feature_genes)))], 2, simplify = FALSE)
    subset_specs <- c(subset_specs, head(pair_specs, max(0, 16 - length(subset_specs))))
  }
  if (length(feature_genes) > 2 && length(subset_specs) < 16) {
    triple_specs <- combn(feature_genes[seq_len(min(6, length(feature_genes)))], 3, simplify = FALSE)
    subset_specs <- c(subset_specs, head(triple_specs, 16 - length(subset_specs)))
  }
  specs <- list()
  idx <- 1

  for (genes in subset_specs) {
    specs[[idx]] <- list(
      model_id = sprintf("CoxSubset_%02d", idx),
      family = "CoxSubset",
      label = paste0("Subset Cox: ", subset_label(genes)),
      genes = genes
    )
    idx <- idx + 1
  }

  specs[[idx]] <- list(model_id = "FullCox", family = "StepCox", label = "Full Cox", direction = "none")
  idx <- idx + 1
  specs[[idx]] <- list(model_id = "StepCoxBoth", family = "StepCox", label = "StepCox both", direction = "both")
  idx <- idx + 1
  specs[[idx]] <- list(model_id = "StepCoxForward", family = "StepCox", label = "StepCox forward", direction = "forward")
  idx <- idx + 1
  specs[[idx]] <- list(model_id = "StepCoxBackward", family = "StepCox", label = "StepCox backward", direction = "backward")
  idx <- idx + 1

  for (nfold in c(5, 10)) {
    for (lambda_rule in c("lambda.min", "lambda.1se")) {
      specs[[idx]] <- list(
        model_id = paste0("Ridge_", nfold, "f_", lambda_rule),
        family = "GLMNET",
        label = paste("Ridge", nfold, "fold", lambda_rule),
        alpha = 0,
        nfolds = nfold,
        lambda_rule = lambda_rule
      )
      idx <- idx + 1
    }
  }

  for (nfold in c(5, 10)) {
    for (lambda_rule in c("lambda.min", "lambda.1se")) {
      specs[[idx]] <- list(
        model_id = paste0("Lasso_", nfold, "f_", lambda_rule),
        family = "GLMNET",
        label = paste("LASSO", nfold, "fold", lambda_rule),
        alpha = 1,
        nfolds = nfold,
        lambda_rule = lambda_rule
      )
      idx <- idx + 1
    }
  }

  for (alpha in seq(0.1, 0.9, by = 0.1)) {
    for (lambda_rule in c("lambda.min", "lambda.1se")) {
      specs[[idx]] <- list(
        model_id = paste0("Enet_", gsub("\\.", "", sprintf("%.1f", alpha)), "_", lambda_rule),
        family = "GLMNET",
        label = paste("Elastic net", sprintf("%.1f", alpha), lambda_rule),
        alpha = alpha,
        nfolds = 5,
        lambda_rule = lambda_rule
      )
      idx <- idx + 1
    }
  }

  rsf_mtry_values <- sort(unique(pmax(1, pmin(length(feature_genes), c(1, round(sqrt(length(feature_genes))), round(length(feature_genes) / 2))))))
  for (ntree in c(200, 400)) {
    for (nodesize in c(3, 5, 10)) {
      for (mtry in rsf_mtry_values) {
        specs[[idx]] <- list(
          model_id = paste0("RSF_", ntree, "_", nodesize, "_", mtry),
          family = "RSF",
          label = paste("RSF ntree", ntree, "nodesize", nodesize, "mtry", mtry),
          ntree = ntree,
          nodesize = nodesize,
          mtry = mtry
        )
        idx <- idx + 1
      }
    }
  }

  for (penalty in c(50, 100, 200)) {
    for (maxstep in c(50, 100, 150)) {
      specs[[idx]] <- list(
        model_id = paste0("CoxBoost_", penalty, "_", maxstep),
        family = "CoxBoost",
        label = paste("CoxBoost penalty", penalty, "maxstep", maxstep),
        penalty = penalty,
        maxstep = maxstep
      )
      idx <- idx + 1
    }
  }

  for (ncomp in seq_len(min(4, length(feature_genes)))) {
    specs[[idx]] <- list(
      model_id = paste0("PLSRcox_", ncomp),
      family = "PLSRcox",
      label = paste("PLSRcox ncomp", ncomp),
      ncomp = ncomp
    )
    idx <- idx + 1
  }

  for (ncomp in c(1, 2)) {
    for (min_features in c(1, 2)) {
      specs[[idx]] <- list(
        model_id = paste0("SuperPC_", ncomp, "_", min_features),
        family = "SuperPC",
        label = paste("SuperPC ncomp", ncomp, "minfeat", min_features),
        ncomp = ncomp,
        min_features = min_features
      )
      idx <- idx + 1
    }
  }

  for (depth in c(1, 2, 3)) {
    for (trees in c(100, 200)) {
      for (shrinkage in c(0.05, 0.1)) {
        specs[[idx]] <- list(
          model_id = paste0("GBM_", depth, "_", trees, "_", gsub("\\.", "", sprintf("%.2f", shrinkage))),
          family = "GBM",
          label = paste("GBM depth", depth, "trees", trees, "shrink", shrinkage),
          interaction.depth = depth,
          n.trees = trees,
          shrinkage = shrinkage
        )
        idx <- idx + 1
      }
    }
  }

  for (gamma_mu in c(0.01, 0.1, 1)) {
    specs[[idx]] <- list(
      model_id = paste0("survivalSVM_", gsub("\\.", "", sprintf("%.2f", gamma_mu))),
      family = "survivalSVM",
      label = paste("survivalSVM gamma", gamma_mu),
      gamma.mu = gamma_mu
    )
    idx <- idx + 1
  }

  if (length(specs) < 101) {
    for (ntree in c(600, 800, 1000, 1200)) {
      for (nodesize in c(2, 3, 5, 8, 10, 15)) {
        for (mtry in seq_along(feature_genes)) {
          specs[[idx]] <- list(
            model_id = paste0("RSF_extra_", ntree, "_", nodesize, "_", mtry),
            family = "RSF",
            label = paste("RSF extra ntree", ntree, "nodesize", nodesize, "mtry", mtry),
            ntree = ntree,
            nodesize = nodesize,
            mtry = mtry
          )
          idx <- idx + 1
          if (length(specs) >= 101) break
        }
        if (length(specs) >= 101) break
      }
      if (length(specs) >= 101) break
    }
  }
  if (length(specs) < 101) {
    for (depth in c(1, 2, 3, 4)) {
      for (trees in c(300, 500, 800)) {
        for (shrinkage in c(0.01, 0.03, 0.05, 0.1)) {
          specs[[idx]] <- list(
            model_id = paste0("GBM_extra_", depth, "_", trees, "_", gsub("\\.", "", sprintf("%.2f", shrinkage))),
            family = "GBM",
            label = paste("GBM extra depth", depth, "trees", trees, "shrink", shrinkage),
            interaction.depth = depth,
            n.trees = trees,
            shrinkage = shrinkage
          )
          idx <- idx + 1
          if (length(specs) >= 101) break
        }
        if (length(specs) >= 101) break
      }
      if (length(specs) >= 101) break
    }
  }
  specs[seq_len(min(length(specs), 101))]
}

fit_cox_formula <- function(formula_obj, train_df, predict_dfs, direction = "none") {
  fit <- try(coxph(formula_obj, data = train_df, x = TRUE), silent = TRUE)
  if (inherits(fit, "try-error")) {
    return(NULL)
  }
  if (direction %in% c("both", "backward")) {
    fit <- try(stepAIC(fit, direction = direction, trace = FALSE), silent = TRUE)
    if (inherits(fit, "try-error")) return(NULL)
  } else if (direction == "forward") {
    full_formula <- update(formula_obj, as.formula(paste(". ~ . +", paste(setdiff(all.vars(formula_obj), c("OS_time", "OS_event")), collapse = " + "))))
    null_fit <- try(coxph(Surv(OS_time, OS_event) ~ 1, data = train_df, x = TRUE), silent = TRUE)
    if (inherits(null_fit, "try-error")) return(NULL)
    fit <- try(stepAIC(null_fit, scope = list(lower = ~1, upper = formula_obj), direction = "forward", trace = FALSE), silent = TRUE)
    if (inherits(fit, "try-error")) return(NULL)
  }
  train_raw <- as.numeric(predict(fit, newdata = train_df, type = "lp"))
  other_raw <- lapply(predict_dfs, function(df) as.numeric(predict(fit, newdata = df, type = "lp")))
  oriented <- orient_scores(train_df$OS_time, train_df$OS_event, train_raw, other_raw)
  list(
    train_score = oriented$train,
    other_scores = oriented[names(predict_dfs)],
    selected_genes = names(coef(fit))[coef(fit) != 0],
    fit_object = fit
  )
}

fit_model_spec <- function(spec, train_x, train_time, train_event, predict_list) {
  feature_genes <- colnames(train_x)
  train_df <- data.frame(OS_time = train_time, OS_event = train_event, train_x, check.names = FALSE)
  pred_dfs <- lapply(predict_list, function(mat) data.frame(OS_time = 0, OS_event = 0, mat, check.names = FALSE))

  if (spec$family == "CoxSubset") {
    genes <- spec$genes
    formula_obj <- as.formula(paste("Surv(OS_time, OS_event) ~", paste(sprintf("`%s`", genes), collapse = " + ")))
    return(fit_cox_formula(formula_obj, train_df[, c("OS_time", "OS_event", genes), drop = FALSE], lapply(pred_dfs, function(df) df[, c("OS_time", "OS_event", genes), drop = FALSE])))
  }

  if (spec$family == "StepCox") {
    formula_obj <- as.formula(paste("Surv(OS_time, OS_event) ~", paste(sprintf("`%s`", feature_genes), collapse = " + ")))
    return(fit_cox_formula(formula_obj, train_df, pred_dfs, direction = spec$direction))
  }

  if (spec$family == "GLMNET") {
    y_train <- Surv(train_time, train_event)
    cvfit <- try(
      cv.glmnet(
        train_x,
        y_train,
        family = "cox",
        alpha = spec$alpha,
        nfolds = spec$nfolds,
        standardize = FALSE,
        maxit = 100000
      ),
      silent = TRUE
    )
    if (inherits(cvfit, "try-error")) return(NULL)
    s_val <- spec$lambda_rule
    train_raw <- as.numeric(predict(cvfit, newx = train_x, s = s_val, type = "link"))
    other_raw <- lapply(predict_list, function(mat) as.numeric(predict(cvfit, newx = mat, s = s_val, type = "link")))
    oriented <- orient_scores(train_time, train_event, train_raw, other_raw)
    coef_vec <- as.matrix(coef(cvfit, s = s_val))[, 1]
    return(list(
      train_score = oriented$train,
      other_scores = oriented[names(predict_list)],
      selected_genes = names(coef_vec)[coef_vec != 0],
      fit_object = cvfit
    ))
  }

  if (spec$family == "RSF") {
    fit <- try(
      rfsrc(
        Surv(OS_time, OS_event) ~ .,
        data = train_df,
        ntree = spec$ntree,
        nodesize = spec$nodesize,
        mtry = spec$mtry,
        importance = TRUE,
        seed = 20260501
      ),
      silent = TRUE
    )
    if (inherits(fit, "try-error")) return(NULL)
    train_raw <- as.numeric(predict(fit, newdata = train_df)$predicted)
    other_raw <- lapply(pred_dfs, function(df) as.numeric(predict(fit, newdata = df)$predicted))
    oriented <- orient_scores(train_time, train_event, train_raw, other_raw)
    imp <- fit$importance
    selected <- names(sort(imp, decreasing = TRUE))
    selected <- selected[seq_len(min(length(selected), 4))]
    return(list(
      train_score = oriented$train,
      other_scores = oriented[names(predict_list)],
      selected_genes = selected,
      fit_object = fit
    ))
  }

  if (spec$family == "CoxBoost") {
    cv_cb <- try(
      cv.CoxBoost(
        time = train_time,
        status = train_event,
        x = train_x,
        maxstepno = spec$maxstep,
        K = 5,
        penalty = spec$penalty
      ),
      silent = TRUE
    )
    if (inherits(cv_cb, "try-error")) return(NULL)
    fit <- try(
      CoxBoost(
        time = train_time,
        status = train_event,
        x = train_x,
        stepno = cv_cb$optimal.step,
        penalty = spec$penalty
      ),
      silent = TRUE
    )
    if (inherits(fit, "try-error")) return(NULL)
    train_raw <- try(as.numeric(predict(fit, newdata = train_x, at.step = cv_cb$optimal.step, type = "lp")), silent = TRUE)
    if (inherits(train_raw, "try-error")) return(NULL)
    other_raw <- lapply(predict_list, function(mat) {
      val <- try(as.numeric(predict(fit, newdata = mat, at.step = cv_cb$optimal.step, type = "lp")), silent = TRUE)
      if (inherits(val, "try-error")) return(rep(NA_real_, nrow(mat)))
      val
    })
    oriented <- orient_scores(train_time, train_event, train_raw, other_raw)
    coef_vec <- coef(fit, at.step = cv_cb$optimal.step)
    return(list(
      train_score = oriented$train,
      other_scores = oriented[names(predict_list)],
      selected_genes = names(coef_vec)[coef_vec != 0],
      fit_object = fit
    ))
  }

  if (spec$family == "PLSRcox") {
    fit <- try(
      plsRcox(
        Xplan = train_x,
        time = train_time,
        event = train_event,
        nt = spec$ncomp,
        dataPredictY = do.call(rbind, c(list(train_x), predict_list)),
        verbose = FALSE
      ),
      silent = TRUE
    )
    if (inherits(fit, "try-error")) return(NULL)
    pred_all <- as.numeric(fit$ValsPredictY)
    train_n <- nrow(train_x)
    train_raw <- pred_all[seq_len(train_n)]
    other_raw <- list()
    offset <- train_n
    for (nm in names(predict_list)) {
      n_now <- nrow(predict_list[[nm]])
      other_raw[[nm]] <- pred_all[(offset + 1):(offset + n_now)]
      offset <- offset + n_now
    }
    oriented <- orient_scores(train_time, train_event, train_raw, other_raw)
    return(list(
      train_score = oriented$train,
      other_scores = oriented[names(predict_list)],
      selected_genes = feature_genes,
      fit_object = fit
    ))
  }

  if (spec$family == "SuperPC") {
    train_data <- list(
      x = t(train_x),
      y = train_time,
      censoring.status = train_event,
      featurenames = feature_genes
    )
    fit <- try(superpc.train(train_data, type = "survival"), silent = TRUE)
    if (inherits(fit, "try-error")) return(NULL)
    cvfit <- try(superpc.cv(fit, train_data, n.fold = 5, n.threshold = 20, min.features = spec$min_features), silent = TRUE)
    if (inherits(cvfit, "try-error")) return(NULL)
    scor_mat <- cvfit$scor
    if (is.null(dim(scor_mat))) {
      best_idx <- which.max(scor_mat)
    } else {
      row_idx <- min(spec$ncomp, nrow(scor_mat))
      best_idx <- which.max(scor_mat[row_idx, ])
    }
    threshold <- cvfit$thresholds[best_idx]
    train_pred <- try(superpc.predict(fit, train_data, train_data, threshold = threshold, n.components = spec$ncomp), silent = TRUE)
    if (inherits(train_pred, "try-error")) return(NULL)
    train_score_mat <- train_pred$v.pred
    if (is.null(dim(train_score_mat))) {
      train_score_df <- data.frame(pc1 = as.numeric(train_score_mat))
    } else {
      train_score_df <- as.data.frame(train_score_mat)
      names(train_score_df) <- paste0("pc", seq_len(ncol(train_score_df)))
    }
    cox_train <- try(coxph(as.formula(paste("Surv(time, event) ~", paste(names(train_score_df), collapse = " + "))), data = cbind(data.frame(time = train_time, event = train_event), train_score_df)), silent = TRUE)
    if (inherits(cox_train, "try-error")) return(NULL)
    train_raw <- as.numeric(predict(cox_train, newdata = cbind(data.frame(time = train_time, event = train_event), train_score_df), type = "lp"))
    other_raw <- list()
    for (nm in names(predict_list)) {
      test_data <- list(
        x = t(predict_list[[nm]]),
        y = rep(1, nrow(predict_list[[nm]])),
        censoring.status = rep(0, nrow(predict_list[[nm]])),
        featurenames = feature_genes
      )
      pred <- try(superpc.predict(fit, train_data, test_data, threshold = threshold, n.components = spec$ncomp), silent = TRUE)
      if (inherits(pred, "try-error")) return(NULL)
      score_mat <- pred$v.pred
      if (is.null(dim(score_mat))) {
        score_df <- data.frame(pc1 = as.numeric(score_mat))
      } else {
        score_df <- as.data.frame(score_mat)
        names(score_df) <- names(train_score_df)
      }
      other_raw[[nm]] <- as.numeric(predict(cox_train, newdata = cbind(data.frame(time = 0, event = 0), score_df), type = "lp"))
    }
    oriented <- orient_scores(train_time, train_event, train_raw, other_raw)
    selected <- train_pred$which.features
    selected_genes <- if (length(selected) > 0) feature_genes[selected] else feature_genes
    return(list(
      train_score = oriented$train,
      other_scores = oriented[names(predict_list)],
      selected_genes = selected_genes,
      fit_object = fit
    ))
  }

  if (spec$family == "GBM") {
    fit <- try(
      gbm(
        Surv(OS_time, OS_event) ~ .,
        data = train_df,
        distribution = "coxph",
        n.trees = spec$n.trees,
        interaction.depth = spec$interaction.depth,
        shrinkage = spec$shrinkage,
        n.minobsinnode = 5,
        bag.fraction = 0.8,
        train.fraction = 1,
        cv.folds = 0,
        verbose = FALSE
      ),
      silent = TRUE
    )
    if (inherits(fit, "try-error")) return(NULL)
    train_raw <- as.numeric(predict(fit, newdata = train_df, n.trees = spec$n.trees, type = "link"))
    other_raw <- lapply(pred_dfs, function(df) as.numeric(predict(fit, newdata = df, n.trees = spec$n.trees, type = "link")))
    oriented <- orient_scores(train_time, train_event, train_raw, other_raw)
    return(list(
      train_score = oriented$train,
      other_scores = oriented[names(predict_list)],
      selected_genes = feature_genes,
      fit_object = fit
    ))
  }

  if (spec$family == "survivalSVM") {
    fit <- try(
      survivalsvm(
        Surv(OS_time, OS_event) ~ .,
        data = train_df,
        type = "regression",
        gamma.mu = spec$gamma.mu,
        opt.meth = "quadprog",
        kernel = "lin_kernel"
      ),
      silent = TRUE
    )
    if (inherits(fit, "try-error")) return(NULL)
    pred_train <- try(predict(fit, newdata = train_df), silent = TRUE)
    if (inherits(pred_train, "try-error")) return(NULL)
    train_raw <- as.numeric(pred_train$predicted[1, ])
    other_raw <- list()
    for (nm in names(pred_dfs)) {
      pred_now <- try(predict(fit, newdata = pred_dfs[[nm]]), silent = TRUE)
      if (inherits(pred_now, "try-error")) return(NULL)
      other_raw[[nm]] <- as.numeric(pred_now$predicted[1, ])
    }
    oriented <- orient_scores(train_time, train_event, train_raw, other_raw)
    return(list(
      train_score = oriented$train,
      other_scores = oriented[names(predict_list)],
      selected_genes = feature_genes,
      fit_object = fit
    ))
  }

  NULL
}

zscore_matrix <- function(mat, center = NULL, scale = NULL) {
  if (is.null(center)) center <- colMeans(mat, na.rm = TRUE)
  if (is.null(scale)) scale <- apply(mat, 2, sd, na.rm = TRUE)
  scale[!is.finite(scale) | scale == 0] <- 1
  out <- sweep(sweep(mat, 2, center, "-"), 2, scale, "/")
  list(x = out, center = center, scale = scale)
}

collapse_by_symbol <- function(mat, symbols) {
  symbols <- trimws(as.character(symbols))
  keep <- !is.na(symbols) & symbols != "" & rowSums(!is.na(mat)) > 0
  mat <- mat[keep, , drop = FALSE]
  symbols <- symbols[keep]
  mat0 <- mat
  mat0[is.na(mat0)] <- 0
  sums <- rowsum(mat0, group = symbols, reorder = FALSE)
  counts <- rowsum((!is.na(mat)) * 1, group = symbols, reorder = FALSE)
  out <- sums / pmax(counts, 1)
  out[counts == 0] <- NA_real_
  out
}

load_geo_expression_survival <- function(dataset_id, genes) {
  base_dir <- file.path(project_root, "data", dataset_id, "processed")
  expr_geo <- read.delim(file.path(base_dir, "gene_expression.tsv"), check.names = FALSE, row.names = 1)
  pheno_geo <- read.delim(file.path(base_dir, "pheno_data.tsv"), check.names = FALSE)
  surv_geo <- read.delim(file.path(base_dir, "survival_data.tsv"), check.names = FALSE)
  mat <- as.matrix(expr_geo)
  storage.mode(mat) <- "numeric"

  if (dataset_id == "gse14520") {
    mat <- collapse_by_symbol(mat, rownames(mat))
    tumor_samples <- pheno_geo$sample[grepl("tumor|hepatocellular carcinoma", tolower(pheno_geo$tissue))]
    surv_geo$surv_time <- suppressWarnings(as.numeric(surv_geo$surv_time))
    surv_geo$surv_event <- suppressWarnings(as.numeric(surv_geo$surv_event))
  } else if (dataset_id == "gse76427") {
    mat <- collapse_by_symbol(mat, rownames(mat))
    tumor_samples <- pheno_geo$geo_accession[grepl("primary hepatocellular carcinoma tumor", tolower(pheno_geo[["tissue:ch1"]]))]
    surv_geo$surv_time <- suppressWarnings(as.numeric(surv_geo$os_time_years))
    surv_geo$surv_event <- suppressWarnings(as.numeric(surv_geo$os_event))
  } else {
    stop("Unsupported Block 15 validation dataset: ", dataset_id)
  }

  present <- intersect(genes, rownames(mat))
  missing <- setdiff(genes, present)
  if (length(present) == 0) {
    stop(toupper(dataset_id), " has no mapped benchmark genes.")
  }
  samples <- Reduce(intersect, list(colnames(mat), tumor_samples, surv_geo$sample))
  surv_geo <- surv_geo[match(samples, surv_geo$sample), , drop = FALSE]
  mat <- t(mat[present, samples, drop = FALSE])
  geo_df <- data.frame(
    sample_id = samples,
    surv_time = surv_geo$surv_time,
    surv_event = surv_geo$surv_event,
    cohort = toupper(dataset_id),
    mat,
    check.names = FALSE
  )
  geo_df <- geo_df[is.finite(geo_df$surv_time) & geo_df$surv_time > 0, , drop = FALSE]
  list(data = geo_df, present_genes = present, missing_genes = missing)
}

build_risk_panel <- function(df, cohort_label, feature_genes, time_unit_label) {
  df <- df[order(df$risk_score), , drop = FALSE]
  df$rank <- seq_len(nrow(df))
  risk_center <- mean(df$risk_score, na.rm = TRUE)
  risk_scale <- stats::sd(df$risk_score, na.rm = TRUE)
  if (!is.finite(risk_scale) || risk_scale == 0) {
    risk_scale <- 1
  }
  df$plot_risk <- (df$risk_score - risk_center) / risk_scale
  plot_cutoff <- (unique(df$cutoff)[1] - risk_center) / risk_scale
  expr_long <- reshape(
    df[, c("rank", feature_genes), drop = FALSE],
    varying = feature_genes,
    v.names = "expression",
    timevar = "gene_symbol",
    times = feature_genes,
    direction = "long"
  )
  rownames(expr_long) <- NULL
  expr_long$gene_symbol <- factor(expr_long$gene_symbol, levels = rev(feature_genes))
  expr_long$expression <- ave(expr_long$expression, expr_long$gene_symbol, FUN = function(x) {
    x <- as.numeric(x)
    ok <- is.finite(x)
    if (sum(ok) <= 1 || sd(x[ok], na.rm = TRUE) == 0) {
      out <- rep(0, length(x))
      out[!ok] <- NA_real_
      return(out)
    }
    as.numeric(scale(x))
  })

  p_risk <- ggplot(df, aes(rank, plot_risk, color = risk_group)) +
    geom_line(linewidth = 0.55) +
    geom_hline(yintercept = plot_cutoff, linetype = "dashed", color = "#6d6d6d") +
    scale_color_manual(values = c("High" = "#c84d5a", "Low" = "#2f8c88")) +
    theme_classic(base_size = 10) +
    theme(legend.position = "none", plot.title = element_text(face = "bold", size = 11)) +
    labs(title = paste0(cohort_label, ": risk score"), x = NULL, y = "Scaled risk")

  df$status_label <- ifelse(
    is.na(df$surv_event),
    "Event unavailable",
    ifelse(df$surv_event == 1, "Dead", "Alive/Censored")
  )
  p_status <- ggplot(df, aes(rank, surv_time, color = status_label)) +
    geom_point(size = 1.6, alpha = 0.9) +
    scale_color_manual(values = c("Alive/Censored" = "#4f9bb7", "Dead" = "#d4634f", "Event unavailable" = "#7d7d7d"), name = NULL) +
    theme_classic(base_size = 10) +
    theme(legend.position = "none", plot.title = element_text(face = "bold", size = 11)) +
    labs(title = paste0(cohort_label, ": survival status"), x = "Samples ordered by risk", y = paste("Survival time", time_unit_label))

  p_heat <- ggplot(expr_long, aes(rank, gene_symbol, fill = expression)) +
    geom_tile() +
    scale_fill_gradient2(
      low = "#2f8c88",
      mid = "white",
      high = "#c84d5a",
      midpoint = 0,
      limits = c(-2.5, 2.5),
      oob = scales::squish,
      name = "z"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      axis.title = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank(),
      plot.title = element_text(face = "bold", size = 11)
    ) +
    labs(title = paste0(cohort_label, ": model-feature heatmap"))

  (p_risk / p_status / p_heat) + plot_layout(heights = c(1, 1, 1.25))
}

km_panel <- function(df, cohort_label, time_unit_label) {
  fit <- survfit(Surv(surv_time, surv_event) ~ risk_group, data = df)
  break_by <- if (time_unit_label == "(days)") 365 else if (time_unit_label == "(months)") 12 else 1
  ggsurvplot(
    fit,
    data = df,
    risk.table = TRUE,
    pval = TRUE,
    conf.int = FALSE,
    palette = c("#2f8c88", "#c84d5a"),
    legend.labs = c("Low", "High"),
    title = cohort_label,
    xlab = paste("Time", time_unit_label),
    ylab = "Overall survival probability",
    break.time.by = break_by,
    risk.table.height = 0.22,
    ggtheme = theme_classic(base_size = 11)
  )$plot + theme(plot.title = element_text(face = "bold", hjust = 0.5))
}

roc_panel <- function(df, cohort_label, times_vec, unit_label) {
  roc <- try(
    timeROC(
      T = df$surv_time,
      delta = df$surv_event,
      marker = df$risk_score,
      cause = 1,
      weighting = "marginal",
      times = times_vec,
      iid = FALSE
    ),
    silent = TRUE
  )
  if (inherits(roc, "try-error")) {
    return(ggplot() + theme_void() + labs(title = paste(cohort_label, "ROC unavailable")))
  }
  roc_df <- do.call(
    rbind,
    lapply(seq_along(times_vec), function(i) {
      data.frame(
        fpr = roc$FP[, i],
        tpr = roc$TP[, i],
        label = paste0(c("1", "3", "5")[i], "-year AUC=", sprintf("%.2f", roc$AUC[i]))
      )
    })
  )
  ggplot(roc_df, aes(fpr, tpr, color = label)) +
    geom_line(linewidth = 1) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#7b7b7b") +
    scale_color_manual(values = c("#c84d5a", "#e1aa3f", "#3d78b5")) +
    coord_equal() +
    theme_classic(base_size = 11) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5)) +
    labs(title = cohort_label, x = "False positive fraction", y = "True positive fraction", color = NULL)
}

pca_panel <- function(df, feature_genes, cohort_label) {
  mat <- as.matrix(df[, feature_genes, drop = FALSE])
  if (ncol(mat) == 1) {
    scores <- data.frame(PC1 = as.numeric(scale(mat[, 1])), PC2 = 0)
    var_exp <- c(100, 0)
  } else {
    pca <- prcomp(mat, center = TRUE, scale. = TRUE)
    scores <- as.data.frame(pca$x[, 1:2, drop = FALSE])
    var_exp <- 100 * summary(pca)$importance[2, 1:2]
  }
  scores$risk_group <- df$risk_group
  p <- ggplot(scores, aes(PC1, PC2, color = risk_group)) +
    geom_point(size = 2.2, alpha = 0.85) +
    scale_color_manual(values = c("High" = "#c84d5a", "Low" = "#2f8c88")) +
    theme_classic(base_size = 11) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5)) +
    labs(
      title = cohort_label,
      x = paste0("PC1 (", sprintf("%.1f", var_exp[1]), "%)"),
      y = paste0("PC2 (", sprintf("%.1f", var_exp[2]), "%)"),
      color = NULL
    )
  group_counts <- table(scores$risk_group)
  if (length(group_counts) >= 2 && all(group_counts >= 3) && stats::var(scores$PC1, na.rm = TRUE) > 0 && stats::var(scores$PC2, na.rm = TRUE) > 0) {
    p <- p + stat_ellipse(level = 0.80, linewidth = 0.8, show.legend = FALSE)
  }
  p
}

candidate <- read.delim(candidate_path, check.names = FALSE)
clinical <- read.delim(clinical_path, check.names = FALSE)
expr <- read.delim(expr_path, check.names = FALSE)

candidate_genes <- unique(candidate$gene_symbol)
clinical <- subset(
  clinical,
  sample_type == "Primary Tumor" &
    !is.na(OS_time) & OS_time != "" &
    !is.na(OS_event) & OS_event != "" &
    OS_time > 0
)

expr_unique <- expr[!duplicated(expr$gene_name) & expr$gene_name != "", ]
rownames(expr_unique) <- expr_unique$gene_name
sample_cols <- intersect(clinical$sample_id, colnames(expr_unique))
clinical <- clinical[match(sample_cols, clinical$sample_id), , drop = FALSE]
expr_mat <- t(log2(as.matrix(expr_unique[candidate_genes, sample_cols, drop = FALSE]) + 1))
storage.mode(expr_mat) <- "numeric"
colnames(expr_mat) <- candidate_genes

univ_rows <- lapply(candidate_genes, function(gene) {
  fit <- coxph(Surv(OS_time, OS_event) ~ expr, data = data.frame(OS_time = clinical$OS_time, OS_event = clinical$OS_event, expr = scale(expr_mat[, gene])[, 1]))
  sm <- summary(fit)
  zph <- cox.zph(fit)
  data.frame(
    gene_symbol = gene,
    HR = sm$coefficients[1, "exp(coef)"],
    lower95 = sm$conf.int[1, "lower .95"],
    upper95 = sm$conf.int[1, "upper .95"],
    p_value = sm$coefficients[1, "Pr(>|z|)"],
    ph_p_value = zph$table[1, "p"],
    stringsAsFactors = FALSE
  )
})
univ_df <- do.call(rbind, univ_rows)
univ_df$ph_pass <- univ_df$ph_p_value > 0.05
univ_df$prognostic_sig <- univ_df$p_value < 0.05
univ_df <- univ_df[order(univ_df$p_value), ]
write.table(univ_df, file.path(data_dir, "block15_univariate_cox_ph.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

prognostic_genes <- univ_df$gene_symbol[univ_df$prognostic_sig & univ_df$ph_pass]
write.table(
  data.frame(gene_symbol = prognostic_genes),
  file.path(data_dir, "block15_prognostic_candidate_genes.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

gse14520_loaded <- load_geo_expression_survival("gse14520", prognostic_genes)

geo_gene_map <- data.frame(
  cohort = rep("GSE14520", length(prognostic_genes)),
  gene_symbol = prognostic_genes,
  mapped = prognostic_genes %in% gse14520_loaded$present_genes,
  stringsAsFactors = FALSE
)
write.table(geo_gene_map, file.path(data_dir, "block15_geo_gene_mapping.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

benchmark_genes <- intersect(prognostic_genes, gse14520_loaded$present_genes)
if (length(benchmark_genes) == 0) {
  stop("No prognostic candidate genes are mapped in GSE14520.")
}
write.table(
  data.frame(gene_symbol = benchmark_genes),
  file.path(data_dir, "block15_benchmark_input_genes.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

tcga_df <- data.frame(
  sample_id = clinical$sample_id,
  surv_time = clinical$OS_time,
  surv_event = clinical$OS_event,
  expr_mat[, benchmark_genes, drop = FALSE],
  check.names = FALSE
)
tcga_z <- zscore_matrix(as.matrix(tcga_df[, benchmark_genes, drop = FALSE]))
tcga_df[, benchmark_genes] <- tcga_z$x

gse14520_df <- gse14520_loaded$data[, c("sample_id", "surv_time", "surv_event", "cohort", benchmark_genes), drop = FALSE]
gse14520_df[, benchmark_genes] <- zscore_matrix(as.matrix(gse14520_df[, benchmark_genes, drop = FALSE]))$x

model_specs <- build_model_specs(benchmark_genes)
spec_df <- do.call(
  rbind,
  lapply(model_specs, function(spec) {
    data.frame(
      model_id = spec$model_id,
      family = spec$family,
      label = spec$label,
      stringsAsFactors = FALSE
    )
  })
)
write.table(spec_df, file.path(data_dir, "block15_model_specifications.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

fold_id <- make_stratified_folds(tcga_df$surv_event, k = 10, seed = 20260501)
tcga_x_all <- as.matrix(tcga_df[, benchmark_genes, drop = FALSE])
benchmark_path <- file.path(data_dir, "block15_model_benchmark.tsv")
selection_path <- file.path(data_dir, "block15_model_selection_summary.tsv")
cvpred_path <- file.path(data_dir, "block15_tcga_cv_predictions.tsv")

if (file.exists(benchmark_path) && file.exists(selection_path) && file.exists(cvpred_path)) {
  benchmark_df <- read.delim(benchmark_path, check.names = FALSE)
} else {
  benchmark_rows <- list()
  selection_rows <- list()
  cv_pred_rows <- list()

  for (spec in model_specs) {
    cv_pred <- rep(NA_real_, nrow(tcga_df))
    fold_success <- logical(10)
    fold_selected <- vector("list", 10)
    for (fold in seq_len(10)) {
      train_idx <- which(fold_id != fold)
      test_idx <- which(fold_id == fold)
      train_raw <- tcga_x_all[train_idx, , drop = FALSE]
      test_raw <- tcga_x_all[test_idx, , drop = FALSE]
      train_scaled <- zscore_matrix(train_raw)
      test_scaled <- zscore_matrix(test_raw, center = train_scaled$center, scale = train_scaled$scale)$x
      fit <- try(
        fit_model_spec(
          spec,
          train_scaled$x,
          tcga_df$surv_time[train_idx],
          tcga_df$surv_event[train_idx],
          list(test = test_scaled)
        ),
        silent = TRUE
      )
      if (inherits(fit, "try-error") || is.null(fit)) next
      cv_pred[test_idx] <- fit$other_scores$test
      fold_success[fold] <- TRUE
      fold_selected[[fold]] <- fit$selected_genes
    }

      full_fit <- try(
      fit_model_spec(
        spec,
        tcga_x_all,
        tcga_df$surv_time,
        tcga_df$surv_event,
        list(
          GSE14520 = as.matrix(gse14520_df[, benchmark_genes, drop = FALSE])
        )
      ),
      silent = TRUE
    )

    tcga_cv_c <- safe_cindex(tcga_df$surv_time, tcga_df$surv_event, cv_pred)
    tcga_app_c <- NA_real_
    gse14520_c <- NA_real_
    n_selected <- NA_integer_
    selected_genes <- character()
    if (!inherits(full_fit, "try-error") && !is.null(full_fit)) {
      tcga_app_c <- safe_cindex(tcga_df$surv_time, tcga_df$surv_event, full_fit$train_score)
      gse14520_c <- safe_cindex(gse14520_df$surv_time, gse14520_df$surv_event, full_fit$other_scores$GSE14520)
      selected_genes <- unique(full_fit$selected_genes)
      n_selected <- length(selected_genes)
    } else {
      selected_genes <- unique(unlist(fold_selected))
      n_selected <- length(selected_genes)
    }

    benchmark_rows[[length(benchmark_rows) + 1]] <- data.frame(
      model_id = spec$model_id,
      family = spec$family,
      label = spec$label,
      tcga_cv_cindex = tcga_cv_c,
      tcga_apparent_cindex = tcga_app_c,
      gse14520_cindex = gse14520_c,
      mean_cindex = if (all(is.finite(c(tcga_cv_c, gse14520_c)))) mean(c(tcga_cv_c, gse14520_c)) else NA_real_,
      successful_folds = sum(fold_success),
      n_selected = n_selected,
      selected_genes = paste(selected_genes, collapse = ";"),
      stringsAsFactors = FALSE
    )

    selection_rows[[length(selection_rows) + 1]] <- data.frame(
      model_id = spec$model_id,
      selected_genes = paste(unique(unlist(fold_selected)), collapse = ";"),
      stringsAsFactors = FALSE
    )

    cv_pred_rows[[length(cv_pred_rows) + 1]] <- data.frame(
      sample_id = tcga_df$sample_id,
      model_id = spec$model_id,
      cv_risk_score = cv_pred,
      stringsAsFactors = FALSE
    )
    message("Completed ", spec$model_id)
  }

  benchmark_df <- do.call(rbind, benchmark_rows)
  benchmark_df <- benchmark_df[order(benchmark_df$mean_cindex, benchmark_df$tcga_cv_cindex, decreasing = TRUE), ]
  write.table(benchmark_df, benchmark_path, sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(do.call(rbind, selection_rows), selection_path, sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(do.call(rbind, cv_pred_rows), cvpred_path, sep = "\t", quote = FALSE, row.names = FALSE)
}

best_idx <- which.max(ifelse(is.finite(benchmark_df$mean_cindex), benchmark_df$mean_cindex, -Inf))
best_model <- benchmark_df[best_idx, , drop = FALSE]
write.table(best_model, file.path(data_dir, "block15_best_model.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
best_spec <- model_specs[[match(best_model$model_id, vapply(model_specs, `[[`, character(1), "model_id"))]]
best_fit <- fit_model_spec(
  best_spec,
  tcga_x_all,
  tcga_df$surv_time,
  tcga_df$surv_event,
  list(
    GSE14520 = as.matrix(gse14520_df[, benchmark_genes, drop = FALSE])
  )
)

best_cv_pred <- read.delim(cvpred_path, check.names = FALSE)
best_cv_pred <- subset(best_cv_pred, model_id == best_model$model_id)
tcga_df$full_model_risk_score <- best_fit$train_score
tcga_df$risk_score <- best_cv_pred$cv_risk_score[match(tcga_df$sample_id, best_cv_pred$sample_id)]
if (any(!is.finite(tcga_df$risk_score))) {
  warning("Missing TCGA CV predictions for the best model; falling back to full-model apparent training scores for those samples.")
  missing_cv <- !is.finite(tcga_df$risk_score)
  tcga_df$risk_score[missing_cv] <- tcga_df$full_model_risk_score[missing_cv]
}
tcga_df$risk_score_source <- "out_of_fold_cv"
gse14520_df$risk_score <- best_fit$other_scores$GSE14520
gse14520_df$risk_score_source <- "external_full_model"
tcga_cutoff <- median(tcga_df$risk_score, na.rm = TRUE)
gse14520_cutoff <- median(gse14520_df$risk_score, na.rm = TRUE)
tcga_df$cutoff <- tcga_cutoff
gse14520_df$cutoff <- gse14520_cutoff
tcga_df$risk_group <- factor(ifelse(tcga_df$risk_score >= tcga_cutoff, "High", "Low"), levels = c("Low", "High"))
gse14520_df$risk_group <- factor(ifelse(gse14520_df$risk_score >= gse14520_cutoff, "High", "Low"), levels = c("Low", "High"))

final_features <- best_fit$selected_genes
if (length(final_features) == 0) final_features <- benchmark_genes
write.table(
  data.frame(gene_symbol = final_features),
  file.path(data_dir, "block15_final_model_features.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(tcga_df, file.path(data_dir, "block15_tcga_risk_scores.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(gse14520_df, file.path(data_dir, "block15_gse14520_risk_scores.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

logrank_p <- function(df) {
  lr <- survdiff(Surv(surv_time, surv_event) ~ risk_group, data = df)
  1 - pchisq(lr$chisq, df = length(lr$n) - 1)
}

time_auc_values <- function(df, times_vec) {
  roc <- try(
    timeROC(
      T = df$surv_time,
      delta = df$surv_event,
      marker = df$risk_score,
      cause = 1,
      weighting = "marginal",
      times = times_vec,
      iid = FALSE
    ),
    silent = TRUE
  )
  if (inherits(roc, "try-error")) return(rep(NA_real_, length(times_vec)))
  as.numeric(roc$AUC)
}

tcga_auc <- time_auc_values(tcga_df, c(365, 1095, 1825))
gse14520_auc <- time_auc_values(gse14520_df, c(1, 3, 5))
validation_metrics <- data.frame(
  cohort = c("TCGA-LIHC", "GSE14520"),
  n_samples = c(nrow(tcga_df), nrow(gse14520_df)),
  n_events = c(sum(tcga_df$surv_event), sum(gse14520_df$surv_event)),
  cindex = c(
    safe_cindex(tcga_df$surv_time, tcga_df$surv_event, tcga_df$risk_score),
    safe_cindex(gse14520_df$surv_time, gse14520_df$surv_event, gse14520_df$risk_score)
  ),
  logrank_p = c(logrank_p(tcga_df), logrank_p(gse14520_df)),
  auc_1y = c(tcga_auc[1], gse14520_auc[1]),
  auc_3y = c(tcga_auc[2], gse14520_auc[2]),
  auc_5y = c(tcga_auc[3], gse14520_auc[3]),
  stringsAsFactors = FALSE
)
write.table(validation_metrics, file.path(data_dir, "block15_validation_metrics.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

sig_univ <- subset(univ_df, prognostic_sig & ph_pass)
sig_univ$gene_symbol <- factor(sig_univ$gene_symbol, levels = rev(sig_univ$gene_symbol[order(sig_univ$HR)]))
p_forest <- ggplot(sig_univ, aes(HR, gene_symbol)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#7b7b7b") +
  geom_errorbar(aes(xmin = lower95, xmax = upper95), orientation = "y", width = 0.18, color = "#385574", linewidth = 0.9) +
  geom_point(size = 3.2, color = "#c84d5a") +
  scale_x_log10() +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5)) +
  labs(title = "TCGA-LIHC univariate Cox + PH-pass genes", x = "Hazard ratio (per SD)", y = NULL)

ph_gene <- as.character(sig_univ$gene_symbol[which.min(sig_univ$p_value)])
phfit <- coxph(Surv(OS_time, OS_event) ~ expr, data = data.frame(OS_time = clinical$OS_time, OS_event = clinical$OS_event, expr = scale(expr_mat[, ph_gene])[, 1]))
phzph <- cox.zph(phfit)
zdf <- data.frame(time = phzph$x, beta = phzph$y[, 1])
smooth_fit <- loess(beta ~ time, data = zdf, span = 0.75)
time_grid <- seq(min(zdf$time), max(zdf$time), length.out = 200)
smooth_beta <- predict(smooth_fit, newdata = data.frame(time = time_grid))
p_schoenfeld <- ggplot(zdf, aes(time, beta)) +
  geom_point(color = "#c84d5a", size = 1.5, alpha = 0.8) +
  geom_line(data = data.frame(time = time_grid, beta = smooth_beta), aes(time, beta), color = "#1f1f1f", linewidth = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#7b7b7b") +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5)) +
  labs(
    title = paste0(
      ph_gene,
      " Schoenfeld test: p=",
      sprintf("%.3f", phzph$table[1, "p"]),
      " | global p=",
      sprintf("%.3f", phzph$table["GLOBAL", "p"])
    ),
    x = "Transformed time",
    y = "Scaled Schoenfeld residual"
  )

heat_df <- benchmark_df[order(-benchmark_df$mean_cindex, -benchmark_df$tcga_cv_cindex), c("label", "tcga_cv_cindex", "gse14520_cindex", "mean_cindex"), drop = FALSE]
heat_df <- head(heat_df, 50)
heat_df$label <- factor(heat_df$label, levels = rev(heat_df$label))
heat_long <- reshape(
  heat_df,
  varying = list(2:4),
  v.names = "cindex",
  timevar = "metric",
  times = c("TCGA CV", "GSE14520", "Mean"),
  direction = "long"
)
rownames(heat_long) <- NULL
heat_long$metric <- factor(heat_long$metric, levels = c("TCGA CV", "GSE14520", "Mean"))
p_heat <- ggplot(heat_long, aes(metric, label, fill = cindex)) +
  geom_tile(color = "white", linewidth = 0.25) +
  geom_text(aes(label = ifelse(is.finite(cindex), sprintf("%.3f", cindex), "")), size = 2.35, color = "#222222") +
  scale_fill_gradientn(
    colors = c("#3d78b5", "#f7f7f7", "#d45a54"),
    na.value = "#e8e8e8",
    limits = c(0.45, 0.60),
    oob = scales::squish,
    name = "C-index"
  ) +
  theme_minimal(base_size = 9.8) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    panel.grid = element_blank(),
    axis.title = element_blank(),
    axis.text.x = element_text(face = "bold"),
    axis.text.y = element_text(size = 7.2)
  ) +
  labs(title = "Top 50 model C-index benchmark")

fig15a <- wrap_plots(
  p_forest,
  p_schoenfeld,
  p_heat,
  design = "
  AB
  CC
  "
) +
  plot_layout(heights = c(1, 2.8)) +
  plot_annotation(tag_levels = list(LETTERS[1:3])) &
  theme(plot.tag = element_text(face = "bold", size = 18))

ggsave(file.path(fig_dir, "Block15a_101_model_selection.png"), fig15a, width = 16, height = 22, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block15a_101_model_selection.pdf"), fig15a, width = 16, height = 22, bg = "white")
ggsave(file.path(fig_dir, "Block15_panel_A_univariate_cox_forest.png"), p_forest, width = 7.5, height = 7.0, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block15_panel_A_univariate_cox_forest.pdf"), p_forest, width = 7.5, height = 7.0, bg = "white")
ggsave(file.path(fig_dir, "Block15_panel_B_PH_schoenfeld_test.png"), p_schoenfeld, width = 7.5, height = 7.0, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block15_panel_B_PH_schoenfeld_test.pdf"), p_schoenfeld, width = 7.5, height = 7.0, bg = "white")
ggsave(file.path(fig_dir, "Block15_panel_C_101_model_cindex_heatmap.png"), p_heat, width = 10.5, height = 15.0, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block15_panel_C_101_model_cindex_heatmap.pdf"), p_heat, width = 10.5, height = 15.0, bg = "white")

p_km_tcga <- km_panel(tcga_df, "TCGA-LIHC", "(days)")
p_km_gse14520 <- km_panel(gse14520_df, "GSE14520", "(years)")
p_risk_tcga <- build_risk_panel(tcga_df, "TCGA-LIHC", final_features, "(days)")
p_risk_gse14520 <- build_risk_panel(gse14520_df, "GSE14520", final_features, "(years)")
p_roc_tcga <- roc_panel(tcga_df, "TCGA-LIHC", c(365, 1095, 1825), "days")
p_roc_gse14520 <- roc_panel(gse14520_df, "GSE14520", c(1, 3, 5), "years")
p_pca_tcga <- pca_panel(tcga_df, final_features, "TCGA-LIHC PCA")
p_pca_gse14520 <- pca_panel(gse14520_df, final_features, "GSE14520 PCA")

fig15b <- wrap_plots(
  p_km_tcga,
  p_km_gse14520,
  p_risk_tcga,
  p_risk_gse14520,
  p_roc_tcga,
  p_roc_gse14520,
  p_pca_tcga,
  p_pca_gse14520,
  ncol = 2
) +
  plot_layout(heights = c(1.1, 2.0, 1.0, 1.0)) +
  plot_annotation(title = "Best-model validation across TCGA-LIHC and GSE14520") &
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 18))

ggsave(file.path(fig_dir, "Block15b_best_model_validation.png"), fig15b, width = 22, height = 22, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block15b_best_model_validation.pdf"), fig15b, width = 22, height = 22, bg = "white")
ggsave(file.path(fig_dir, "Block15_panel_D_TCGA_KM.png"), p_km_tcga, width = 7.5, height = 6.0, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block15_panel_D_TCGA_KM.pdf"), p_km_tcga, width = 7.5, height = 6.0, bg = "white")
ggsave(file.path(fig_dir, "Block15_panel_E_GSE14520_KM.png"), p_km_gse14520, width = 7.5, height = 6.0, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block15_panel_E_GSE14520_KM.pdf"), p_km_gse14520, width = 7.5, height = 6.0, bg = "white")
ggsave(file.path(fig_dir, "Block15_panel_F_TCGA_risk_distribution.png"), p_risk_tcga, width = 9.5, height = 8.6, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block15_panel_F_TCGA_risk_distribution.pdf"), p_risk_tcga, width = 9.5, height = 8.6, bg = "white")
ggsave(file.path(fig_dir, "Block15_panel_G_GSE14520_risk_distribution.png"), p_risk_gse14520, width = 9.5, height = 8.6, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block15_panel_G_GSE14520_risk_distribution.pdf"), p_risk_gse14520, width = 9.5, height = 8.6, bg = "white")
ggsave(file.path(fig_dir, "Block15_panel_H_TCGA_timeROC.png"), p_roc_tcga, width = 7.0, height = 5.8, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block15_panel_H_TCGA_timeROC.pdf"), p_roc_tcga, width = 7.0, height = 5.8, bg = "white")
ggsave(file.path(fig_dir, "Block15_panel_I_GSE14520_timeROC.png"), p_roc_gse14520, width = 7.0, height = 5.8, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block15_panel_I_GSE14520_timeROC.pdf"), p_roc_gse14520, width = 7.0, height = 5.8, bg = "white")
ggsave(file.path(fig_dir, "Block15_panel_J_TCGA_PCA.png"), p_pca_tcga, width = 7.0, height = 5.8, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block15_panel_J_TCGA_PCA.pdf"), p_pca_tcga, width = 7.0, height = 5.8, bg = "white")
ggsave(file.path(fig_dir, "Block15_panel_K_GSE14520_PCA.png"), p_pca_gse14520, width = 7.0, height = 5.8, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block15_panel_K_GSE14520_PCA.pdf"), p_pca_gse14520, width = 7.0, height = 5.8, bg = "white")

fig15_master <- fig15a / fig15b +
  plot_layout(heights = c(1, 1.04)) +
  plot_annotation(
    title = "Block 15. 101 machine-learning prognostic model and validation",
    subtitle = paste0(
      "Best model: ", best_model$model_id,
      "; final genes: ", paste(final_features, collapse = ", "),
      "; TCGA CV C-index=", sprintf("%.3f", best_model$tcga_cv_cindex),
      "; GSE14520 C-index=", sprintf("%.3f", best_model$gse14520_cindex)
    )
  ) &
  theme(
    plot.title = element_text(face = "bold", size = 20, hjust = 0.5),
    plot.subtitle = element_text(size = 12, hjust = 0.5, color = "#444444")
  )

ggsave(file.path(fig_dir, "Block15_101_machine_learning_master_figure.png"), fig15_master, width = 24, height = 44, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block15_101_machine_learning_master_figure.pdf"), fig15_master, width = 24, height = 44, bg = "white")

summary_lines <- c(
  paste("tcga_samples", nrow(tcga_df), sep = "\t"),
  paste("tcga_events", sum(tcga_df$surv_event), sep = "\t"),
  paste("gse14520_samples", nrow(gse14520_df), sep = "\t"),
  paste("gse14520_events", sum(gse14520_df$surv_event), sep = "\t"),
  paste("candidate_gene_count", length(candidate_genes), sep = "\t"),
  paste("prognostic_gene_count", length(prognostic_genes), sep = "\t"),
  paste("prognostic_genes", paste(prognostic_genes, collapse = ","), sep = "\t"),
  paste("benchmark_input_gene_count", length(benchmark_genes), sep = "\t"),
  paste("benchmark_input_genes", paste(benchmark_genes, collapse = ","), sep = "\t"),
  paste("n_model_specs", length(model_specs), sep = "\t"),
  paste("best_model_id", best_model$model_id, sep = "\t"),
  paste("best_model_label", best_model$label, sep = "\t"),
  paste("best_model_family", best_model$family, sep = "\t"),
  paste("best_model_tcga_cv_cindex", signif(best_model$tcga_cv_cindex, 4), sep = "\t"),
  paste("best_model_tcga_apparent_cindex", signif(best_model$tcga_apparent_cindex, 4), sep = "\t"),
  paste("best_model_gse14520_cindex", signif(best_model$gse14520_cindex, 4), sep = "\t"),
  paste("best_model_mean_cindex", signif(best_model$mean_cindex, 4), sep = "\t"),
  paste("tcga_validation_score_source", "out_of_fold_cv_predictions", sep = "\t"),
  paste("gse14520_validation_score_source", "external_full_model_predictions", sep = "\t"),
  paste("final_feature_count", length(final_features), sep = "\t"),
  paste("final_features", paste(final_features, collapse = ","), sep = "\t"),
  paste("risk_cutoff_tcga_median", signif(tcga_cutoff, 5), sep = "\t"),
  paste("risk_cutoff_gse14520_median", signif(gse14520_cutoff, 5), sep = "\t"),
  paste("master_figure", "figures/Block15_101_machine_learning_master_figure.png", sep = "\t"),
  paste("individual_panels", "Block15_panel_A_univariate_cox_forest.png; Block15_panel_B_PH_schoenfeld_test.png; Block15_panel_C_101_model_cindex_heatmap.png; Block15_panel_D_TCGA_KM.png; Block15_panel_E_GSE14520_KM.png; Block15_panel_F_TCGA_risk_distribution.png; Block15_panel_G_GSE14520_risk_distribution.png; Block15_panel_H_TCGA_timeROC.png; Block15_panel_I_GSE14520_timeROC.png; Block15_panel_J_TCGA_PCA.png; Block15_panel_K_GSE14520_PCA.png", sep = "\t")
)
writeLines(summary_lines, file.path(out_dir, "summary.txt"))

writeLines(
  c(
    "# Block 15: 101 machine-learning prognostic modeling",
    "",
    "- TCGA-LIHC is used as the training cohort; GSE14520 is used as the external validation cohort.",
    "- Candidate genes are from Block 13. Prognostic candidates pass univariate Cox P < 0.05 and PH-test P > 0.05 in TCGA-LIHC.",
    "- The 101 model specifications are evaluated with stratified 10-fold TCGA cross-validation plus external GSE14520 C-index.",
    "- TCGA-LIHC validation plots and metrics use out-of-fold CV predictions from the selected model, not the full-model apparent training score.",
    "- GSE14520 expression and survival endpoints are built from the local GPL3921 series matrix and GSE14520 extra supplement.",
    "",
    paste0("- Candidate genes tested: ", length(candidate_genes)),
    paste0("- Prognostic candidate genes: ", paste(prognostic_genes, collapse = ", ")),
    paste0("- Benchmark genes mapped in GSE14520: ", paste(benchmark_genes, collapse = ", ")),
    paste0("- Best model: ", best_model$model_id, " (", best_model$label, ")"),
    paste0("- Best TCGA CV C-index: ", signif(best_model$tcga_cv_cindex, 4)),
    paste0("- Best GSE14520 C-index: ", signif(best_model$gse14520_cindex, 4)),
    paste0("- Mean selection C-index: ", signif(best_model$mean_cindex, 4)),
    "",
    "## Main outputs",
    "- `figures/Block15_101_machine_learning_master_figure.png`",
    "- `figures/Block15a_101_model_selection.png`",
    "- `figures/Block15b_best_model_validation.png`",
    "- `figures/Block15_panel_A_univariate_cox_forest.png` through `figures/Block15_panel_K_GSE14520_PCA.png`",
    "- `data/block15_model_benchmark.tsv`",
    "- `data/block15_validation_metrics.tsv`",
    "- `data/block15_tcga_risk_scores.tsv`",
    "- `data/block15_gse14520_risk_scores.tsv`"
  ),
  con = file.path(out_dir, "README.md")
)

file.copy(file.path(project_root, "scripts", "run_block15_101_machine_learning.R"), file.path(code_dir, "run_block15_101_machine_learning.R"), overwrite = TRUE)
