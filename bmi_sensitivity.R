suppressPackageStartupMessages({
  library(dplyr)
  library(PMA)
})

# BMI sensitivity: remove BMI from behavioural candidates and adjust the
# brain block for BMI. Behavioural adjustment remains age and site.
# The same file also estimates group differences in the fixed primary brain
# scores, with and without BMI. These regressions do not refit sCCA.

code_dir <- normalizePath(Sys.getenv("SCCA_CODE_DIR", "."), mustWork = TRUE)
work_dir <- file.path(code_dir, "outputs", "primary")
output_dir <- file.path(
  work_dir,
  "bmi_brain_only_adjusted"
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

primary_script <- file.path(code_dir, "scripts", "primary_scca.R")
primary_lines <- readLines(primary_script, warn = FALSE)
execution_line <- grep("^summaries <- bind_rows", primary_lines)[1]
if (!is.finite(execution_line)) stop("Could not locate the primary execution block")
eval(parse(text = primary_lines[seq_len(execution_line - 1L)]), envir = environment())

dat_all$bmi_covariate <- suppressWarnings(as.numeric(dat_all$health_BMI))
if (any(!is.finite(dat_all$bmi_covariate))) {
  stop("BMI is incomplete or non-numeric in the analysis data")
}

families_beh_bmi <- lapply(
  families_beh,
  setdiff,
  y = "health_BMI"
)

safe_p_bmi <- function(y, group, age, site, bmi, tiv = NULL) {
  y <- suppressWarnings(as.numeric(y))
  if (sum(is.finite(y)) < 15 || sd(y, na.rm = TRUE) < 1e-10) return(NA_real_)
  d <- data.frame(
    y = y,
    group = group,
    age = age,
    site = factor(site),
    bmi = bmi
  )
  if (!is.null(tiv)) d$tiv <- tiv
  form <- if (is.null(tiv)) {
    y ~ group + age + site + bmi
  } else {
    y ~ group + age + site + tiv + bmi
  }
  fit <- try(lm(form, data = d), silent = TRUE)
  if (inherits(fit, "try-error")) return(NA_real_)
  tab <- coef(summary(fit))
  idx <- grep("^group", rownames(tab))
  if (!length(idx)) NA_real_ else tab[idx[1], 4]
}

select_features_bmi <- function(train, model) {
  selected_beh <- character()
  for (fam in names(families_beh_bmi)) {
    vars <- families_beh_bmi[[fam]]
    p <- vapply(vars, function(v) {
      safe_p(
        train[[v]], train$group, train$age, train$site
      )
    }, numeric(1))
    padj <- p.adjust(p, method = "bonferroni")
    selected_beh <- c(
      selected_beh,
      vars[is.finite(padj) & padj < 0.05]
    )
  }

  selected_brain <- character()
  for (fam in names(families_brain)) {
    vars <- families_brain[[fam]]
    p <- vapply(vars, function(v) {
      safe_p_bmi(
        train[[v]], train$group, train$age, train$site,
        train$bmi_covariate, train$TIV
      )
    }, numeric(1))
    if (model == "recovery") {
      padj <- p.adjust(p, method = "BH")
      selected_brain <- c(
        selected_brain,
        vars[is.finite(padj) & padj < 0.05]
      )
    } else {
      selected_brain <- c(
        selected_brain,
        vars[is.finite(p) & p < 0.05]
      )
    }
  }

  list(beh = unique(selected_beh), brain = unique(selected_brain))
}

run_model_bmi <- function(data, model, fold_matrix, seed) {
  repeats <- ncol(fold_matrix)
  n <- nrow(data)
  pred_beh <- matrix(NA_real_, n, repeats)
  pred_brain <- matrix(NA_real_, n, repeats)
  repeat_r <- rep(NA_real_, repeats)
  fold_rows <- list()
  weight_rows <- list()
  failure_rows <- list()

  for (rep in seq_len(repeats)) {
    folds <- fold_matrix[, rep]
    for (f in 1:5) {
      te_idx <- which(folds == f)
      tr_idx <- which(folds != f)
      train <- data[tr_idx, , drop = FALSE]
      test <- data[te_idx, , drop = FALSE]

      sel <- select_features_bmi(train, model)
      if (!length(sel$beh) || !length(sel$brain)) {
        failure_rows[[length(failure_rows) + 1L]] <- data.frame(
          model = model,
          repeat_id = rep,
          fold = f,
          reason = "No features survived BMI-adjusted screening",
          n_behaviour_screened = length(sel$beh),
          n_brain_screened = length(sel$brain)
        )
        next
      }

      bx <- residualise(
        train, test, sel$beh,
        c("age", "site")
      )
      bz <- residualise(
        train, test, sel$brain,
        c("age", "site", "TIV", "bmi_covariate")
      )
      if (!ncol(bx$train) || !ncol(bz$train)) {
        failure_rows[[length(failure_rows) + 1L]] <- data.frame(
          model = model,
          repeat_id = rep,
          fold = f,
          reason = "No non-constant features remained after residualisation",
          n_behaviour_screened = ncol(bx$train),
          n_brain_screened = ncol(bz$train)
        )
        next
      }

      tune <- tune_penalties(
        bx$train,
        bz$train,
        train$group,
        seed = seed + rep * 100 + f
      )
      fit <- fit_cca(bx$train, bz$train, tune["px"], tune["pz"])
      if (
        inherits(fit, "try-error") ||
        is.null(fit$u) || is.null(fit$v)
      ) {
        failure_rows[[length(failure_rows) + 1L]] <- data.frame(
          model = model,
          repeat_id = rep,
          fold = f,
          reason = "PMA fit failed",
          n_behaviour_screened = ncol(bx$train),
          n_brain_screened = ncol(bz$train)
        )
        next
      }

      u <- drop(fit$u[, 1])
      v <- drop(fit$v[, 1])
      names(u) <- colnames(bx$train)
      names(v) <- colnames(bz$train)

      train_beh_score <- drop(bx$train %*% u)
      group_num <- as.numeric(train$group == levels(data$group)[2])
      orientation <- suppressWarnings(cor(train_beh_score, group_num))
      if (is.finite(orientation) && orientation < 0) {
        u <- -u
        v <- -v
      }

      pred_beh[te_idx, rep] <- drop(bx$test %*% u)
      pred_brain[te_idx, rep] <- drop(bz$test %*% v)
      fold_r <- suppressWarnings(cor(
        pred_beh[te_idx, rep],
        pred_brain[te_idx, rep]
      ))

      fold_rows[[length(fold_rows) + 1L]] <- data.frame(
        model = model,
        repeat_id = rep,
        fold = f,
        n_test = length(te_idx),
        n_behaviour_screened = length(sel$beh),
        n_brain_screened = length(sel$brain),
        penalty_behaviour = unname(tune["px"]),
        penalty_brain = unname(tune["pz"]),
        fold_r = fold_r
      )

      weight_rows[[length(weight_rows) + 1L]] <- rbind(
        data.frame(
          model = model,
          repeat_id = rep,
          fold = f,
          block = "Behaviour",
          variable = names(u),
          weight = as.numeric(u),
          nonzero = abs(u) > 1e-10
        ),
        data.frame(
          model = model,
          repeat_id = rep,
          fold = f,
          block = "Brain",
          variable = names(v),
          weight = as.numeric(v),
          nonzero = abs(v) > 1e-10
        )
      )
    }

    if (all(is.finite(pred_beh[, rep])) && all(is.finite(pred_brain[, rep]))) {
      repeat_r[rep] <- cor(pred_beh[, rep], pred_brain[, rep])
    }
  }

  complete <- all(is.finite(repeat_r))
  list(
    model = model,
    data = data,
    repeat_r = repeat_r,
    statistic = if (complete) mean(repeat_r) else NA_real_,
    pred_beh = pred_beh,
    pred_brain = pred_brain,
    fold_matrix = fold_matrix,
    folds = bind_rows(fold_rows),
    weights = bind_rows(weight_rows),
    failures = bind_rows(failure_rows),
    status = if (complete) "PASS" else "NOT_ESTIMABLE"
  )
}

brain_group_association <- function(
  result,
  adjustment,
  B = 10000,
  seed = 9702026
) {
  d <- result$data
  y <- scale(result$pred_brain)
  formula <- if (adjustment == "age_site_TIV") {
    ~ group + age + site + TIV
  } else if (adjustment == "age_site_TIV_BMI") {
    ~ group + age + site + TIV + bmi_covariate
  } else {
    stop("Unknown brain-score adjustment")
  }

  coefficient_once <- function(idx) {
    x <- model.matrix(formula, data = d[idx, , drop = FALSE])
    qrx <- qr(x)
    coef <- qr.coef(qrx, y[idx, , drop = FALSE])
    group_row <- grep("^group", rownames(coef))[1]
    if (!is.finite(group_row)) return(rep(NA_real_, ncol(y)))
    as.numeric(coef[group_row, ])
  }

  repeat_beta <- coefficient_once(seq_len(nrow(d)))
  set.seed(seed)
  strata <- interaction(d$group, d$site, drop = TRUE)
  members <- split(seq_len(nrow(d)), strata)
  bootstrap_stat <- numeric(B)
  for (b in seq_len(B)) {
    idx <- unlist(
      lapply(members, function(x) sample(x, length(x), replace = TRUE)),
      use.names = FALSE
    )
    bootstrap_stat[b] <- mean(coefficient_once(idx), na.rm = TRUE)
  }

  list(
    summary = data.frame(
      adjustment = adjustment,
      mean_standardised_group_beta = mean(repeat_beta),
      ci_low = unname(quantile(bootstrap_stat, 0.025, na.rm = TRUE)),
      ci_high = unname(quantile(bootstrap_stat, 0.975, na.rm = TRUE)),
      bootstrap_resamples = B
    ),
    repeats = data.frame(
      repeat_id = seq_along(repeat_beta),
      standardised_group_beta = repeat_beta
    ),
    bootstrap = data.frame(
      bootstrap = seq_len(B),
      statistic = bootstrap_stat
    )
  )
}

analyse_bmi_model <- function(model) {
  if (model == "recovery") {
    d <- dat_all |> filter(group %in% c("AN", "recAN"))
    d$group <- factor(d$group, levels = c("AN", "recAN"))
    model_seed <- 20260902
    permutation_seed <- 9102026
    bootstrap_seed <- 9202026
    score_seed <- 9702026
  } else {
    d <- dat_all |> filter(group %in% c("HC", "recAN"))
    d$group <- factor(d$group, levels = c("HC", "recAN"))
    model_seed <- 20261902
    permutation_seed <- 9102027
    bootstrap_seed <- 9202027
    score_seed <- 9702027
  }

  primary_result <- run_model(d, model, repeats = 10, seed = model_seed)
  reference <- read.csv(file.path(work_dir, "final_scca_model_summary.csv")) |>
    filter(model == .env$model)
  primary_difference <- primary_result$statistic - reference$r_cv
  if (abs(primary_difference) > 1e-10) {
    stop(sprintf("Primary %s model was not reproduced", model))
  }

  bmi_result <- run_model_bmi(
    d,
    model,
    fold_matrix = primary_result$fold_matrix,
    seed = model_seed
  )

  write.csv(
    data.frame(
      model = model,
      reference_r_cv = reference$r_cv,
      reproduced_r_cv = primary_result$statistic,
      difference = primary_difference,
      exact_outer_folds_reused = TRUE,
      status = if (abs(primary_difference) <= 1e-10) "PASS" else "FAIL"
    ),
    file.path(output_dir, paste0("bmi_brain_only_", model, "_reproduction_check.csv")),
    row.names = FALSE
  )
  write.csv(
    bmi_result$failures,
    file.path(output_dir, paste0("bmi_brain_only_", model, "_failures.csv")),
    row.names = FALSE
  )
  write.csv(
    bmi_result$folds,
    file.path(output_dir, paste0("bmi_brain_only_", model, "_folds.csv")),
    row.names = FALSE
  )
  if (nrow(bmi_result$weights)) {
    write.csv(
      summarise_features(bmi_result),
      file.path(output_dir, paste0("bmi_brain_only_", model, "_feature_summary.csv")),
      row.names = FALSE
    )
  }

  # Compare groups on the fixed primary brain scores, with and without BMI.
  primary_score_base <- brain_group_association(
    primary_result,
    "age_site_TIV",
    seed = score_seed
  )
  primary_score_bmi <- brain_group_association(
    primary_result,
    "age_site_TIV_BMI",
    seed = score_seed + 100
  )
  primary_brain_score_summary <- bind_rows(
    transform(primary_score_base$summary, score_source = "primary_scca"),
    transform(primary_score_bmi$summary, score_source = "primary_scca")
  ) |>
    select(score_source, everything()) |>
    mutate(model = .env$model, .before = 1)
  write.csv(
    primary_brain_score_summary,
    file.path(output_dir, paste0("bmi_brain_only_", model, "_brain_score_group_association.csv")),
    row.names = FALSE
  )

  if (bmi_result$status != "PASS") {
    return(data.frame(
      model = model,
      sample = reference$sample,
      n = nrow(d),
      primary_r_cv = reference$r_cv,
      brain_only_bmi_adjusted_r_cv = NA_real_,
      delta_r = NA_real_,
      ci_low = NA_real_,
      ci_high = NA_real_,
      permutation_p = NA_real_,
      status = bmi_result$status
    ))
  }

  permutation <- score_pair_permutation(
    bmi_result,
    B = 10000,
    seed = permutation_seed
  )
  bootstrap <- participant_bootstrap(
    bmi_result,
    B = 10000,
    seed = bootstrap_seed
  )
  ci <- quantile(bootstrap$statistic, c(0.025, 0.975), na.rm = TRUE)
  exceed <- sum(permutation$statistic >= bmi_result$statistic)

  repeat_comparison <- data.frame(
    model = model,
    repeat_id = seq_len(ncol(bmi_result$pred_brain)),
    primary_r = primary_result$repeat_r,
    bmi_adjusted_r = bmi_result$repeat_r,
    behaviour_score_similarity = vapply(seq_len(ncol(bmi_result$pred_beh)), function(i) {
      cor(primary_result$pred_beh[, i], bmi_result$pred_beh[, i])
    }, numeric(1)),
    brain_score_similarity = vapply(seq_len(ncol(bmi_result$pred_brain)), function(i) {
      cor(primary_result$pred_brain[, i], bmi_result$pred_brain[, i])
    }, numeric(1)),
    primary_behaviour_score_bmi_r = vapply(seq_len(ncol(bmi_result$pred_beh)), function(i) {
      cor(primary_result$pred_beh[, i], d$bmi_covariate)
    }, numeric(1)),
    primary_brain_score_bmi_r = vapply(seq_len(ncol(bmi_result$pred_brain)), function(i) {
      cor(primary_result$pred_brain[, i], d$bmi_covariate)
    }, numeric(1)),
    adjusted_behaviour_score_bmi_r = vapply(seq_len(ncol(bmi_result$pred_beh)), function(i) {
      cor(bmi_result$pred_beh[, i], d$bmi_covariate)
    }, numeric(1)),
    adjusted_brain_score_bmi_r = vapply(seq_len(ncol(bmi_result$pred_brain)), function(i) {
      cor(bmi_result$pred_brain[, i], d$bmi_covariate)
    }, numeric(1))
  )

  adjusted_score_bmi <- brain_group_association(
    bmi_result,
    "age_site_TIV_BMI",
    seed = score_seed + 200
  )
  brain_score_summary <- bind_rows(
    transform(primary_score_base$summary, score_source = "primary_scca"),
    transform(primary_score_bmi$summary, score_source = "primary_scca"),
    transform(adjusted_score_bmi$summary, score_source = "brain_only_bmi_adjusted_scca")
  ) |>
    select(score_source, everything()) |>
    mutate(model = .env$model, .before = 1)

  crossfitted_scores <- data.frame(
    PSC2 = d$PSC2,
    group = d$group,
    site = d$site,
    age = d$age,
    TIV = d$TIV,
    BMI = d$bmi_covariate
  )
  for (rep in seq_len(ncol(bmi_result$pred_beh))) {
    crossfitted_scores[[paste0("behaviour_r", rep)]] <- bmi_result$pred_beh[, rep]
    crossfitted_scores[[paste0("brain_r", rep)]] <- bmi_result$pred_brain[, rep]
  }

  write.csv(
    data.frame(
      model = model,
      repeat_id = seq_along(bmi_result$repeat_r),
      r = bmi_result$repeat_r
    ),
    file.path(output_dir, paste0("bmi_brain_only_", model, "_repeat_correlations.csv")),
    row.names = FALSE
  )
  write.csv(
    permutation,
    file.path(output_dir, paste0("bmi_brain_only_", model, "_permutation_distribution.csv")),
    row.names = FALSE
  )
  write.csv(
    bootstrap,
    file.path(output_dir, paste0("bmi_brain_only_", model, "_bootstrap_distribution.csv")),
    row.names = FALSE
  )
  write.csv(
    crossfitted_scores,
    file.path(output_dir, paste0("bmi_brain_only_", model, "_crossfitted_scores.csv")),
    row.names = FALSE
  )
  write.csv(
    repeat_comparison,
    file.path(output_dir, paste0("bmi_brain_only_", model, "_score_diagnostics.csv")),
    row.names = FALSE
  )
  write.csv(
    brain_score_summary,
    file.path(output_dir, paste0("bmi_brain_only_", model, "_brain_score_group_association.csv")),
    row.names = FALSE
  )

  data.frame(
    model = model,
    sample = reference$sample,
    n = nrow(d),
    primary_r_cv = reference$r_cv,
    brain_only_bmi_adjusted_r_cv = bmi_result$statistic,
    delta_r = bmi_result$statistic - reference$r_cv,
    relative_change_percent = 100 * (
      bmi_result$statistic - reference$r_cv
    ) / abs(reference$r_cv),
    ci_low = unname(ci[1]),
    ci_high = unname(ci[2]),
    permutations = nrow(permutation),
    exceedances = exceed,
    permutation_p = (exceed + 1) / (nrow(permutation) + 1),
    status = bmi_result$status
  )
}

summary_table <- bind_rows(
  analyse_bmi_model("recovery"),
  analyse_bmi_model("persistence")
)
write.csv(
  summary_table,
  file.path(output_dir, "bmi_brain_only_adjusted_scca_model_summary.csv"),
  row.names = FALSE
)
print(summary_table)
