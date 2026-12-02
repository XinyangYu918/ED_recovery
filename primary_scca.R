suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(PMA)
})

# Recovery: AN and recAN. Persistence: HC and recAN.
# Screening and preprocessing use the outer training sample; penalties are
# chosen by three-fold CV within that sample. Permutations use fixed scores.

code_dir <- normalizePath(Sys.getenv("SCCA_CODE_DIR", "."), mustWork = TRUE)
xlsx <- Sys.getenv("SCCA_DATA_FILE", file.path(code_dir, "data", "for sensitivity.xlsx"))
out_dir <- file.path(code_dir, "outputs", "primary")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

recode_group <- function(x) case_when(
  x %in% c("ESTRA_HC", "IMAGEN_HC") ~ "HC",
  x %in% c("full_recAN", "partial_recAN") ~ "recAN",
  x %in% c("full_recBN", "partial_recBN") ~ "recBN",
  TRUE ~ x
)

read_features <- function(sheet, variables, prefix) {
  d <- as.data.frame(read_excel(xlsx, sheet = sheet))
  missing_variables <- setdiff(variables, names(d))
  if (length(missing_variables)) {
    stop(sprintf(
      "Variables missing from %s: %s",
      sheet,
      paste(missing_variables, collapse = ", ")
    ))
  }
  keep <- c("PSC2", variables)
  d <- d[, keep, drop = FALSE]
  names(d)[-1] <- paste0(prefix, names(d)[-1])
  d
}

meta <- as.data.frame(read_excel(xlsx, sheet = "SV"))
meta$group <- recode_group(meta$group)
meta$age <- meta$age / 365.25

personality_variables <- c(
  "neur_mean", "extr_mean", "open_mean", "agre_mean", "cons_mean",
  "h_mean", "as_mean", "imp_mean", "ss_mean"
)
mental_health_variables <- c(
  "CR", "EE", "UE", "semotion", "sconduct", "shyper", "speer", "sprosoc",
  "BSI_Somatization", "BSI_Obsession_Compulsion",
  "BSI_Interpersonal_Sensitivity", "BSI_Depression", "BSI_Anxiety",
  "BSI_Hostility", "BSI_Phobic_Anxiety", "BSI_Paranoid_Ideation",
  "BSI_Psychoticism", "internalising", "externalising"
)
psychiatric_variables <- c(
  "MINI_A_MDEC", "MINI_A_MDEMFC", "MINI_B_DC", "MINI_C_SRC",
  "MINI_D_HME_current", "MINI_D_ME_current", "MINI_E7_PDC", "MINI_F_ANPD",
  "MINI_F_PDC", "MINI_F_PDCWA", "MINI_G_SPC", "MINI_H_OCDC",
  "MINI_I_PTSDC", "MINI_J_AAC", "MINI_J_ADC", "MINI_L_MDPFC",
  "MINI_L_PDC", "MINI_M_ANC", "MINI_N8_ANBEPTC", "MINI_N8_BNC",
  "MINI_O_GADC"
)
health_variables <- c(
  "HF_01", "HF_02", "HF_03", "HF_04", "HF_05", "HF_06", "HF_07",
  "HF_09", "HF_11", "HF_12", "HF_13", "HF_14", "HF_15", "HF_16",
  "HF_17", "HF_18", "WHO5_sum", "PANAS_PAS", "PANAS_NAS", "PSS_sum",
  "BMI"
)
substance_variables <- c(
  "month_smoking", "month_ftnd_sum", "month_alcohol", "month_binge_drinking",
  "month_coke", "month_hash", "month_ketamine", "month_mdma",
  "month_mushrooms", "month_rcotic", "month_tranq"
)

personality <- read_features("Sheet5", personality_variables, "pers_")
mental_health <- read_features("Sheet6", mental_health_variables, "mh_")
mini <- read_features("Sheet7", psychiatric_variables, "mini_")
health <- read_features("Sheet10", health_variables, "health_")
substance <- read_features("Sheet9", substance_variables, "sub_")
ct <- read_features("CT", names(read_excel(xlsx, sheet = "CT", n_max = 0))[-(1:7)], "ct_")
sd <- read_features("SD", names(read_excel(xlsx, sheet = "SD", n_max = 0))[-(1:7)], "sd_")
sv <- read_features("SV", names(read_excel(xlsx, sheet = "SV", n_max = 0))[-(1:7)], "sv_")

dat_all <- meta[, c("PSC2", "group", "age", "site", "TIV")]
for (z in list(personality, mental_health, mini, health, substance, ct, sd, sv)) {
  dat_all <- merge(dat_all, z, by = "PSC2", all.x = TRUE)
}

families_beh <- list(
  personality_traits = grep("^pers_", names(dat_all), value = TRUE),
  eating_behaviours_mental_health = grep("^mh_", names(dat_all), value = TRUE),
  psychiatric_diagnosis = grep("^mini_", names(dat_all), value = TRUE),
  health_function = grep("^health_", names(dat_all), value = TRUE),
  substance_use = grep("^sub_", names(dat_all), value = TRUE)
)
families_brain <- list(
  cortical_thickness = grep("^ct_", names(dat_all), value = TRUE),
  sulcal_depth = grep("^sd_", names(dat_all), value = TRUE),
  subcortical_volume = grep("^sv_", names(dat_all), value = TRUE)
)

# The MINI current-AN indicator directly encodes the diagnosis used to define
# the AN group. It is excluded a priori to avoid circular group prediction.
# The original candidate list has 81 measures; 80 remain after this exclusion.
families_beh$psychiatric_diagnosis <- setdiff(
  families_beh$psychiatric_diagnosis,
  "mini_MINI_M_ANC"
)

expected_family_sizes <- c(
  personality_traits = 9L,
  eating_behaviours_mental_health = 19L,
  psychiatric_diagnosis = 20L,
  health_function = 21L,
  substance_use = 11L
)
observed_family_sizes <- vapply(families_beh, length, integer(1))
if (!identical(observed_family_sizes, expected_family_sizes)) {
  stop(sprintf(
    "Unexpected behavioural candidate counts: %s",
    paste(names(observed_family_sizes), observed_family_sizes, sep = "=", collapse = ", ")
  ))
}
if (length(unique(unlist(families_beh, use.names = FALSE))) != 80L) {
  stop("The eligible behavioural candidate set must contain exactly 80 unique variables")
}

candidate_audit <- bind_rows(
  data.frame(domain = "Personality traits", source_sheet = "Sheet5", raw_variable = personality_variables),
  data.frame(domain = "Eating behaviours and mental health", source_sheet = "Sheet6", raw_variable = mental_health_variables),
  data.frame(domain = "Clinical psychiatric diagnosis", source_sheet = "Sheet7", raw_variable = psychiatric_variables),
  data.frame(domain = "Well-being and health/function", source_sheet = "Sheet10", raw_variable = health_variables),
  data.frame(domain = "Substance use", source_sheet = "Sheet9", raw_variable = substance_variables)
) |>
  mutate(
    eligible_for_scca = raw_variable != "MINI_M_ANC",
    exclusion_reason = if_else(
      eligible_for_scca,
      "",
      "Excluded a priori because current AN diagnosis defines the recovery-model groups"
    )
  )
write.csv(candidate_audit, file.path(out_dir, "fig1c_behavioural_candidate_audit.csv"), row.names = FALSE)

safe_p <- function(y, group, age, site, tiv = NULL) {
  y <- suppressWarnings(as.numeric(y))
  if (sum(is.finite(y)) < 15 || sd(y, na.rm = TRUE) < 1e-10) return(NA_real_)
  d <- data.frame(y = y, group = group, age = age, site = factor(site))
  if (!is.null(tiv)) d$tiv <- tiv
  form <- if (is.null(tiv)) y ~ group + age + site else y ~ group + age + site + tiv
  fit <- try(lm(form, data = d), silent = TRUE)
  if (inherits(fit, "try-error")) return(NA_real_)
  tab <- coef(summary(fit))
  idx <- grep("^group", rownames(tab))
  if (!length(idx)) NA_real_ else tab[idx[1], 4]
}

select_features <- function(train, model) {
  selected_beh <- character()
  for (fam in names(families_beh)) {
    vars <- families_beh[[fam]]
    p <- vapply(vars, function(v) safe_p(train[[v]], train$group, train$age, train$site), numeric(1))
    padj <- p.adjust(p, method = "bonferroni")
    selected_beh <- c(selected_beh, vars[is.finite(padj) & padj < 0.05])
  }

  selected_brain <- character()
  for (fam in names(families_brain)) {
    vars <- families_brain[[fam]]
    p <- vapply(vars, function(v) safe_p(train[[v]], train$group, train$age, train$site, train$TIV), numeric(1))
    if (model == "recovery") {
      padj <- p.adjust(p, method = "BH")
      selected_brain <- c(selected_brain, vars[is.finite(padj) & padj < 0.05])
    } else {
      selected_brain <- c(selected_brain, vars[is.finite(p) & p < 0.05])
    }
  }
  list(beh = unique(selected_beh), brain = unique(selected_brain))
}

make_folds <- function(group, site, k = 5) {
  strata <- interaction(group, site, drop = TRUE)
  fold <- integer(length(group))
  for (lev in levels(strata)) {
    idx <- sample(which(strata == lev))
    fold[idx] <- rep(seq_len(k), length.out = length(idx))
  }
  fold
}

median_impute <- function(train, test, vars) {
  tr <- train[, vars, drop = FALSE]
  te <- test[, vars, drop = FALSE]
  for (v in vars) {
    tr[[v]] <- suppressWarnings(as.numeric(tr[[v]]))
    te[[v]] <- suppressWarnings(as.numeric(te[[v]]))
    fill <- median(tr[[v]], na.rm = TRUE)
    if (!is.finite(fill)) fill <- 0
    tr[[v]][!is.finite(tr[[v]])] <- fill
    te[[v]][!is.finite(te[[v]])] <- fill
  }
  list(train = tr, test = te)
}

residualise <- function(train, test, vars, covars) {
  imp <- median_impute(train, test, vars)
  xtr <- model.matrix(reformulate(covars), data = train)
  xte <- model.matrix(reformulate(covars), data = test)
  xte <- xte[, colnames(xtr), drop = FALSE]
  fit <- lm.fit(xtr, as.matrix(imp$train))
  beta <- fit$coefficients
  beta[!is.finite(beta)] <- 0
  rtr <- as.matrix(imp$train) - xtr %*% beta
  rte <- as.matrix(imp$test) - xte %*% beta
  mu <- colMeans(rtr)
  sig <- apply(rtr, 2, sd)
  keep <- is.finite(sig) & sig > 1e-8
  rtr <- sweep(sweep(rtr[, keep, drop = FALSE], 2, mu[keep], "-"), 2, sig[keep], "/")
  rte <- sweep(sweep(rte[, keep, drop = FALSE], 2, mu[keep], "-"), 2, sig[keep], "/")
  colnames(rtr) <- vars[keep]
  colnames(rte) <- vars[keep]
  list(train = rtr, test = rte)
}

fit_cca <- function(x, z, px, pz) {
  fit <- NULL
  invisible(capture.output(
    fit <- try(PMA::CCA(x, z, typex = "standard", typez = "standard",
                        penaltyx = px, penaltyz = pz, K = 1), silent = TRUE)
  ))
  fit
}

tune_penalties <- function(x, z, group, seed, grid = seq(0.1, 0.9, by = 0.1)) {
  set.seed(seed)
  inner_fold <- make_folds(group, rep(0, length(group)), k = 3)
  best <- c(px = NA_real_, pz = NA_real_, score = -Inf)
  for (px in grid) for (pz in grid) {
    scores <- numeric()
    for (f in 1:3) {
      val <- which(inner_fold == f)
      tr <- which(inner_fold != f)
      fit <- fit_cca(x[tr, , drop = FALSE], z[tr, , drop = FALSE], px, pz)
      if (inherits(fit, "try-error") || is.null(fit$u) || is.null(fit$v)) next
      a <- drop(x[val, , drop = FALSE] %*% fit$u[, 1])
      b <- drop(z[val, , drop = FALSE] %*% fit$v[, 1])
      r <- suppressWarnings(cor(a, b))
      if (is.finite(r)) scores <- c(scores, abs(r))
    }
    score <- if (length(scores)) mean(scores) else -Inf
    if (is.finite(score) && score > best["score"]) best <- c(px = px, pz = pz, score = score)
  }
  best
}

run_model <- function(data, model, repeats = 10, seed = 20260902) {
  set.seed(seed)
  n <- nrow(data)
  pred_beh <- matrix(NA_real_, n, repeats)
  pred_brain <- matrix(NA_real_, n, repeats)
  fold_matrix <- matrix(NA_integer_, n, repeats)
  repeat_r <- rep(NA_real_, repeats)
  fold_rows <- list()
  weight_rows <- list()

  for (rep in seq_len(repeats)) {
    folds <- make_folds(data$group, data$site, k = 5)
    fold_matrix[, rep] <- folds
    for (f in 1:5) {
      te_idx <- which(folds == f)
      tr_idx <- which(folds != f)
      train <- data[tr_idx, , drop = FALSE]
      test <- data[te_idx, , drop = FALSE]
      sel <- select_features(train, model)
      if (!length(sel$beh) || !length(sel$brain)) stop("No features selected in observed fold")

      bx <- residualise(train, test, sel$beh, c("age", "site"))
      bz <- residualise(train, test, sel$brain, c("age", "site", "TIV"))
      tune <- tune_penalties(bx$train, bz$train, train$group,
                             seed = seed + rep * 100 + f)
      fit <- fit_cca(bx$train, bz$train, tune["px"], tune["pz"])
      if (inherits(fit, "try-error") || is.null(fit$u) || is.null(fit$v)) stop("PMA fit failed")

      u <- drop(fit$u[, 1]); names(u) <- colnames(bx$train)
      v <- drop(fit$v[, 1]); names(v) <- colnames(bz$train)
      tr_score <- drop(bx$train %*% u)
      group_num <- as.numeric(train$group == levels(data$group)[2])
      orient <- suppressWarnings(cor(tr_score, group_num))
      if (is.finite(orient) && orient < 0) { u <- -u; v <- -v }

      pred_beh[te_idx, rep] <- drop(bx$test %*% u)
      pred_brain[te_idx, rep] <- drop(bz$test %*% v)
      fold_r <- suppressWarnings(cor(pred_beh[te_idx, rep], pred_brain[te_idx, rep]))
      fold_rows[[length(fold_rows) + 1]] <- data.frame(
        model = model, repeat_id = rep, fold = f, n_test = length(te_idx),
        n_behaviour_screened = length(sel$beh), n_brain_screened = length(sel$brain),
        penalty_behaviour = tune["px"], penalty_brain = tune["pz"],
        fold_r = fold_r
      )

      weight_rows[[length(weight_rows) + 1]] <- rbind(
        data.frame(model = model, repeat_id = rep, fold = f, block = "Behaviour",
                   variable = names(u), weight = as.numeric(u),
                   nonzero = abs(u) > 1e-10),
        data.frame(model = model, repeat_id = rep, fold = f, block = "Brain",
                   variable = names(v), weight = as.numeric(v),
                   nonzero = abs(v) > 1e-10)
      )
    }
    repeat_r[rep] <- cor(pred_beh[, rep], pred_brain[, rep])
  }

  list(
    model = model, data = data, repeat_r = repeat_r,
    statistic = mean(repeat_r), pred_beh = pred_beh, pred_brain = pred_brain,
    fold_matrix = fold_matrix, folds = bind_rows(fold_rows),
    weights = bind_rows(weight_rows)
  )
}

score_pair_permutation <- function(result, B = 10000, seed = 9102026) {
  set.seed(seed)
  stat <- numeric(B)
  for (b in seq_len(B)) {
    # Use one participant-label permutation across all CV repeats. This retains
    # the dependence among repeated predictions for the same participants and
    # avoids treating CV repeats as independent observations.
    perm_idx <- sample(seq_len(nrow(result$pred_brain)), replace = FALSE)
    rep_r <- numeric(ncol(result$pred_brain))
    for (rep in seq_len(ncol(result$pred_brain))) {
      perm_brain <- result$pred_brain[perm_idx, rep]
      rep_r[rep] <- cor(result$pred_beh[, rep], perm_brain)
    }
    stat[b] <- mean(rep_r)
  }
  data.frame(permutation = seq_len(B), statistic = stat)
}

participant_bootstrap <- function(result, B = 10000, seed = 9202026) {
  set.seed(seed)
  strata <- interaction(result$data$group, result$data$site, drop = TRUE)
  members <- split(seq_len(nrow(result$data)), strata)
  stat <- numeric(B)
  for (b in seq_len(B)) {
    idx <- unlist(lapply(members, function(x) sample(x, length(x), replace = TRUE)), use.names = FALSE)
    rep_r <- vapply(seq_len(ncol(result$pred_beh)), function(rep) {
      cor(result$pred_beh[idx, rep], result$pred_brain[idx, rep])
    }, numeric(1))
    stat[b] <- mean(rep_r)
  }
  data.frame(bootstrap = seq_len(B), statistic = stat)
}

summarise_features <- function(result) {
  all_vars <- expand.grid(
    model = result$model,
    repeat_id = seq_len(ncol(result$pred_beh)),
    fold = 1:5,
    block = c("Behaviour", "Brain"),
    stringsAsFactors = FALSE
  )
  # Summaries are calculated over all 50 outer folds. A variable absent from a
  # fold received zero selection/nonzero counts and contributes zero to the
  # all-fold mean weight.
  w <- result$weights
  keys <- unique(w[, c("block", "variable")])
  out <- lapply(seq_len(nrow(keys)), function(i) {
    z <- w[w$block == keys$block[i] & w$variable == keys$variable[i], , drop = FALSE]
    data.frame(
      model = result$model,
      block = keys$block[i],
      variable = keys$variable[i],
      screened_count = nrow(z),
      screened_frequency = nrow(z) / 50,
      nonzero_count = sum(z$nonzero),
      nonzero_frequency = sum(z$nonzero) / 50,
      mean_weight_all_folds = sum(z$weight) / 50,
      mean_weight_when_nonzero = if (any(z$nonzero)) mean(z$weight[z$nonzero]) else 0
    )
  })
  bind_rows(out) %>% arrange(block, desc(nonzero_frequency), desc(abs(mean_weight_all_folds)))
}

analyse_one <- function(model) {
  if (model == "recovery") {
    d <- dat_all %>% filter(group %in% c("AN", "recAN"))
    d$group <- factor(d$group, levels = c("AN", "recAN"))
  } else {
    d <- dat_all %>% filter(group %in% c("HC", "recAN"))
    d$group <- factor(d$group, levels = c("HC", "recAN"))
  }
  result <- run_model(d, model, repeats = 10,
                      seed = if (model == "recovery") 20260902 else 20261902)
  perm <- score_pair_permutation(result, B = 10000,
                                 seed = if (model == "recovery") 9102026 else 9102027)
  boot <- participant_bootstrap(result, B = 10000,
                                seed = if (model == "recovery") 9202026 else 9202027)
  ci <- quantile(boot$statistic, c(0.025, 0.975), na.rm = TRUE)
  exceed <- sum(perm$statistic >= result$statistic)
  summary <- data.frame(
    model = model,
    sample = if (model == "recovery") "AN + recAN" else "recAN + HC",
    n = nrow(d),
    n_group_1 = sum(d$group == levels(d$group)[1]),
    n_group_2 = sum(d$group == levels(d$group)[2]),
    repeats = 10,
    outer_folds = 5,
    inner_folds = 3,
    r_cv = result$statistic,
    ci_low = unname(ci[1]),
    ci_high = unname(ci[2]),
    permutations = nrow(perm),
    exceedances = exceed,
    permutation_p = (exceed + 1) / (nrow(perm) + 1),
    null_mean = mean(perm$statistic),
    null_sd = sd(perm$statistic),
    null_q025 = unname(quantile(perm$statistic, 0.025)),
    null_median = median(perm$statistic),
    null_q975 = unname(quantile(perm$statistic, 0.975))
  )

  write.csv(summary, file.path(out_dir, paste0("final_", model, "_summary.csv")), row.names = FALSE)
  write.csv(data.frame(repeat_id = seq_along(result$repeat_r), r = result$repeat_r),
            file.path(out_dir, paste0("final_", model, "_repeat_correlations.csv")), row.names = FALSE)
  write.csv(result$folds, file.path(out_dir, paste0("final_", model, "_folds.csv")), row.names = FALSE)
  write.csv(summarise_features(result), file.path(out_dir, paste0("final_", model, "_feature_summary.csv")), row.names = FALSE)
  write.csv(perm, file.path(out_dir, paste0("final_", model, "_permutation_distribution.csv")), row.names = FALSE)
  write.csv(boot, file.path(out_dir, paste0("final_", model, "_bootstrap_distribution.csv")), row.names = FALSE)
  write.csv(data.frame(PSC2 = result$data$PSC2, group = result$data$group, site = result$data$site,
                       result$pred_beh, result$pred_brain),
            file.path(out_dir, paste0("final_", model, "_crossfitted_scores.csv")), row.names = FALSE)
  summary
}

summaries <- bind_rows(analyse_one("recovery"), analyse_one("persistence"))
write.csv(summaries, file.path(out_dir, "final_scca_model_summary.csv"), row.names = FALSE)
print(summaries)
