# Per-feature models: log(abundance) ~ age + type + solvent + (1 | tea), nlme REML,
# after a Cook's distance screen (>= 4/n); BH across features for each term.
# Sourced by Rmodelprocessing.qmd and figures/export_model_results.R.

suppressPackageStartupMessages(library(nlme))

DERIVED_TERMS <- c("ripe_vs_raw", "overall_type")

# data. year unk (sample 37) -> NA, drops out
# merge_types: red -> black, yan cha -> oolong (FALSE = 7 types as in first submission)
prepare_feature_data <- function(path = "tidy_ms_peak_table.csv", merge_types = TRUE) {
  df <- read.csv(path, stringsAsFactors = FALSE)
  df <- df[complete.cases(df[, c("abundance", "year", "type", "solvent")]), ]
  df$year      <- suppressWarnings(as.numeric(df$year))
  df$abundance <- as.numeric(df$abundance)
  df$type      <- trimws(df$type);    df$type[df$type == "NA"] <- NA
  if (merge_types) {
    df$type[df$type %in% "Red"]     <- "Black"
    df$type[df$type %in% "Yan Cha"] <- "Oolong"
  }
  df$solvent   <- trimws(df$solvent); df$solvent[df$solvent == "NA"] <- NA
  df$type      <- factor(df$type)
  df$solvent   <- factor(df$solvent)
  df$tea       <- factor(df$sample_id)
  df$age       <- 2025 - df$year
  df <- df[is.finite(df$abundance) & df$abundance > 0, ]
  if ("Green" %in% levels(df$type)) df$type    <- relevel(df$type, ref = "Green")
  if ("H2O" %in% levels(df$solvent)) df$solvent <- relevel(df$solvent, ref = "H2O")
  df
}

# helpers
has_enough_variation <- function(d) {
  nrow(d) >= 10 &&
    length(unique(d$type))    >= 2 &&
    length(unique(d$solvent)) >= 2 &&
    length(unique(d$age))     >= 2
}

screen_influence <- function(d) {
  d$log_abundance <- log(d$abundance)
  lm_tmp <- try(lm(log_abundance ~ age + type + solvent, data = d), silent = TRUE)
  if (!inherits(lm_tmp, "try-error")) {
    cd <- cooks.distance(lm_tmp)
    d  <- d[as.numeric(names(cd)), , drop = FALSE]   # rows the fit used
    d  <- d[cd < (4 / length(cd)), , drop = FALSE]
    rownames(d) <- NULL
  }
  d
}

# one feature
derived_rows <- function(est, V, dfs, used_types, type_F) {
  out <- data.frame(term = "overall_type", estimate = NA_real_, std.error = NA_real_,
                    df = type_F[["df2"]], statistic = type_F[["F"]], p.value = type_F[["p"]],
                    stringsAsFactors = FALSE)
  if (all(c("Ripe Puerh", "Raw Puerh") %in% used_types)) {
    L <- setNames(numeric(length(est)), names(est))
    if ("typeRipe Puerh" %in% names(est)) L["typeRipe Puerh"] <- 1
    if ("typeRaw Puerh" %in% names(est)) L["typeRaw Puerh"] <- -1
    b  <- sum(L * est)
    se <- sqrt(drop(t(L) %*% V[names(est), names(est)] %*% L))
    d_ <- dfs[intersect(c("typeRipe Puerh", "typeRaw Puerh"), names(dfs))][1]
    out <- rbind(data.frame(term = "ripe_vs_raw", estimate = b, std.error = se, df = d_,
                            statistic = b / se, p.value = 2 * pt(-abs(b / se), d_),
                            stringsAsFactors = FALSE), out)
  }
  out
}

fit_one_compound <- function(d, method = c("lme", "lm")) {
  method <- match.arg(method)
  rownames(d) <- NULL
  if (!has_enough_variation(d)) return(NULL)
  d <- screen_influence(d)
  if (!has_enough_variation(d)) return(NULL)
  d <- droplevels(d[complete.cases(d[, c("log_abundance", "age", "type", "solvent", "tea")]), ])
  used_types <- levels(d$type)
  f <- log_abundance ~ age + type + solvent

  if (method == "lm") {
    fit <- try(lm(f, data = d), silent = TRUE)
    if (inherits(fit, "try-error")) return(NULL)
    ct  <- coef(summary(fit))
    est <- setNames(ct[, "Estimate"], rownames(ct))
    dfs <- setNames(rep(fit$df.residual, nrow(ct)), rownames(ct))
    out <- data.frame(term = rownames(ct), estimate = est, std.error = ct[, "Std. Error"],
                      df = dfs, statistic = ct[, "t value"], p.value = ct[, "Pr(>|t|)"],
                      stringsAsFactors = FALSE)
    V   <- vcov(fit)[rownames(ct), rownames(ct)]
    a   <- drop1(fit, scope = ~ type, test = "F")
    tF  <- c(F = a["type", "F value"], df2 = fit$df.residual, p = a["type", "Pr(>F)"])
    icc <- NA_real_
  } else {
    fit <- try(lme(f, random = ~ 1 | tea, data = d, method = "REML",
                   control = lmeControl(opt = "optim", returnObject = TRUE)), silent = TRUE)
    if (inherits(fit, "try-error")) return(NULL)
    tt  <- summary(fit)$tTable
    est <- setNames(tt[, "Value"], rownames(tt))
    dfs <- setNames(tt[, "DF"], rownames(tt))
    out <- data.frame(term = rownames(tt), estimate = est, std.error = tt[, "Std.Error"],
                      df = dfs, statistic = tt[, "t-value"], p.value = tt[, "p-value"],
                      stringsAsFactors = FALSE)
    V   <- vcov(fit)
    a   <- anova(fit, type = "marginal")
    tF  <- c(F = a["type", "F-value"], df2 = a["type", "denDF"], p = a["type", "p-value"])
    vc  <- as.numeric(VarCorr(fit)[, "Variance"])
    icc <- vc[1] / sum(vc)
  }

  out <- rbind(out, derived_rows(est, V, dfs, used_types, tF))
  # type coefs are vs green only if green was the reference
  if (used_types[1] != "Green") out <- out[!grepl("^type", out$term), ]
  out$ref_type <- used_types[1]
  out$n_obs    <- nrow(d)
  out$n_teas   <- nlevels(d$tea)
  out$icc      <- icc
  rownames(out) <- NULL
  out
}

# all features
adjust_by_term <- function(results) {
  results$fdr_pvalue <- NA_real_
  k <- results$term != "(Intercept)" & !is.na(results$p.value)
  results$fdr_pvalue[k] <- ave(results$p.value[k], results$term[k],
                               FUN = function(p) p.adjust(p, method = "BH"))
  results
}

fit_all_features <- function(df, method = c("lme", "lm"), verbose = TRUE) {
  method <- match.arg(method)
  pieces <- split(df, df$Compound)
  if (verbose) cat("Fitting", length(pieces), "features (", method, ")...\n")
  res <- lapply(names(pieces), function(cmp) {
    r <- suppressWarnings(fit_one_compound(pieces[[cmp]], method))
    if (is.null(r)) return(NULL)
    r$Compound <- cmp
    r
  })
  res <- do.call(rbind, res)
  res <- res[, c("Compound", setdiff(names(res), "Compound"))]
  adjust_by_term(res)
}

# wald CIs (t, model df), log scale and fold change
add_wald_ci <- function(results, level = 0.95) {
  q <- qt(1 - (1 - level) / 2, results$df)
  results$ci_low_link  <- results$estimate - q * results$std.error
  results$ci_high_link <- results$estimate + q * results$std.error
  results$fold_est     <- exp(results$estimate)
  results$fold_ci_low  <- exp(results$ci_low_link)
  results$fold_ci_high <- exp(results$ci_high_link)
  results
}
