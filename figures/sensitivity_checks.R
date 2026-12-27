# Sensitivity refits (Table S1) and per-feature diagnostics (Table S3).
# Usage, from the repo root: Rscript figures/sensitivity_checks.R <puerh_only|varsolv|diag>

args    <- commandArgs(trailingOnly = TRUE)
variant <- if (length(args) >= 1) args[1] else "diag"
in_csv  <- if (length(args) >= 2) args[2] else "tidy_ms_peak_table.csv"
out_dir <- if (length(args) >= 3) args[3] else file.path("figures", "output", "sensitivity")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

source("feature_models.R")
df <- prepare_feature_data(in_csv)
t0 <- Sys.time()

# fit_one_compound() (lme) with optional variance structure
fit_one_variant <- function(d, weights = NULL) {
  rownames(d) <- NULL
  if (!has_enough_variation(d)) return(NULL)
  d <- screen_influence(d)
  if (!has_enough_variation(d)) return(NULL)
  d <- droplevels(d[complete.cases(d[, c("log_abundance", "age", "type", "solvent", "tea")]), ])
  used_types <- levels(d$type)
  f <- log_abundance ~ age + type + solvent
  fit <- try(lme(f, random = ~ 1 | tea, data = d, method = "REML", weights = weights,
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
  out <- rbind(out, derived_rows(est, V, dfs, used_types, tF))
  if (used_types[1] != "Green") out <- out[!grepl("^type", out$term), ]
  out$ref_type <- used_types[1]
  out$n_obs    <- nrow(d)
  out$n_teas   <- nlevels(d$tea)
  rownames(out) <- NULL
  out
}

fit_all_variant <- function(df, ...) {
  pieces <- split(df, df$Compound)
  res <- lapply(names(pieces), function(cmp) {
    r <- suppressWarnings(fit_one_variant(pieces[[cmp]], ...))
    if (is.null(r)) return(NULL)
    r$Compound <- cmp
    r
  })
  res <- do.call(rbind, res)
  res <- res[, c("Compound", setdiff(names(res), "Compound"))]
  adjust_by_term(res)
}

if (variant == "puerh_only") {
  # pu-erh only, raw reference so ripe coef = ripe_vs_raw
  pu <- droplevels(df[df$type %in% c("Raw Puerh", "Ripe Puerh"), ])
  pu$type <- relevel(pu$type, ref = "Raw Puerh")
  res <- fit_all_variant(pu)
} else if (variant == "varsolv") {
  res <- fit_all_variant(df, weights = varIdent(form = ~ 1 | solvent))
} else if (variant == "diag") {
  suppressPackageStartupMessages(library(car))
  # pooled model flags as in the qmd
  m   <- lm(log(abundance) ~ age + type + solvent, data = df)
  rs  <- rstudent(m); lev <- hatvalues(m)
  flag <- abs(rs) > 3 & lev > 2 * mean(lev)
  cat("Pooled model: n =", nobs(m), "| flagged (|rstudent| > 3 and leverage > 2x mean):", sum(flag), "\n")
  # drop by row name (lm omits NA age rows)
  m2  <- lm(log(abundance) ~ age + type + solvent,
            data = df[!(rownames(df) %in% names(rs)[flag]), ])
  print(round(cbind(all = coef(m), without_flagged = coef(m2)), 4))
  fl <- df[rownames(df) %in% names(rs)[flag], ]
  cat("Flagged points by tea type:\n"); print(table(droplevels(fl$type)))
  # per-feature screen counts and GVIF
  rows <- lapply(split(df, df$Compound), function(d) {
    rownames(d) <- NULL
    if (!has_enough_variation(d)) return(NULL)
    before <- d[complete.cases(d[, c("abundance", "age", "type", "solvent", "tea")]), ]
    d2 <- screen_influence(d)
    if (!has_enough_variation(d2)) return(NULL)
    d2 <- droplevels(d2[complete.cases(d2[, c("log_abundance", "age", "type", "solvent", "tea")]), ])
    g <- tryCatch({
      v <- vif(lm(log_abundance ~ age + type + solvent, data = d2))
      if (is.matrix(v)) v[, 3] else sqrt(v)
    }, error = function(e) c(age = NA, type = NA, solvent = NA))
    lv <- levels(df$type)
    nb <- as.numeric(table(factor(before$type, levels = lv)))
    na <- as.numeric(table(factor(d2$type, levels = lv)))
    data.frame(Compound = d$Compound[1], n_before = nrow(before), n_after = nrow(d2),
               gvif_age = unname(g["age"]), gvif_type = unname(g["type"]),
               gvif_solvent = unname(g["solvent"]),
               t(as.matrix(setNames(nb, paste0("before_", lv)))),
               t(as.matrix(setNames(na, paste0("after_", lv)))),
               check.names = FALSE)
  })
  diag <- do.call(rbind, rows)
  write.csv(diag, file.path(out_dir, "per_feature_screen_and_gvif.csv"), row.names = FALSE)
  cat("Features:", nrow(diag), "| extracts before screen:", sum(diag$n_before),
      "| after:", sum(diag$n_after), "| removed:", sum(diag$n_before - diag$n_after),
      sprintf("(%.1f%%)", 100 * sum(diag$n_before - diag$n_after) / sum(diag$n_before)), "\n")
  cat("Removed per feature: median", median(diag$n_before - diag$n_after),
      "| IQR", paste(quantile(diag$n_before - diag$n_after, c(.25, .75)), collapse = "-"), "\n")
  lv <- levels(df$type)
  b  <- colSums(diag[, paste0("before_", lv)]); a <- colSums(diag[, paste0("after_", lv)])
  cat("Extracts by tea type before / after the screen (share removed):\n")
  print(data.frame(type = lv, before = b, after = a, removed_pct = round(100 * (b - a) / b, 1)), row.names = FALSE)
  for (v in c("gvif_age", "gvif_type", "gvif_solvent")) {
    x <- diag[[v]]
    cat(v, ": median", round(median(x, na.rm = TRUE), 3), "| 95th pct", round(quantile(x, .95, na.rm = TRUE), 3),
        "| max", round(max(x, na.rm = TRUE), 3), "| >1.5:", sum(x > 1.5, na.rm = TRUE),
        "| >2:", sum(x > 2, na.rm = TRUE), "| NA:", sum(is.na(x)), "\n")
  }
  cat("Elapsed:", format(Sys.time() - t0), "\n")
  quit(save = "no")
} else {
  stop("unknown variant: ", variant)
}

write.csv(add_wald_ci(res), file.path(out_dir, paste0("per_feature_results_", variant, ".csv")), row.names = FALSE)
cat(variant, ": features fitted", length(unique(res$Compound)), "| elapsed", format(Sys.time() - t0), "\n")
