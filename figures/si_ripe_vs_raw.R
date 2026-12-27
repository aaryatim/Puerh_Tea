# SI printout: ripe vs raw pu-erh contrast. Run from the repo root.

source("feature_models.R")
out_dir <- file.path("figures", "output")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out_txt <- file.path(out_dir, "R_output_ripe_vs_raw.txt")
sens_dir <- file.path("figures", "output", "sensitivity")

EXAMPLES <- c("6.821_403.2009"  = "aurantiamide",
              "6.056_256.13293" = "N-benzoyl-L-phenylalaninol")
NAMED <- c("6.056_256.13293" = "N-benzoyl-L-phenylalaninol",
           "6.821_403.2009"  = "aurantiamide",
           "7.305_467.194"   = "aurantiamide acetate (asperglaucide)")

heading <- function(x) cat("\n", x, "\n\n", sep = "")
fmt_p <- function(p) format.pval(p, digits = 3, eps = 1e-300)

df  <- prepare_feature_data("tidy_ms_peak_table.csv")
res <- read.csv(file.path("figures", "output", "per_feature_results.csv"),
                check.names = FALSE, stringsAsFactors = FALSE)
rr  <- res[res$term == "ripe_vs_raw", ]

sink(out_txt, split = TRUE)
options(width = 90)

# how the contrast is computed
cat("Model, for each feature (feature_models.R):
  log(abundance) ~ age + type + solvent + (1 | tea)
  nlme::lme, REML; reference levels green tea and water; extracts in which the
  feature was not detected are excluded; before the fit, extracts with Cook's
  distance >= 4/n in an ordinary least-squares fit of the same fixed effects are
  removed.

Contrast (term 'ripe_vs_raw'): ripe minus raw pu-erh, natural-log scale, adjusted
for age and solvent, from the same fit:
  estimate = L'b, with L = +1 for typeRipe Puerh, -1 for typeRaw Puerh, 0 otherwise
  SE       = sqrt(L' V L), V = vcov(fit)
  t = estimate / SE on the tea-level (containment) degrees of freedom of the type
  terms; two-sided p from the t distribution. Where raw pu-erh is the reference
  level of a fit (no green tea observations), L = +1 for typeRipe Puerh only.
  Tested where both pu-erh types remain after the screen. Benjamini-Hochberg
  adjustment across features (q). Positive = higher in ripe pu-erh.
")

# summary across features
cat("\n")
sig <- rr$fdr_pvalue < 0.05
cat("Features modelled:", length(unique(res$Compound)), "\n")
cat("Features with both pu-erh types after the screen (contrast tested):", nrow(rr), "\n")
cat("Reference level of those fits:\n")
print(table(rr$ref_type))
cat(sprintf("\nq < 0.05: %d of %d (%.1f%%)\n  higher in ripe pu-erh: %d\n  higher in raw pu-erh:  %d\n",
            sum(sig), nrow(rr), 100 * mean(sig), sum(sig & rr$estimate > 0), sum(sig & rr$estimate < 0)))
qs <- quantile(abs(rr$estimate[sig]), c(0.10, 0.25, 0.50, 0.75, 0.90))
cat("\n|estimate| of the significant contrasts (natural-log scale), and as fold change:\n")
print(rbind(log_scale = round(qs, 2), fold = round(exp(qs), 1)))

cat("\nPrecision: standard error (natural-log scale), main fit\n")
se_of <- function(term) setNames(res$std.error[res$term == term], res$Compound[res$term == term])
se_rr <- se_of("ripe_vs_raw"); se_raw <- se_of("typeRaw Puerh"); se_ripe <- se_of("typeRipe Puerh")
both <- Reduce(intersect, list(names(se_rr), names(se_raw), names(se_ripe)))
print(data.frame(term = c("ripe_vs_raw", "typeRaw Puerh (vs green)", "typeRipe Puerh (vs green)"),
                 features = c(length(se_rr), length(se_raw), length(se_ripe)),
                 median_SE = round(c(median(se_rr), median(se_raw), median(se_ripe)), 3)),
      row.names = FALSE)
cat(sprintf(paste0("Paired, over the %d features with all three: median SE ratio\n",
                   "  raw/contrast %.2f, ripe/contrast %.2f\n"), length(both),
            median(se_raw[both] / se_rr[both]), median(se_ripe[both] / se_rr[both])))

# check
heading("CHECK: THE SAME MODELS WITH RAW PU-ERH AS THE REFERENCE LEVEL")
cat("Every feature refitted with the tea-type reference level set to raw pu-erh. The\n",
    "influence screen, the REML fit and the containment degrees of freedom do not depend\n",
    "on the reference level, so the typeRipe Puerh coefficient of these fits should equal\n",
    "the contrast of the main fits.\n", sep = "")
df_raw <- df
df_raw$type <- relevel(df_raw$type, ref = "Raw Puerh")
t0 <- Sys.time()
res_raw <- fit_all_features(df_raw, "lme", verbose = FALSE)
chk <- merge(rr[, c("Compound", "estimate", "std.error", "df", "p.value", "fdr_pvalue")],
             res_raw[res_raw$term == "ripe_vs_raw",
                     c("Compound", "estimate", "std.error", "df", "p.value", "fdr_pvalue")],
             by = "Compound", all = TRUE, suffixes = c(".main", ".rawref"))
cat(sprintf("\nFeatures with the contrast: main fits %d, raw-reference fits %d, both %d (%.0f s)\n",
            sum(!is.na(chk$estimate.main)), sum(!is.na(chk$estimate.rawref)),
            sum(!is.na(chk$estimate.main) & !is.na(chk$estimate.rawref)),
            as.numeric(difftime(Sys.time(), t0, units = "secs"))))
ok <- !is.na(chk$estimate.main) & !is.na(chk$estimate.rawref)
d_est <- abs(chk$estimate.main - chk$estimate.rawref)[ok]
d_se  <- abs(chk$std.error.main - chk$std.error.rawref)[ok]
d_lp  <- abs(log10(chk$p.value.main) - log10(chk$p.value.rawref))[ok]
cat(sprintf("Largest absolute difference: estimate %.2g, SE %.2g, log10(p) %.2g\nDegrees of freedom identical: %s\n",
            max(d_est), max(d_se), max(d_lp), all(chk$df.main[ok] == chk$df.rawref[ok])))
cat(sprintf("Same significance call (q < 0.05) for %d of %d features\n",
            sum((chk$fdr_pvalue.main < 0.05) == (chk$fdr_pvalue.rawref < 0.05), na.rm = TRUE), sum(ok)))
cat("Quantiles of the absolute estimate difference:\n")
print(signif(quantile(d_est, c(0.5, 0.9, 0.99, 1)), 2))

# worked examples
heading("EXAMPLES- COMPOUNDS IN ABSTRACT")
for (cmp in names(EXAMPLES)) {
  if (cmp != names(EXAMPLES)[1]) cat("\n")
  cat(EXAMPLES[[cmp]], " (feature ", cmp, ", RT_m/z)\n", sep = "")
  d0 <- df[df$Compound == cmp, ]
  rownames(d0) <- NULL
  known <- !is.na(d0$age)
  cat("\nExtracts in which the feature was detected, by tea type and solvent\n  (teas of known age;\n",
      "sample 37, year unknown, is not modelled", if (any(!known)) sprintf(": %d extract(s) left out", sum(!known)),
      "):\n", sep = "")
  print(table(droplevels(d0$type[known]), d0$solvent[known], dnn = NULL))
  d1 <- screen_influence(d0)   # as in fit_one_compound()
  d1 <- droplevels(d1[complete.cases(d1[, c("log_abundance", "age", "type", "solvent", "tea")]), ])
  cat("\nAfter the influence screen (Cook's distance >= 4/n; ", sum(known) - nrow(d1), " of ", sum(known),
      " extracts removed):\n", sep = "")
  print(table(d1$type, d1$solvent, dnn = NULL))
  cat("\nTeas per type in the fit:\n")
  print(tapply(as.character(d1$tea), d1$type, function(x) length(unique(x))))

  fit <- lme(log_abundance ~ age + type + solvent, random = ~ 1 | tea, data = d1, method = "REML",
             control = lmeControl(opt = "optim", returnObject = TRUE))
  cat("\n")
  print(summary(fit))
  cat("\nMarginal F tests, anova(fit, type = \"marginal\"); the 'type' row is the tea-type F\n  test:\n")
  print(anova(fit, type = "marginal"))

  b <- fixef(fit)
  V <- vcov(fit)
  L <- setNames(numeric(length(b)), names(b))
  L["typeRipe Puerh"] <- 1
  if ("typeRaw Puerh" %in% names(b)) L["typeRaw Puerh"] <- -1
  est <- sum(L * b)
  se  <- sqrt(drop(t(L) %*% V %*% L))
  dfc <- summary(fit)$tTable["typeRipe Puerh", "DF"]
  tq  <- qt(0.975, dfc)
  cat("\nContrast by hand. L =\n")
  print(L)
  cat(sprintf(paste0("estimate = L'b = %.4f; SE = sqrt(L'VL) = %.4f; df = %d; t = %.3f; p = %s\n",
                     "fold change exp(estimate) = %.2f (95%% CI %.2f-%.2f)\n"),
              est, se, as.integer(dfc), est / se, fmt_p(2 * pt(-abs(est / se), dfc)),
              exp(est), exp(est - tq * se), exp(est + tq * se)))
  cat("\nStored result (per_feature_results.csv; q = BH across the", nrow(rr), "features tested):\n")
  st <- rr[rr$Compound == cmp, ]
  print(st[, c("estimate", "std.error", "df", "statistic", "p.value", "fdr_pvalue",
               "fold_est", "fold_ci_low", "fold_ci_high")], row.names = FALSE, digits = 4)
  cat("n_obs", st$n_obs, "| n_teas", st$n_teas, "| reference level of the fit:", st$ref_type, "\n")
  d2 <- d1
  d2$type <- relevel(d2$type, ref = "Raw Puerh")
  fit2 <- update(fit, data = d2)
  cat("\nSame model with raw pu-erh as the reference level (typeRipe Puerh row = the contrast):\n")
  print(summary(fit2)$tTable["typeRipe Puerh", , drop = FALSE], digits = 4)
}

# compounds named in the paper
heading("OTHER NAMED COMPOUNDS (VS GREEN TEA REFERENCE)")
row_of <- function(cmp, term) res[res$Compound == cmp & res$term == term, ]
cat("Estimates on the natural-log scale, with SE; fold = exp(estimate); q = BH across\n  features.\n")
for (cmp in names(NAMED)) {
  cat("\n", NAMED[[cmp]], " (feature ", cmp, ")\n", sep = "")
  for (term in c("ripe_vs_raw", "typeRaw Puerh", "typeRipe Puerh")) {
    lab <- c("ripe_vs_raw" = "ripe vs raw pu-erh", "typeRaw Puerh" = "raw pu-erh vs green tea",
             "typeRipe Puerh" = "ripe pu-erh vs green tea")[[term]]
    r <- row_of(cmp, term)
    if (nrow(r) == 0) {
      cat(sprintf("  %-25s not estimated (no green tea in this feature's fit)\n", lab))
    } else {
      cat(sprintf("  %-25s %6.2f (SE %.2f)  %6.1f-fold  q %s\n", lab, r$estimate, r$std.error,
                  exp(r$estimate), signif(r$fdr_pvalue, 2)))
    }
  }
}

# agreement with sensitivity refits
heading("AGREEMENT WITH THE SENSITIVITY REFITS")
cat("puerh_only: raw and ripe pu-erh teas only (raw pu-erh is the reference level, so\n",
    "            the ripe coefficient is the contrast)\n",
    "varsolv:    all teas; residual variance allowed to differ between water and methanol\n",
    "            extracts (nlme varIdent(~ 1 | solvent))\n", sep = "")
main_sig <- rr$Compound[sig]
agree <- do.call(rbind, lapply(c("puerh_only", "varsolv"), function(v) {
  f <- file.path(sens_dir, paste0("per_feature_results_", v, ".csv"))
  if (!file.exists(f)) return(NULL)
  r <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  r <- r[r$term == "ripe_vs_raw", ]
  m <- merge(rr[, c("Compound", "estimate", "fdr_pvalue")], r[, c("Compound", "estimate", "fdr_pvalue")],
             by = "Compound", suffixes = c(".main", ".refit"))
  ms <- m[m$fdr_pvalue.main < 0.05, ]
  data.frame(refit = v, tested = nrow(r), significant = sum(r$fdr_pvalue < 0.05),
             main_significant_tested = nrow(ms),
             significant_same_sign = sum(ms$fdr_pvalue.refit < 0.05 &
                                           sign(ms$estimate.main) == sign(ms$estimate.refit), na.rm = TRUE),
             kept_pct = round(100 * sum(ms$fdr_pvalue.refit < 0.05 &
                                          sign(ms$estimate.main) == sign(ms$estimate.refit),
                                        na.rm = TRUE) / length(main_sig), 1),
             sign_changed = sum(sign(ms$estimate.main) != sign(ms$estimate.refit), na.rm = TRUE),
             significant_both_opposite_sign = sum(ms$fdr_pvalue.refit < 0.05 &
                                                    sign(ms$estimate.main) != sign(ms$estimate.refit), na.rm = TRUE),
             r_estimates = round(cor(m$estimate.main, m$estimate.refit), 3))
}))
rownames(agree) <- agree$refit
shown <- agree[, -1]
shown[] <- lapply(shown, function(x) format(x, trim = TRUE))
print(noquote(t(shown)), right = TRUE)
cat("main_significant_tested: of the ", length(main_sig), " features significant in the main\n",
    "  fit, those tested in the refit. kept_pct: share of the ", length(main_sig), " that are\n",
    "  significant in the refit with the same sign (as in sensitivity_summary.csv).\n",
    "  sign_changed: opposite-sign estimate in the refit, significant or not.\n",
    "  r_estimates: Pearson correlation of the contrast estimates over the features\n",
    "  tested in both fits.\n", sep = "")
cat("\nNamed compounds in the refits (contrast, q):\n")
for (v in c("puerh_only", "varsolv")) {
  f <- file.path(sens_dir, paste0("per_feature_results_", v, ".csv"))
  if (!file.exists(f)) next
  r <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  r <- r[r$term == "ripe_vs_raw" & r$Compound %in% names(NAMED), ]
  for (cmp in names(NAMED)) {
    x <- r[r$Compound == cmp, ]
    if (nrow(x)) cat(sprintf("  %-11s %-38s %6.2f  q %s\n", v, NAMED[[cmp]], x$estimate, signif(x$fdr_pvalue, 2)))
  }
}
sink()
cat("Written:", out_txt, "\n")
