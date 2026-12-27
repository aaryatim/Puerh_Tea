# Fits the per-feature models (feature_models.R): figures/output/per_feature_results.csv
# (mixed model) and per_feature_results_ols.csv (no random intercept). Run from the repo root.

args    <- commandArgs(trailingOnly = TRUE)
merge_types <- !("--seven-types" %in% args)
args    <- args[args != "--seven-types"]
in_csv  <- if (length(args) >= 1) args[1] else "tidy_ms_peak_table.csv"
out_dir <- if (length(args) >= 2) args[2] else file.path("figures", "output")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

source("feature_models.R")

df <- prepare_feature_data(in_csv, merge_types = merge_types)
cat("Tea types:", paste(levels(df$type), collapse = ", "), "\n")
res_lme <- add_wald_ci(fit_all_features(df, "lme"))
res_ols <- add_wald_ci(fit_all_features(df, "lm"))
write.csv(res_lme, file.path(out_dir, "per_feature_results.csv"), row.names = FALSE)
write.csv(res_ols, file.path(out_dir, "per_feature_results_ols.csv"), row.names = FALSE)

# summary
summarise_counts <- function(r, label) {
  s  <- r[!is.na(r$fdr_pvalue) & r$fdr_pvalue < 0.05, ]
  n  <- tapply(s$Compound, s$term, length)
  up <- tapply(s$estimate > 0, s$term, sum)
  dn <- tapply(s$estimate < 0, s$term, sum)
  txt <- ifelse(is.na(up), as.character(n), sprintf("%d (%d up / %d down)", n, up, dn))
  setNames(data.frame(names(n), txt, stringsAsFactors = FALSE), c("term", label))
}
ord <- c("age", "overall_type", "typeRaw Puerh", "typeRipe Puerh", "typeWhite",
         "typeYan Cha", "typeOolong", "typeBlack", "typeRed", "solventMeOH", "ripe_vs_raw")
tab <- merge(summarise_counts(res_lme, "mixed model"), summarise_counts(res_ols, "OLS"), all = TRUE)
tab <- tab[order(match(tab$term, ord)), ]
cat("\nFeatures with q < 0.05 (BH across features within each term)\n")
print(tab, row.names = FALSE)

fitted <- length(unique(res_lme$Compound))
cat("\nFeatures fitted:", fitted, "| fitted without green tea as reference:",
    length(unique(res_lme$Compound[res_lme$ref_type != "Green"])), "\n")
icc <- res_lme$icc[res_lme$term == "age"]
cat("Between-tea share of residual variance, quartiles:",
    paste(round(quantile(icc, c(.25, .5, .75), na.rm = TRUE), 2), collapse = " / "), "\n")
cat("Wrote", file.path(out_dir, "per_feature_results.csv"), "and per_feature_results_ols.csv\n")
