# SI printout: pooled log-linear model diagnostics. Run from the repo root.

suppressPackageStartupMessages({ library(lmtest); library(car) })
source("feature_models.R")
out_dir <- file.path("figures", "output")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out_txt <- file.path(out_dir, "R_output_pooled_model_corrected.txt")

df <- prepare_feature_data("tidy_ms_peak_table.csv")

# as in Rmodelprocessing.qmd
model_lm   <- lm(log(abundance) ~ age + type + solvent, data = df)
model_full <- model_lm
res <- rstudent(model_full)
lev <- hatvalues(model_full)
problem_points <- which(abs(res) > 3 & lev > 2 * mean(lev))
df_clean    <- df[!(rownames(df) %in% names(problem_points)), , drop = FALSE]   # corrected line
model_clean <- lm(log(abundance) ~ age + type + solvent, data = df_clean)
stopifnot(nobs(model_clean) == nobs(model_full) - length(problem_points))

sink(out_txt)
options(width = 80)
cat("## Studentized (Koenker) Breusch-Pagan test\n")
print(bptest(model_lm))
cat("## Model summary\n")
print(summary(model_full))
cat("## Generalized variance inflation factors; last column GVIF^(1/(2*Df))\n")
print(vif(model_full))
cat("\n## Coefficients with all observations ($original) and without the", length(problem_points), "\n")
cat("## observations flagged as potentially influential, |studentized\n")
cat("## residual| > 3 and leverage > 2 x mean ($cleaned). The flagged\n")
cat("## observations are not removed from any other analysis.\n")
print(list(original = summary(model_full)$coef,
           cleaned  = summary(model_clean)$coef))
cat("## Flagged observations by tea type\n")
print(table(droplevels(df[names(problem_points), "type"])))
cat("\n## Largest absolute change in a coefficient:",
    sprintf("%.3f", max(abs(coef(model_clean) - coef(model_full)))), "(natural-log scale)\n\n")
cat("## R-squared and adjusted R-squared (all observations)\n")
print(c(summary(model_full)$r.squared, summary(model_full)$adj.r.squared))
cat("\n## 95% confidence intervals of the coefficients (all observations)\n")
print(confint(model_full, level = 0.95))
sink()

# console: compare with first submission
old_clean <- lm(log(abundance) ~ age + type + solvent, data = df[-problem_points, , drop = FALSE])
removed_old <- setdiff(rownames(df), rownames(df[-problem_points, , drop = FALSE]))
cat("Rows removed by the qmd line that are not flagged:", length(setdiff(removed_old, names(problem_points))),
    "of", length(problem_points), "\n")
cat("$cleaned estimates: first submission vs corrected\n")
print(round(cbind(original = coef(model_full), submitted = coef(old_clean), corrected = coef(model_clean)), 5))
cat("Largest change from $original: first submission", sprintf("%.4f", max(abs(coef(old_clean) - coef(model_full)))),
    "| corrected", sprintf("%.4f", max(abs(coef(model_clean) - coef(model_full)))), "\n")
cat("Written:", out_txt, "\n")
