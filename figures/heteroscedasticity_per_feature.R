# Per-feature Breusch-Pagan tests (Table S3). Run from the repo root; needs lmtest.

args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args) >= 1) args[1] else "tidy_ms_peak_table.csv"
out_dir <- if (length(args) >= 2) args[2] else file.path("figures", "output")

source("feature_models.R")
suppressPackageStartupMessages(library(lmtest))

df <- prepare_feature_data(input)
out <- lapply(split(df, df$Compound), function(d) {
  rownames(d) <- NULL
  if (!has_enough_variation(d)) return(NULL)
  d <- screen_influence(d)
  if (!has_enough_variation(d)) return(NULL)
  d$log_abundance <- log(d$abundance)
  d <- droplevels(d[complete.cases(d[, c("log_abundance", "age", "type", "solvent")]), ])
  if (nlevels(d$type) < 2 || nlevels(d$solvent) < 2) return(NULL)
  fit <- lm(log_abundance ~ age + type + solvent, data = d)
  bp <- tryCatch(suppressWarnings(bptest(fit)), error = function(e) NULL)
  if (is.null(bp)) return(NULL)
  data.frame(Compound = d$Compound[1], bp_statistic = unname(bp$statistic),
             bp_p = unname(bp$p.value), n_obs = nrow(d))
})
res <- do.call(rbind, out)
res$bp_q <- p.adjust(res$bp_p, method = "BH")

cat("Features tested:", nrow(res), "\n")
cat(sprintf("Breusch-Pagan p < 0.05: %d (%.1f%%)\n", sum(res$bp_p < 0.05), 100 * mean(res$bp_p < 0.05)))
cat(sprintf("Breusch-Pagan q < 0.05: %d (%.1f%%)\n", sum(res$bp_q < 0.05), 100 * mean(res$bp_q < 0.05)))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write.csv(res, file.path(out_dir, "bp_per_feature.csv"), row.names = FALSE)
cat("Wrote", file.path(out_dir, "bp_per_feature.csv"), "\n")
