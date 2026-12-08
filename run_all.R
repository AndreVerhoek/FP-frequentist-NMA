# Reproduces every table and figure of the paper from the pseudo-IPD.
# Run from the repository root:   Rscript run_all.R
# Requires R (>= 4.1) with ggplot2 and survival. Runtime: about 1-2 minutes per dataset.

suppressPackageStartupMessages({ library(ggplot2); library(survival) })
source("R/fp_nma.R")
source("R/plots.R")

dir.create("results/tables",  showWarnings = FALSE, recursive = TRUE)
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("results/fits",    showWarnings = FALSE, recursive = TRUE)

dat <- read.csv("data/fp_nma_pseudo_ipd.csv", stringsAsFactors = FALSE)

DATASETS <- c("mNSCLC", "mPC", "eBC")
HORIZON  <- c(mNSCLC = 240, mPC = 180, eBC = 240)   # extrapolation horizon (months)
BOUND    <- 3                                       # |p| <= 3 (Royston-Altman range)
STEP     <- 0.05                                    # profile grid resolution
# Bayesian variable-power posterior means from the earlier
# (published Bayesian variable-power FP-NMA cited in the paper), for comparison only
BAYES    <- list(mNSCLC = c(-0.79, 0.24), mPC = c(-1.63, -0.75), eBC = c(-0.74, 0.33))
RA_SET   <- c(-2, -1, -0.5, 0, 0.5, 1, 2, 3)        # Royston-Altman powers

comparison <- list(); powers <- list(); ra_best <- list()
for (i in seq_along(DATASETS)) {
  ds <- DATASETS[i]
  cat(sprintf("\n=== %s ===\n", ds))
  prep <- prepare_dataset(dat, ds)
  fit  <- fit_fp_nma(prep, bound = BOUND, step = STEP)
  saveRDS(fit, file.path("results/fits", paste0("fit_", ds, ".rds")))

  # --- model comparison and powers
  comparison[[ds]] <- transform(fit$comparison, seconds = round(fit$seconds, 1),
                                seed_ll_range = diff(range(fit$seed_ll)))
  b <- BAYES[[ds]]; ll_b <- profile_ll_at(fit, b[1], b[2])
  powers[[ds]] <- data.frame(
    dataset = ds,
    p1 = fit$powers[1], p1_lower = fit$power_ci["p1", "lower"], p1_upper = fit$power_ci["p1", "upper"],
    p2 = fit$powers[2], p2_lower = fit$power_ci["p2", "lower"], p2_upper = fit$power_ci["p2", "upper"],
    repeated = fit$powers[1] == fit$powers[2],
    on_bound = any(abs(fit$powers) >= BOUND - 1e-3),
    bayes_p1 = b[1], bayes_p2 = b[2],
    bayes_deviance = 2 * (fit$variable$ll - ll_b),
    bayes_in_joint_95 = 2 * (fit$variable$ll - ll_b) < qchisq(0.95, 2),
    fixed_deviance = fit$comparison$lr,
    fixed_in_joint_95 = fit$comparison$lr < qchisq(0.95, 2))

  # --- best of the 36 Royston-Altman fixed-power pairs (classic grid search)
  ra <- expand.grid(p1 = RA_SET, p2 = RA_SET); ra <- ra[ra$p2 >= ra$p1, ]
  ra$ll <- vapply(seq_len(nrow(ra)), function(r) profile_ll_at(fit, ra$p1[r], ra$p2[r]), numeric(1))
  ra <- ra[order(-ra$ll), ]
  write.csv(ra, file.path("results/tables", paste0("royston_altman_36_", ds, ".csv")), row.names = FALSE)
  ra_best[[ds]] <- data.frame(dataset = ds, p1 = ra$p1[1], p2 = ra$p2[1], ll = ra$ll[1])

  # --- coefficient tables (supplement)
  write.csv(rbind(transform(coef_table(fit, "fixed"), model = "fixed"),
                  transform(coef_table(fit, "variable"), model = "variable")),
            file.path("results/tables", paste0("coefficients_", ds, ".csv")), row.names = FALSE)
  write.csv(fit$grid, file.path("results/tables", paste0("profile_grid_", ds, ".csv")), row.names = FALSE)

  # --- figures
  w <- 7.48                                           # 190 mm, double column
  save_figure(plot_survival(fit, HORIZON[[ds]]),
              file.path("results/figures", sprintf("Figure%d_%s", i, ds)), w, 4.0)
  save_figure(plot_survival(fit, max(prep$df$time_months)),
              file.path("results/figures", sprintf("followup_%s", ds)), w, 4.0)
  save_figure(plot_hazard(fit, HORIZON[[ds]]),
              file.path("results/figures", sprintf("hazard_%s", ds)), w, 4.0)
  save_figure(plot_profile(fit, bayes = BAYES[[ds]]),
              file.path("results/figures", sprintf("profile_%s", ds)), 6.0, 4.6)

  print(fit$comparison[, c("fixed_ll", "var_ll", "lr", "lr_p", "dAIC_fixed_minus_var")], row.names = FALSE)
  cat(sprintf("powers: p1 = %.3f [%.2f, %.2f], p2 = %.3f [%.2f, %.2f]; seeds agree to %.1e; %.0f s\n",
              fit$powers[1], fit$power_ci["p1", "lower"], fit$power_ci["p1", "upper"],
              fit$powers[2], fit$power_ci["p2", "lower"], fit$power_ci["p2", "upper"],
              diff(range(fit$seed_ll)), fit$seconds))
}

write.csv(do.call(rbind, comparison), "results/tables/model_comparison.csv", row.names = FALSE)
write.csv(do.call(rbind, powers),     "results/tables/power_estimates.csv",  row.names = FALSE)
write.csv(do.call(rbind, ra_best),    "results/tables/royston_altman_best.csv", row.names = FALSE)

# --- Sensitivity: mPC on the two-trial network of the Bayesian companion analysis
# (ARCHES and TITAN only; the main analysis also includes STAMPEDE). Supplementary Table S4.
cat("
=== mPC, ARCHES + TITAN only ===
")
sub <- dat[dat$dataset == "mPC" & dat$study %in% c("ARCHES", "TITAN"), ]
sub$dataset <- "mPC_two_trial"
sub$s  <- as.integer(factor(sub$study, levels = c("ARCHES", "TITAN")))
sub$tx <- match(sub$treatment, unique(sub[order(sub$tx), "treatment"]))   # control stays tx 1
fit2 <- fit_fp_nma(prepare_dataset(sub, "mPC_two_trial"), bound = BOUND, step = STEP)
b <- BAYES[["mPC"]]
write.csv(data.frame(
  network = "ARCHES + TITAN", n = nrow(sub), events = sum(sub$event),
  p1 = fit2$powers[1], p1_lower = fit2$power_ci["p1", "lower"], p1_upper = fit2$power_ci["p1", "upper"],
  p2 = fit2$powers[2], p2_lower = fit2$power_ci["p2", "lower"], p2_upper = fit2$power_ci["p2", "upper"],
  fixed_ll = fit2$comparison$fixed_ll, var_ll = fit2$comparison$var_ll,
  dAIC_fixed_minus_var = fit2$comparison$dAIC_fixed_minus_var, lr_p = fit2$comparison$lr_p,
  bayes_deviance = 2 * (fit2$variable$ll - profile_ll_at(fit2, b[1], b[2]))),
  "results/tables/mpc_two_trial.csv", row.names = FALSE)
print(read.csv("results/tables/mpc_two_trial.csv"))

writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")
cat("\nDone. Results in results/\n")
