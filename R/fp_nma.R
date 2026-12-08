# Frequentist fractional polynomial network meta-analysis (FP-NMA) with
# variable powers, estimated by profile likelihood.
#
# Model (second-order FP, fixed study and treatment effects)
#   log h_jk(t) = (beta0_k + gamma0_j) + (beta1_k + gamma1_j) f1(t) + (beta2_k + gamma2_j) f2(t)
#   with beta._1 = 0 for the reference treatment, and FP terms in Box-Cox form
#     f(t; p) = (t^p - 1) / p (p != 0),  log(t) (p = 0);
#     repeated powers (p1 = p2 = p): f1 = f(t; p), f2 = d f(t; p) / dp.
#   This spans the same functions as the conventional t^p, log(t), t^p log(t)
#   (same likelihood and curves) but keeps the coefficients well conditioned.
#   Intercepts (beta0, gamma0) are log-hazards at t = 1 month.
#
# Likelihood (exact times)
#   Within each treatment-by-study arm the distinct observed times are the
#   integration nodes; the cumulative hazard is the trapezoidal rule over the
#   nodes, with a constant hazard on (0, first node]. For fixed powers the
#   log-likelihood equals, up to a constant, a Poisson log-likelihood over the
#   nodes (events D_m, offset log W_m from the trapezoid weights). It is
#   therefore concave in the coefficients, and IRLS returns the global
#   coefficient optimum. The powers are then found by maximising the profile
#   log-likelihood over [-B, B]^2 (dense grid, then L-BFGS-B from several
#   separated seeds).

# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------
prepare_dataset <- function(dat, ds) {
  df <- dat[dat$dataset == ds, ]
  trt_levels   <- unique(df[order(df$tx), "treatment"])
  study_levels <- unique(df[order(df$s), "study"])
  list(name = ds, df = df, K = length(trt_levels), S = length(study_levels),
       trt_levels = trt_levels, study_levels = study_levels,
       nodes = build_nodes(df))
}

# Node-level representation of the exact-time likelihood (power independent)
build_nodes <- function(df) {
  arms <- split(df, list(df$tx, df$s), drop = TRUE)
  do.call(rbind, lapply(arms, function(a) {
    u <- sort(unique(a$time_months)); m <- length(u)
    node <- match(a$time_months, u)
    n_l  <- tabulate(node, m)                   # subjects whose time is node l
    D    <- tabulate(node[a$event == 1], m)     # events at node l
    Nge  <- rev(cumsum(rev(n_l)))               # subjects with time >= node l
    dt   <- c(u[1L], diff(u))
    W <- numeric(m)
    if (m == 1L) {
      W[1L] <- u[1L] * n_l[1L]
    } else {
      W[1L] <- u[1L] * Nge[1L] + 0.5 * dt[2L] * Nge[2L]
      for (q in 2L:m)
        W[q] <- 0.5 * dt[q] * Nge[q] + (if (q < m) 0.5 * dt[q + 1L] * Nge[q + 1L] else 0)
    }
    data.frame(u = u, D = D, W = W, k = a$tx[1L], j = a$s[1L])
  }))
}

# ---------------------------------------------------------------------------
# Model
# ---------------------------------------------------------------------------
# Box-Cox form of the FP terms. Because every arm has its own intercept, the
# column space (and so the likelihood and fitted curves) is identical to the
# conventional t^p form; only the coefficients change. The Box-Cox form is
# continuous in p, reduces to log(t) at p = 0, and avoids the near-collinearity
# of t^p with the intercept when p is close to 0.
fp_basis <- function(t, p) if (abs(p) < 1e-12) log(t) else (t^p - 1) / p

# Derivative of the Box-Cox term with respect to p: the repeated-power term.
# Spans the same space as t^p log(t); limit (log t)^2 / 2 at p = 0.
fp_basis_dp <- function(t, p) {
  lt <- log(t)
  if (abs(p) < 1e-4) lt^2 / 2 + p * lt^3 / 6 + p^2 * lt^4 / 24
  else (t^p * lt - (t^p - 1) / p) / p
}

fp_terms <- function(t, p1, p2) {
  f1 <- fp_basis(t, p1)
  f2 <- if (abs(p2 - p1) < 1e-12) fp_basis_dp(t, p1) else fp_basis(t, p2)
  list(f1 = f1, f2 = f2)
}

# Coefficient layout: beta0[2..K], beta1[2..K], beta2[2..K], gamma0[1..S], gamma1[1..S], gamma2[1..S]
design <- function(nd, K, S, p1, p2) {
  f <- fp_terms(nd$u, p1, p2)
  TX <- outer(nd$k, 2:K, "==") * 1
  SX <- outer(nd$j, 1:S, "==") * 1
  cbind(TX, TX * f$f1, TX * f$f2, SX, SX * f$f1, SX * f$f2)
}

coef_names <- function(trt_levels, study_levels) {
  tx <- trt_levels[-1]
  c(paste0("beta0 (", tx, ")"), paste0("beta1 (", tx, ")"), paste0("beta2 (", tx, ")"),
    paste0("gamma0 (", study_levels, ")"), paste0("gamma1 (", study_levels, ")"),
    paste0("gamma2 (", study_levels, ")"))
}

loglik_nodes <- function(nd, eta) sum(nd$D * eta - nd$W * exp(eta))

# Global coefficient optimum at fixed powers (IRLS), with Fisher-information covariance
fit_at <- function(nd, K, S, p1, p2, vcov = TRUE) {
  X <- design(nd, K, S, p1, p2)
  f <- tryCatch(suppressWarnings(
         glm.fit(X, nd$D, offset = log(nd$W), family = poisson(), intercept = FALSE,
                 control = glm.control(epsilon = 1e-12, maxit = 200))),
       error = function(e) NULL)
  if (is.null(f) || any(is.na(f$coefficients)))
    return(list(ll = NA_real_, converged = FALSE))
  eta <- drop(X %*% f$coefficients)
  V <- if (vcov) tryCatch(solve(crossprod(X * sqrt(nd$W * exp(eta)))),
                          error = function(e) NULL) else NULL
  list(coef = f$coefficients, vcov = V, ll = loglik_nodes(nd, eta),
       converged = f$converged, p1 = p1, p2 = p2)
}

# Snap powers onto the FP conventions (zero, repeated) within a tolerance
snap_powers <- function(p, tol) {
  p <- sort(p)
  p[abs(p) < tol] <- 0
  if (abs(p[2] - p[1]) < tol) p[2] <- p[1]
  p
}

# ---------------------------------------------------------------------------
# Estimation
# ---------------------------------------------------------------------------
profile_grid <- function(prep, bound = 3, step = 0.05) {
  g <- round(seq(-bound, bound, by = step), 10)
  grid <- expand.grid(p1 = g, p2 = g)
  grid <- grid[grid$p2 >= grid$p1, ]            # power order is arbitrary
  res <- t(vapply(seq_len(nrow(grid)), function(i) {
    f <- fit_at(prep$nodes, prep$K, prep$S, grid$p1[i], grid$p2[i], vcov = FALSE)
    c(f$ll, f$converged) }, numeric(2)))
  grid$ll <- res[, 1]; grid$converged <- as.logical(res[, 2])
  grid
}

# Marginal profile-likelihood CI (chi-square 1 df) from a profile curve
profile_ci <- function(x, pl, xhat, llmax, level = 0.95) {
  thr <- llmax - qchisq(level, 1) / 2
  o <- order(x); x <- x[o]; pl <- pl[o]
  inside <- which(pl >= thr)
  interp <- function(i, j) x[i] + (thr - pl[i]) * (x[j] - x[i]) / (pl[j] - pl[i])
  lo <- if (min(inside) > 1) interp(min(inside) - 1, min(inside)) else x[1]
  hi <- if (max(inside) < length(x)) interp(max(inside), max(inside) + 1) else x[length(x)]
  c(lower = min(lo, xhat), upper = max(hi, xhat),
    at_box = (min(inside) == 1) || (max(inside) == length(x)))
}

fit_fp_nma <- function(prep, bound = 3, step = 0.05, n_seeds = 5, fixed_powers = c(-1, 1)) {
  nd <- prep$nodes; K <- prep$K; S <- prep$S
  t0 <- Sys.time()
  grid <- profile_grid(prep, bound, step)
  ok <- grid[grid$converged & !is.na(grid$ll), ]

  negprof <- function(p) {
    p <- snap_powers(p, 1e-6)
    v <- fit_at(nd, K, S, p[1], p[2], vcov = FALSE)$ll
    if (is.na(v)) 1e10 else -v
  }
  top <- ok[order(-ok$ll), ]; seeds <- list()
  for (i in seq_len(nrow(top))) {
    cand <- c(top$p1[i], top$p2[i])
    if (all(vapply(seeds, function(z) sum(abs(z - cand)) > 0.5, logical(1))))
      seeds <- c(seeds, list(cand))
    if (length(seeds) == n_seeds) break
  }
  opts <- lapply(seeds, function(st) optim(st, negprof, method = "L-BFGS-B",
                                           lower = c(-bound, -bound), upper = c(bound, bound)))
  vals <- vapply(opts, `[[`, numeric(1), "value")
  ph <- snap_powers(opts[[which.min(vals)]]$par, 1e-3)

  var_fit   <- fit_at(nd, K, S, ph[1], ph[2])
  fixed_fit <- fit_at(nd, K, S, fixed_powers[1], fixed_powers[2])

  pts <- rbind(ok[, c("p1", "p2", "ll")], data.frame(p1 = ph[1], p2 = ph[2], ll = var_fit$ll))
  m1 <- aggregate(ll ~ p1, data = pts, FUN = max)
  m2 <- aggregate(ll ~ p2, data = pts, FUN = max)
  ci1 <- profile_ci(m1$p1, m1$ll, ph[1], var_fit$ll)
  ci2 <- profile_ci(m2$p2, m2$ll, ph[2], var_fit$ll)

  k_fix <- length(fixed_fit$coef); k_var <- k_fix + 2
  lr <- 2 * (var_fit$ll - fixed_fit$ll)
  list(prep = prep, bound = bound, grid = grid, seeds = seeds,
       seed_ll = -vals, powers = ph,
       fixed = fixed_fit, variable = var_fit, fixed_powers = fixed_powers,
       power_ci = rbind(p1 = ci1, p2 = ci2),
       comparison = data.frame(
         dataset = prep$name, n = nrow(prep$df), events = sum(prep$df$event),
         fixed_ll = fixed_fit$ll, fixed_k = k_fix, fixed_aic = -2 * fixed_fit$ll + 2 * k_fix,
         var_ll = var_fit$ll, var_k = k_var, var_aic = -2 * var_fit$ll + 2 * k_var,
         lr = lr, lr_df = 2, lr_p = pchisq(lr, 2, lower.tail = FALSE),
         dAIC_fixed_minus_var = (-2 * fixed_fit$ll + 2 * k_fix) - (-2 * var_fit$ll + 2 * k_var)),
       seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}

# Profile log-likelihood at any given powers (e.g. to locate published estimates)
profile_ll_at <- function(fit, p1, p2)
  fit_at(fit$prep$nodes, fit$prep$K, fit$prep$S, p1, p2, vcov = FALSE)$ll

coef_table <- function(fit, which = c("fixed", "variable")) {
  which <- match.arg(which); f <- fit[[which]]
  se <- sqrt(diag(f$vcov))
  data.frame(parameter = coef_names(fit$prep$trt_levels, fit$prep$study_levels),
             estimate = f$coef, se = se,
             lower = f$coef - qnorm(0.975) * se, upper = f$coef + qnorm(0.975) * se,
             row.names = NULL)
}

# ---------------------------------------------------------------------------
# Predictions
# ---------------------------------------------------------------------------
# Survival and hazard by arm on a fine time grid (trapezoidal cumulative hazard)
predict_curves <- function(fit, which = c("fixed", "variable"), t_max, step = 0.25) {
  which <- match.arg(which); f <- fit[[which]]
  K <- fit$prep$K; S <- fit$prep$S; b <- f$coef; nt <- K - 1L
  b0 <- c(0, b[1:nt]); b1 <- c(0, b[nt + 1:nt]); b2 <- c(0, b[2 * nt + 1:nt])
  g0 <- b[3 * nt + 1:S]; g1 <- b[3 * nt + S + 1:S]; g2 <- b[3 * nt + 2 * S + 1:S]
  u <- seq(step, t_max, by = step); m <- length(u)
  fb <- fp_terms(u, f$p1, f$p2)
  out <- list()
  for (k in seq_len(K)) for (j in seq_len(S)) {
    lh <- (b0[k] + g0[j]) + (b1[k] + g1[j]) * fb$f1 + (b2[k] + g2[j]) * fb$f2
    h <- exp(lh)
    H <- cumsum(c(u[1L] * h[1L], 0.5 * step * (h[-1L] + h[-m])))
    out[[length(out) + 1L]] <- data.frame(
      time = c(0, u), survival = c(1, exp(-H)), hazard = c(NA, h),
      treatment = fit$prep$trt_levels[k], study = fit$prep$study_levels[j])
  }
  do.call(rbind, out)
}
