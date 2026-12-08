# Figures: survival fit and extrapolation, hazard, and profile likelihood surface.

TREATMENT_COLOURS <- c(
  "Placebo" = "#4D4D4D", "ABCP" = "#3AB54D", "Nivo+Ipi" = "#F79F1F", "Pembro" = "#993AB5",
  "Abiraterone" = "#E84033", "Apalutamide" = "#00B4D8", "Enzalutamide" = "#0D4F99",
  "Bev" = "#2EC4B6", "Carbo" = "#FF6B6B", "P+C" = "#FFBF69", "P+C+V" = "#8AC926")

fmt_power <- function(p) {
  s <- formatC(p, format = "f", digits = 2)
  s <- sub("\\.?0+$", "", s)                    # -1.00 -> -1, 0.50 -> 0.5
  gsub("-", "−", s)
}
model_labels <- function(fit) {
  fp <- fit$fixed_powers; ph <- fit$powers
  fixed <- sprintf("Fixed powers (p1 = %s, p2 = %s)", fmt_power(fp[1]), fmt_power(fp[2]))
  var <- if (ph[1] == ph[2])
    sprintf("Variable powers (p1 = p2 = %s)", fmt_power(ph[1])) else
    sprintf("Variable powers (p1 = %s, p2 = %s)", fmt_power(ph[1]), fmt_power(ph[2]))
  c(fixed = fixed, variable = var)
}

arm_km <- function(df) {
  do.call(rbind, lapply(split(df, list(df$tx, df$s), drop = TRUE), function(a) {
    k <- survival::survfit(survival::Surv(time_months, event) ~ 1, data = a)
    data.frame(time = c(0, k$time), survival = c(1, k$surv),
               treatment = a$treatment[1], study = a$study[1])
  }))
}

journal_theme <- function(base_size = 9) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(legend.position = "bottom", legend.box = "vertical",
                   legend.box.just = "center", legend.spacing.y = grid::unit(2, "pt"),
                   legend.margin = ggplot2::margin(2, 0, 0, 0),
                   legend.key.width = grid::unit(22, "pt"),
                   legend.text = ggplot2::element_text(size = base_size - 1),
                   plot.margin = ggplot2::margin(4, 8, 2, 4),
                   panel.spacing.x = grid::unit(10, "pt"),
                   strip.background = ggplot2::element_rect(fill = "grey90"))
}

curve_data <- function(fit, t_max) {
  lab <- model_labels(fit)
  arms <- unique(fit$prep$df[, c("study", "treatment")])
  cv <- rbind(transform(predict_curves(fit, "fixed", t_max), model = lab[["fixed"]]),
              transform(predict_curves(fit, "variable", t_max), model = lab[["variable"]]))
  cv <- merge(cv, arms)                                   # observed arms only
  cv$model <- factor(cv$model, levels = unname(lab))
  cv$study <- factor(cv$study, levels = fit$prep$study_levels)
  cv
}

followup_lines <- function(fit) {
  fu <- aggregate(time_months ~ study, data = fit$prep$df, FUN = max)
  fu$study <- factor(fu$study, levels = fit$prep$study_levels)
  fu
}

# Survival: KM (steps) and fitted curves to `t_max`; dotted line = end of each study's follow-up
plot_survival <- function(fit, t_max, base_size = 9) {
  library(ggplot2)
  cv <- curve_data(fit, t_max)
  km <- arm_km(fit$prep$df); km$study <- factor(km$study, levels = fit$prep$study_levels)
  cols <- TREATMENT_COLOURS[names(TREATMENT_COLOURS) %in% unique(fit$prep$df$treatment)]
  ggplot() +
    geom_vline(data = followup_lines(fit), aes(xintercept = time_months),
               linetype = "dotted", colour = "grey40") +
    geom_step(data = km, aes(time, survival, colour = treatment), linewidth = 0.45, alpha = 0.65) +
    geom_line(data = cv, aes(time, survival, colour = treatment, linetype = model), linewidth = 0.6) +
    facet_wrap(~ study, nrow = 1) +
    scale_colour_manual(values = cols, name = "Treatment") +
    scale_linetype_manual(values = c("solid", "dashed"), name = NULL) +
    scale_x_continuous(breaks = seq(0, t_max, by = if (t_max > 150) 60 else 12),
                       limits = c(0, t_max), expand = c(0.01, 0)) +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    labs(x = "Time (months)", y = "Survival probability") +
    guides(colour = guide_legend(nrow = 1, order = 1), linetype = guide_legend(nrow = 1, order = 2)) +
    journal_theme(base_size)
}

plot_hazard <- function(fit, t_max, base_size = 9) {
  library(ggplot2)
  cv <- curve_data(fit, t_max); cv <- cv[cv$time > 0 & cv$hazard > 1e-6, ]
  cols <- TREATMENT_COLOURS[names(TREATMENT_COLOURS) %in% unique(fit$prep$df$treatment)]
  ggplot(cv, aes(time, hazard, colour = treatment, linetype = model)) +
    geom_vline(data = followup_lines(fit), aes(xintercept = time_months),
               linetype = "dotted", colour = "grey40") +
    geom_line(linewidth = 0.6) + facet_wrap(~ study, nrow = 1) +
    scale_y_log10() +
    scale_colour_manual(values = cols, name = "Treatment") +
    scale_linetype_manual(values = c("solid", "dashed"), name = NULL) +
    scale_x_continuous(breaks = seq(0, t_max, by = if (t_max > 150) 60 else 12)) +
    labs(x = "Time (months)", y = "Hazard per month (log scale)") +
    guides(colour = guide_legend(nrow = 1, order = 1), linetype = guide_legend(nrow = 1, order = 2)) +
    journal_theme(base_size)
}

# Profile log-likelihood surface over (p1, p2), p1 <= p2
plot_profile <- function(fit, bayes = NULL, cap = 40, base_size = 9) {
  library(ggplot2)
  g <- fit$grid[fit$grid$converged & !is.na(fit$grid$ll), ]
  g$dev <- pmin(2 * (fit$variable$ll - g$ll), cap)
  pts <- data.frame(p1 = fit$powers[1], p2 = fit$powers[2], what = "Maximum likelihood")
  pts <- rbind(pts, data.frame(p1 = fit$fixed_powers[1], p2 = fit$fixed_powers[2], what = "Fixed powers (−1, 1)"))
  if (!is.null(bayes))
    pts <- rbind(pts, data.frame(p1 = min(bayes), p2 = max(bayes), what = "Bayesian posterior mean"))
  ggplot(g, aes(p1, p2)) +
    geom_raster(aes(fill = dev)) +
    geom_contour(aes(z = dev), breaks = qchisq(0.95, 2), colour = "white", linewidth = 0.5) +
    geom_contour(aes(z = dev), breaks = c(10, 20, 30), colour = "white", linewidth = 0.2, alpha = 0.7) +
    geom_point(data = pts, aes(shape = what), size = 2.2, colour = "black", fill = "white") +
    scale_shape_manual(values = c(21, 4, 24), name = NULL) +
    scale_fill_viridis_c(direction = -1, limits = c(0, cap),
                         name = sprintf("Deviance from\nmaximum (capped\nat %d)", cap)) +
    coord_equal(expand = FALSE) +
    labs(x = "p1 (smaller power)", y = "p2 (larger power)") +
    theme_bw(base_size = base_size) +
    theme(legend.position = "right")
}

save_figure <- function(p, file_stub, width, height) {
  ggplot2::ggsave(paste0(file_stub, ".pdf"), p, width = width, height = height, device = grDevices::cairo_pdf)
  ggplot2::ggsave(paste0(file_stub, ".png"), p, width = width, height = height, dpi = 300)
}
