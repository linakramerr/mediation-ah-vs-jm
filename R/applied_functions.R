## =====================================================================
## applied_functions.R -- helpers for the applied examples
##   * colour palettes
##   * tidying dpasurv effects
##   * joint-model path components from the posterior draws
##   * composite figures (two layouts)
## Packages: dplyr, ggplot2, ggh4x, patchwork (>= 1.3.0 for free()).
## =====================================================================

## ---- palettes: greys for total/direct, colour for the mediated pathway ----
eff_cols  <- c("Total" = "#000000", "Direct" = "#737373", "Indirect" = "#B2182B")
path_cols <- c("Treatment → mediator" = "#6A3D9A",
               "Mediator → outcome"   = "#0072B2")
PATH_LVLS <- names(path_cols)

## ---- dpasurv effect object -> data frame ---------------------------------
tidy_dpa <- function(e, label) {
  data.frame(time     = e$coefs[[1]],
             estimate = e$coefs[[2]],
             lower    = e$lower[[2]],
             upper    = e$upper[[2]],
             effect   = label)
}

## ---- joint-model treatment -> mediator path -------------------------------
## Posterior between-arm difference in the fitted mediator trajectory,
## computed from the joint model's own longitudinal coefficients (betas1)
## and design (terms_FE_noResp, which keeps the original spline knots).
## Only the treatment-dependent terms differ between arms, so the intercept
## and time main effects cancel.
jm_apath <- function(jointfit, ds_long, grid, trt_name, time_var, study) {
  terms_FE <- jointfit$model_info$terms$terms_FE_noResp[[1]]
  lv <- levels(factor(ds_long[[trt_name]]))
  stopifnot(length(lv) == 2)
  nd <- ds_long[rep(1, length(grid)), , drop = FALSE]
  nd[[time_var]] <- grid
  nd[[trt_name]] <- factor(lv[2], levels = lv); X1 <- model.matrix(terms_FE, nd)
  nd[[trt_name]] <- factor(lv[1], levels = lv); X0 <- model.matrix(terms_FE, nd)
  betas <- do.call(rbind, jointfit$mcmc$betas1)
  stopifnot(ncol(betas) == ncol(X1))
  if (!is.null(colnames(betas)) && !identical(colnames(betas), colnames(X1)))
    warning("Column names of betas1 and the design matrix differ; check the order.")
  d <- (X1 - X0) %*% t(betas)                       # grid x posterior draws
  data.frame(time = grid, estimate = rowMeans(d),
             lower = apply(d, 1, quantile, 0.025), upper = apply(d, 1, quantile, 0.975),
             path = PATH_LVLS[1], study = study)
}

## ---- joint-model mediator -> outcome path ---------------------------------
## The association parameter is a single, time-constant log hazard ratio per
## unit mediator; shown as a flat line (hazard ratio) with its credible band.
jm_bpath <- function(jointfit, grid, study) {
  a <- do.call(rbind, jointfit$mcmc$alphas)[, 1]
  data.frame(time = grid, estimate = exp(mean(a)),
             lower = exp(quantile(a, 0.025)), upper = exp(quantile(a, 0.975)),
             path = PATH_LVLS[2], study = study, row.names = NULL)
}

## ---- composite figure, layout 1 -------------------------------------------
##   A: total/direct/indirect for both methods (method rows)
##   B: additive-hazards paths   C: joint-model paths
make_composite <- function(combined, ah_paths, jm_paths, xlab, title,
                           a_lab, b_lab, x_breaks = waiver()) {
  ## Keep an internal generic `path` (drives the colour scale via path_cols)
  ## and add a trial-specific `path_label` used for the facet STRIP text,
  ## e.g. "Prednisone → prothrombin" / "Prothrombin → mortality".
  lab_map <- c("Treatment → mediator" = a_lab, "Mediator → outcome" = b_lab)
  add_labels <- function(d) {
    d$path       <- factor(d$path, levels = c("Treatment → mediator",
                                              "Mediator → outcome"))
    d$path_label <- factor(lab_map[as.character(d$path)], levels = c(a_lab, b_lab))
    d
  }
  ah_paths <- add_labels(transform(ah_paths, path = effect))
  jm_paths <- add_labels(jm_paths)

  ## Panel A: decomposition, both methods (method rows, effect cols, free y)
  pA <- ggplot(combined, aes(time, estimate, colour = effect, fill = effect)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.25, colour = NA) +
    geom_hline(yintercept = 0, linewidth = 1, alpha = 0.25, colour = "gray50") +
    geom_line(linewidth = 1) +
    facet_grid(model ~ effect, scales = "free_y") +
    scale_colour_manual(values = eff_cols) +
    scale_fill_manual(values = eff_cols) +
    labs(x = xlab, y = "Cumulative effect",
         subtitle = "Total, direct, and indirect effects (additive hazards top, joint model bottom)") +
    theme_bw(base_family = "serif") +
    theme(legend.position = "none",
          strip.text = element_text(size = 10, face = "bold"),
          plot.subtitle = element_text(size = 9),
          panel.spacing.x = unit(1, "lines"))   # keeps last/first x labels of adjacent facets apart

  ## Panel B: additive-hazards paths (independent scales)
  pB <- ggplot(ah_paths, aes(time, estimate, colour = path, fill = path)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.20, colour = NA) +
    geom_hline(yintercept = 0, linewidth = 1, alpha = 0.25, colour = "gray50") +
    geom_line(linewidth = 1) +
    ggh4x::facet_grid2(~ path_label, scales = "free", independent = "all") +
    scale_colour_manual(values = path_cols) +
    scale_fill_manual(values = path_cols) +
    labs(x = xlab, y = "Cumulative path effect",
         subtitle = "Additive hazards: treatment→mediator and mediator→outcome (cumulative)") +
    theme_bw(base_family = "serif") +
    theme(legend.position = "none",
          strip.text = element_text(size = 10, face = "bold"),
          plot.subtitle = element_text(size = 9))

  ## Panel C: joint-model paths -- built as TWO separate subplots so each has
  ## its OWN y-axis label (a-path = between-arm mediator difference, linear
  ## scale through 0; b-path = hazard ratio per unit mediator, a constant,
  ## through 1). Both subplots carry a short subtitle so their tops align.
  jm_a <- subset(jm_paths, path == "Treatment → mediator")
  jm_b <- subset(jm_paths, path == "Mediator → outcome")

  pC_a <- ggplot(jm_a, aes(time, estimate, colour = path, fill = path)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.20, colour = NA) +
    geom_hline(yintercept = 0, linewidth = 1, alpha = 0.25, colour = "gray50") +
    geom_line(linewidth = 1) +
    facet_wrap(~ path_label) +
    scale_colour_manual(values = path_cols) +
    scale_fill_manual(values = path_cols) +
    labs(x = xlab, y = "Between-arm mediator difference",
         subtitle = "Joint model — treatment→mediator trajectory") +
    theme_bw(base_family = "serif") +
    theme(legend.position = "none",
          strip.text = element_text(size = 10, face = "bold"),
          plot.subtitle = element_text(size = 9))

  pC_b <- ggplot(jm_b, aes(time, estimate, colour = path, fill = path)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.20, colour = NA) +
    geom_hline(yintercept = 1, linewidth = 1, alpha = 0.25, colour = "gray50") +
    geom_line(linewidth = 1) +
    facet_wrap(~ path_label) +
    scale_colour_manual(values = path_cols) +
    scale_fill_manual(values = path_cols) +
    labs(x = xlab, y = "Hazard ratio per unit mediator",
         subtitle = "Joint model — biomarker→survival association (constant)") +
    theme_bw(base_family = "serif") +
    theme(legend.position = "none",
          strip.text = element_text(size = 10, face = "bold"),
          plot.subtitle = element_text(size = 9))

  ## Manual tags (A/B/C): the C row is two subplots, so auto tag_levels would
  ## label them C and D -- tag only the left C subplot instead.
  ## free(side = "r") releases panel A's right edge from the column alignment, so
  ## its row strips ("Additive hazards" / "Joint model") sit INSIDE the shared
  ## right edge: strip outer edge = outer edge of panels B and C.
  ## Requires patchwork >= 1.3.0.
  (free(pA + labs(tag = "A"), type = "panel", side = "r") /
      (pB + labs(tag = "B")) /
      ((pC_a + labs(tag = "C")) | pC_b)) +
    plot_layout(heights = c(2, 1, 1)) +
    plot_annotation(title = title,
                    theme = theme(plot.title = element_text(family = "serif",
                                                            face = "bold", size = 13))) &
    theme(plot.tag = element_text(face = "bold", family = "serif")) &
    scale_x_continuous(breaks = x_breaks)   # applied to every panel (title kept from labs)
}

## ---- composite figure, layout 2 -------------------------------------------
##   left column: additive hazards (A: decomposition, B: paths)
##   right column: joint model     (C: decomposition, D: paths)
make_composite_by_method <- function(combined, ah_paths, jm_paths, xlab, title,
                                     a_lab, b_lab, x_breaks = waiver()) {

  ## trial-specific strip labels; generic `path` still drives the colours
  lab_map <- c("Treatment → mediator" = a_lab, "Mediator → outcome" = b_lab)
  add_labels <- function(d) {
    d$path       <- factor(d$path, levels = c("Treatment → mediator",
                                              "Mediator → outcome"))
    d$path_label <- factor(lab_map[as.character(d$path)], levels = c(a_lab, b_lab))
    d
  }
  ah_paths <- add_labels(transform(ah_paths, path = effect))
  jm_paths <- add_labels(jm_paths)

  base_theme <- theme_bw(base_family = "serif") +
    theme(legend.position = "none",
          strip.text      = element_text(size = 10, face = "bold"),
          plot.title      = element_text(size = 12, face = "bold"),
          plot.subtitle   = element_text(size = 9),
          panel.spacing.x = unit(1, "lines"))

  ## Top row: decomposition for ONE method (effects in columns, shared y)
  decomp_plot <- function(method, ylab, title, subtitle) {
    ggplot(subset(combined, model == method),
           aes(time, estimate, colour = effect, fill = effect)) +
      geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.25, colour = NA) +
      geom_hline(yintercept = 0, linewidth = 1, alpha = 0.25, colour = "gray50") +
      geom_line(linewidth = 1) +
      facet_grid(. ~ effect) +
      scale_colour_manual(values = eff_cols) +
      scale_fill_manual(values = eff_cols) +
      labs(x = xlab, y = ylab, title = title, subtitle = subtitle) +
      base_theme
  }

  pA <- decomp_plot("Additive hazards", "Cumulative hazard difference",
                    "Additive hazards",
                    "Total, direct, and indirect effects")
  pC <- decomp_plot("Joint model", "Cumulative risk difference",
                    "Joint model",
                    "Total, direct, and indirect effects")

  ## Bottom left: additive-hazards paths (independent scales)
  pB <- ggplot(ah_paths, aes(time, estimate, colour = path, fill = path)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.20, colour = NA) +
    geom_hline(yintercept = 0, linewidth = 1, alpha = 0.25, colour = "gray50") +
    geom_line(linewidth = 1) +
    ggh4x::facet_grid2(~ path_label, scales = "free", independent = "all") +
    scale_colour_manual(values = path_cols) +
    scale_fill_manual(values = path_cols) +
    labs(x = xlab, y = "Cumulative path effect",
         subtitle = "Treatment→mediator and mediator→outcome paths (cumulative)") +
    base_theme

  ## Bottom right: joint-model paths, two subplots so each has its own y label
  jm_a <- subset(jm_paths, path == "Treatment → mediator")
  jm_b <- subset(jm_paths, path == "Mediator → outcome")

  pD_a <- ggplot(jm_a, aes(time, estimate, colour = path, fill = path)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.20, colour = NA) +
    geom_hline(yintercept = 0, linewidth = 1, alpha = 0.25, colour = "gray50") +
    geom_line(linewidth = 1) +
    facet_wrap(~ path_label) +
    scale_colour_manual(values = path_cols) +
    scale_fill_manual(values = path_cols) +
    labs(x = xlab, y = "Between-arm mediator difference",
         subtitle = "Treatment→mediator trajectory") +
    base_theme

  pD_b <- ggplot(jm_b, aes(time, estimate, colour = path, fill = path)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.20, colour = NA) +
    geom_hline(yintercept = 1, linewidth = 1, alpha = 0.25, colour = "gray50") +
    geom_line(linewidth = 1) +
    facet_wrap(~ path_label) +
    scale_colour_manual(values = path_cols) +
    scale_fill_manual(values = path_cols) +
    labs(x = xlab, y = "Hazard ratio per unit mediator",
         subtitle = "Biomarker→survival association (constant)") +
    base_theme

  ## One flat grid so rows and column edges align across both methods:
  ##   AABB    A = AH decomposition    B = JM decomposition
  ##   CCDE    C = AH paths            D, E = JM paths
  design <- "
    AABB
    CCDE
  "
  wrap_plots(A = pA + labs(tag = "A"),
             B = pC + labs(tag = "C"),
             C = pB + labs(tag = "B"),
             D = pD_a + labs(tag = "D"),
             E = pD_b,
             design = design) +
    plot_layout(heights = c(1, 1)) +
    plot_annotation(title = title,
                    theme = theme(plot.title = element_text(family = "serif",
                                                            face = "bold", size = 13))) &
    theme(plot.tag = element_text(face = "bold", family = "serif")) &
    scale_x_continuous(breaks = x_breaks)
}
