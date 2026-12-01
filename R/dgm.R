## =====================================================================
## dgm.R -- data-generating mechanisms for the simulation study
##
## Direction of effects (mirrors ARMA: low tidal volume lowers IL-6, and
## higher IL-6 increases the hazard of death):
##   * treatment LOWERS the mediator:      A_M = 1 shifts M(t) by -g(t)
##   * higher mediator increases hazard:   alpha > 0
##   * direct effect of treatment:         eta < 0 (protective)
##   => treatment lowers mortality, mostly through the mediator.
##
## Two data-generating mechanisms (DGMs) share one mediator model and
## differ only in how treatment and mediator enter the hazard:
##
##   additive        h(t) = h0(t) + alpha * M(t) + eta * A_D
##   multiplicative  h(t) = h0(t) * exp(alpha * M(t) + eta * A_D)
##
## Mediator:  M(t) = beta0 + b0 + (beta1 + b1) t + med_sign * A_M * g_shape(t)
##   with subject random effects (b0, b1) ~ N(0, Sigma_b), g_shape(t) >= 0,
##   and one of three post-window shapes of the treatment effect on the
##   mediator: sustained, plateaued, reversed (identical up to day w_short).
##
## Calibration: for each shape and DGM, (alpha, eta) are solved so that, on
## the cumulative RISK-DIFFERENCE scale at day tstar and using the SAME
## sequential decomposition that is scored (below), the total effect equals
## rd_target (negative = benefit) and the indirect effect is pm_target of it.
##
## Scoring truths use the SEQUENTIAL decomposition, so Direct + Indirect =
## Total exactly, matching jm_mediate():
##   Direct   = F(A_D = 1, A_M = 0) - F(0, 0)
##   Indirect = F(1, 1)             - F(A_D = 1, A_M = 0)
##   additive hazards (AH): cumulative-hazard scale
##   joint model (JM):      cumulative-risk-difference scale
## Effects are treatment minus control, so all true effects are negative.
##
## Built-in checks (setup_dgm() stops if any fails):
##   1. calibration reached its targets (PM and total RD)
##   2. every true effect has the intended sign (benefit)
##   3. the additive hazard stays positive (share of simulated subjects whose
##      hazard would fall below 0 under any intervention <= floor_tol)
##   4. closed-form AH truth equals the g-computation truth
##   5. Direct + Indirect = Total for both scales
##   6. Monte Carlo and discretisation error of the truths (independent
##      grid with another seed and half the time step; reported)
##
## Other design choices:
##   * event times are continuous (not snapped to the simulation grid), so
##     there are no tied deaths, in particular none tied with administrative
##     censoring at t_max (ties there break timereg/dpasurv at day 28);
##   * integrals use the trapezoidal rule;
##   * observation windows include their end point (short window: days 0-7).
##
## Time unit throughout: days.
## This file only defines objects; it does not run anything when sourced.
## =====================================================================

SHAPES   <- c("sustained", "plateaued", "reversed")
EFF_LVLS <- c("Total", "Direct", "Indirect")

## ---------------------------------------------------------------------
## 1. Parameters
## ---------------------------------------------------------------------
default_par <- function(n = 400) {
  list(
    beta0 = 0, beta1 = 0,                 # mediator intercept / slope (fixed)
    kappa = 0.10,                         # amplitude: slope of |treatment effect| up to w_short
    med_sign = -1,                        # treatment LOWERS the mediator
    direct_sign = -1,                     # direct effect of treatment is protective
    sd_int = 0.7, sd_slope = 0.02, rho_b = 0.0,   # random effects
    sd_eps = 0.10,                        # measurement error
    wb_shape = 1.0, wb_scale = 55,        # Weibull baseline hazard (shape 1 = constant)
    sat_sustained = 0.10, sat_plateaued = 0.40, turn_reversed = 0.06,  # shape parameters
                                          # (turn_reversed is relative to kappa, so the
                                          #  shapes do not change when kappa changes)
    t_max = 28,
    schedule = c(0, 1, 2, 3, 5, 7, 10, 14, 21, 28),  # planned measurement days
    w_short = 7, w_full = 28,             # mediator observation windows (inclusive)
    cens_max = 45,                        # censoring ~ Uniform(0, cens_max), capped at t_max
    tstar = 28,                           # evaluation time
    floor_tol = 1e-4,                     # max share of subjects with a floored additive hazard
    n = n
  )
}

## calibration grid settings
## Integrals use the trapezoidal rule, so dt = 0.1 is accurate (the check in
## setup_dgm() recomputes the truths with an independent seed and dt / 2).
default_cal <- function() list(N_big = 1e5, dt = 0.1, seed = 20261014, chunk = 5000,
                               seed_check = 20261015)

## ---------------------------------------------------------------------
## 2. Mediator model and hazards
## ---------------------------------------------------------------------
hinge <- function(t, w) pmax(t - w, 0)

## magnitude of the treatment effect on the mediator over time, by shape (>= 0).
## kappa scales all three shapes; with kappa = 0.10 this reproduces the
## original shapes exactly (reversed: 0.10 * a - 0.006 * a^2 after day 7).
g_shape <- function(t, shape, P) {
  w <- P$w_short; a <- hinge(t, w)
  unit <- switch(shape,
    sustained = pmin(t, w) + (1 / P$sat_sustained) * (1 - exp(-P$sat_sustained * a)),
    plateaued = pmin(t, w) + (1 / P$sat_plateaued) * (1 - exp(-P$sat_plateaued * a)),
    reversed  = pmin(t, w) + a - P$turn_reversed * a^2,
    stop("unknown shape: ", shape))
  P$kappa * unit
}

## signed treatment effect on the mediator (treated minus control)
med_effect <- function(t, shape, P) P$med_sign * g_shape(t, shape, P)

sigma_b <- function(P) {
  s <- c(P$sd_int, P$sd_slope)
  matrix(c(s[1]^2, P$rho_b * s[1] * s[2], P$rho_b * s[1] * s[2], s[2]^2), 2, 2)
}

## error-free mediator value
mediator_true <- function(t, aM, b0, b1, shape, P)
  P$beta0 + b0 + (P$beta1 + b1) * t + aM * med_effect(t, shape, P)

## hazard on a time grid: Mmat = subjects x grid, A = direct-component value(s).
## hazard_raw() is unfloored (used to detect negative additive hazards);
## hazard_matrix() floors at 0 so that simulation never breaks, but the
## positivity check in setup_dgm() ensures flooring is (practically) absent.
hazard_raw <- function(Mmat, A, h0, hazard, alpha, eta) {
  Amat <- matrix(A, nrow(Mmat), ncol(Mmat))
  if (hazard == "additive") {
    sweep(alpha * Mmat, 2, h0, `+`) + eta * Amat
  } else {
    sweep(exp(alpha * Mmat + eta * Amat), 2, h0, `*`)
  }
}
hazard_matrix <- function(Mmat, A, h0, hazard, alpha, eta)
  pmax(hazard_raw(Mmat, A, h0, hazard, alpha, eta), 0)

baseline_hazard <- function(u, P) (P$wb_shape / P$wb_scale) * (u / P$wb_scale)^(P$wb_shape - 1)

## ---------------------------------------------------------------------
## 3. Calibration and true effects (g-computation over the random effects)
## ---------------------------------------------------------------------
## trapezoidal weights on an equally spaced grid
trap_w <- function(L, dt) { w <- rep(dt, L); w[c(1, L)] <- dt / 2; w }

make_cal_grid <- function(P, cal = default_cal(), seed = cal$seed, dt = cal$dt) {
  ug <- seq(0, P$tstar, by = dt)
  if (abs(tail(ug, 1) - P$tstar) > 1e-9) stop("tstar must be a multiple of dt")
  L  <- length(ug); w <- trap_w(L, dt)
  h0 <- baseline_hazard(ug, P)
  set.seed(seed)
  B  <- MASS::mvrnorm(cal$N_big, c(0, 0), sigma_b(P))
  gvec <- lapply(SHAPES, function(s) med_effect(ug, s, P)); names(gvec) <- SHAPES
  list(ug = ug, L = L, w = w, h0 = h0, B = B, dt = dt, N = cal$N_big,
       idx  = split(seq_len(cal$N_big), ceiling(seq_len(cal$N_big) / cal$chunk)),
       gvec = gvec,
       H0   = sum(w * h0),                                   # int_0^t* h0
       Bint = B[, 1] * P$tstar + B[, 2] * P$tstar^2 / 2,      # int_0^t* (b0 + b1 u)
       S_M  = vapply(gvec, function(g) sum(w * g), numeric(1)))  # int_0^t* med_effect
}

## per-subject cumulative hazard at tstar under do(A_D = aD, A_M = aM), by
## brute force on the grid (hazard floored at 0), plus the share of subjects
## whose unfloored hazard ever drops below 0.
cumH_grid <- function(aD, aM, alpha, eta, hazard, gv, grid) {
  Hi <- numeric(grid$N); neg <- logical(grid$N)
  for (k in grid$idx) {
    bk <- grid$B[k, , drop = FALSE]
    M  <- outer(bk[, 1], rep(1, grid$L)) + outer(bk[, 2], grid$ug) +
          aM * matrix(gv, length(k), grid$L, byrow = TRUE)
    hz <- hazard_raw(M, aD, grid$h0, hazard, alpha, eta)
    neg[k] <- rowSums(hz < 0) > 0
    Hi[k]  <- as.numeric(pmax(hz, 0) %*% grid$w)
  }
  list(H = Hi, share_floored = mean(neg))
}

## Fast versions used during calibration (identical to cumH_grid when the
## additive hazard never floors; positivity is verified afterwards):
##   additive:        H_i = int h0 + alpha * (int m_i) + eta * aD * t*
##   multiplicative:  H_i = exp(eta * aD) * K_i(alpha, aM),
##                    K_i = int h0(u) exp(alpha * m_i(u; aM)) du
K_mult <- function(aM, alpha, gv, grid) {
  Ki <- numeric(grid$N)
  hw <- grid$h0 * grid$w
  for (k in grid$idx) {
    bk <- grid$B[k, , drop = FALSE]
    M  <- outer(bk[, 1], rep(1, grid$L)) + outer(bk[, 2], grid$ug) +
          aM * matrix(gv, length(k), grid$L, byrow = TRUE)
    Ki[k] <- as.numeric(exp(alpha * M) %*% hw)
  }
  Ki
}

## exact = TRUE: brute-force grid integration with flooring (used for the
## truths and checks); exact = FALSE: fast route (used inside the optimiser).
effects_from_coef <- function(alpha, eta, hazard, gv, grid, exact = FALSE) {
  if (exact) {
    c00 <- cumH_grid(0, 0, alpha, eta, hazard, gv, grid)
    c11 <- cumH_grid(1, 1, alpha, eta, hazard, gv, grid)
    c10 <- cumH_grid(1, 0, alpha, eta, hazard, gv, grid)   # A_D = 1, A_M = 0
    H00 <- c00$H; H11 <- c11$H; H10 <- c10$H
    share_floored <- max(c00$share_floored, c11$share_floored, c10$share_floored)
  } else if (hazard == "additive") {
    G   <- sum(grid$w * gv)
    H00 <- grid$H0 + alpha * grid$Bint
    H10 <- H00 + eta * sum(grid$w)
    H11 <- H10 + alpha * G
    share_floored <- NA_real_
  } else {
    K0  <- K_mult(0, alpha, gv, grid); K1 <- K_mult(1, alpha, gv, grid)
    H00 <- K0; H10 <- exp(eta) * K0; H11 <- exp(eta) * K1
    share_floored <- 0
  }
  rd  <- function(H) mean(1 - exp(-H))
  list(
    ## sequential decomposition: used for calibration AND scoring
    haz_seq = c(Total = mean(H11) - mean(H00), Indirect = mean(H11) - mean(H10),
                Direct = mean(H10) - mean(H00)),
    rd_seq  = c(Total = rd(H11) - rd(H00), Indirect = rd(H11) - rd(H10),
                Direct = rd(H10) - rd(H00)),
    risk    = c(control = rd(H00), treated = rd(H11)),     # 28-day mortality
    share_floored = share_floored
  )
}

calibrate_shape <- function(shape, hazard, grid, pm, rd, P) {
  gv  <- grid$gvec[[shape]]
  coef_from <- function(theta) {
    theta <- unname(theta)
    c(alpha = exp(theta[1]), eta = P$direct_sign * exp(theta[2]))
  }
  obj <- function(theta) {
    cf <- coef_from(theta)
    e  <- effects_from_coef(cf[["alpha"]], cf[["eta"]], hazard, gv, grid)$rd_seq
    (e[["Indirect"]] / e[["Total"]] - pm)^2 + ((e[["Total"]] - rd) / rd)^2
  }
  start_grid <- if (hazard == "additive") {
    expand.grid(a = log(c(.002, .005, .01, .02, .05)),
                e = log(c(.001, .003, .006, .01, .02)))
  } else {
    expand.grid(a = log(c(.05, .1, .2, .3, .5, .8)),
                e = log(c(.05, .1, .2, .3, .5, .8)))
  }
  st  <- as.numeric(start_grid[which.min(apply(start_grid, 1, obj)), ])
  fit <- optim(st, obj, method = "Nelder-Mead",
               control = list(reltol = 1e-12, maxit = 4000))
  cf <- coef_from(fit$par)
  c(alpha = cf[["alpha"]], eta = cf[["eta"]], conv = fit$convergence, obj = fit$value)
}

## Calibrate both DGMs for all shapes, compute the scoring truths, and run
## the checks listed at the top of this file. Results are cached; delete the
## cache file to force recalibration.
setup_dgm <- function(P = default_par(), pm_target = 0.60, rd_target = -0.15,
                      cal = default_cal(), cache = NULL, tol_pm = 0.005, tol_rd = 0.001) {
  key <- list(P = P, pm_target = pm_target, rd_target = rd_target, cal = cal)
  if (!is.null(cache) && file.exists(cache)) {
    out <- readRDS(cache)
    if (identical(out$key, key)) { message("Using cached calibration: ", cache); return(out) }
    message("Cached calibration does not match the current settings; recalibrating.")
  }
  if (sign(rd_target) != P$direct_sign)
    stop("rd_target and direct_sign point in different directions.")

  grid <- make_cal_grid(P, cal)
  P$coef <- list(); rows <- list(); eff <- list()
  for (s in SHAPES) {
    ca <- calibrate_shape(s, "additive",       grid, pm_target, rd_target, P)
    cm <- calibrate_shape(s, "multiplicative", grid, pm_target, rd_target, P)
    P$coef[[s]] <- list(alpha_add  = ca[["alpha"]], eta_add  = ca[["eta"]],
                        alpha_mult = cm[["alpha"]], eta_mult = cm[["eta"]])
    ea <- effects_from_coef(ca[["alpha"]], ca[["eta"]], "additive",       grid$gvec[[s]], grid,
                            exact = TRUE)
    em <- effects_from_coef(cm[["alpha"]], cm[["eta"]], "multiplicative", grid$gvec[[s]], grid,
                            exact = TRUE)
    eff[[s]] <- list(add = ea, mult = em)
    rows[[s]] <- data.frame(
      shape = s,
      add_alpha = ca[["alpha"]], add_eta = ca[["eta"]], add_conv = ca[["conv"]],
      add_PM_rd = ea$rd_seq[["Indirect"]] / ea$rd_seq[["Total"]],
      add_Total_rd = ea$rd_seq[["Total"]],
      add_PM_haz = ea$haz_seq[["Indirect"]] / ea$haz_seq[["Total"]],
      add_risk_ctrl = ea$risk[["control"]], add_risk_trt = ea$risk[["treated"]],
      add_share_floored = ea$share_floored,
      mult_alpha = cm[["alpha"]], mult_eta = cm[["eta"]], mult_conv = cm[["conv"]],
      mult_PM_rd = em$rd_seq[["Indirect"]] / em$rd_seq[["Total"]],
      mult_Total_rd = em$rd_seq[["Total"]],
      mult_risk_ctrl = em$risk[["control"]], mult_risk_trt = em$risk[["treated"]])
  }
  calib <- do.call(rbind, rows); rownames(calib) <- NULL

  as_truth <- function(v, s) data.frame(shape = s, effect = factor(names(v), levels = EFF_LVLS),
                                        true = as.numeric(v))
  truth_add  <- do.call(rbind, lapply(SHAPES, function(s) as_truth(eff[[s]]$add$haz_seq, s)))
  truth_mult <- do.call(rbind, lapply(SHAPES, function(s) as_truth(eff[[s]]$mult$rd_seq, s)))
  ## closed-form AH truth (exact when the additive hazard never floors at 0)
  truth_add_cf <- do.call(rbind, lapply(SHAPES, function(s) {
    Bi <- P$coef[[s]]$alpha_add * grid$S_M[[s]]; Bd <- P$coef[[s]]$eta_add * P$tstar
    as_truth(c(Total = Bd + Bi, Direct = Bd, Indirect = Bi)[EFF_LVLS], s)
  }))
  ## truth for the Kaplan-Meier check on the additive DGM (RD scale)
  truth_km_add <- data.frame(shape = SHAPES, effect = factor("Total", levels = EFF_LVLS),
                             true = calib$add_Total_rd)

  ## ---- checks --------------------------------------------------------
  checks <- list()
  ## 1. calibration targets
  pm_err <- abs(c(calib$add_PM_rd, calib$mult_PM_rd) - pm_target)
  rd_err <- abs(c(calib$add_Total_rd, calib$mult_Total_rd) - rd_target)
  checks$calibration <- c(max_abs_PM_error = max(pm_err), max_abs_RD_error = max(rd_err))
  if (max(pm_err) > tol_pm || max(rd_err) > tol_rd ||
      any(c(calib$add_conv, calib$mult_conv) != 0))
    stop("Calibration did not reach its targets:\n", paste(capture.output(print(calib)), collapse = "\n"))
  ## 2. signs: every true effect points in the direction of rd_target
  wrong_sign <- c(truth_add$true, truth_mult$true) * sign(rd_target) <= 0
  if (any(wrong_sign)) stop("Some true effects do not have the intended sign (benefit).")
  checks$signs <- "all true effects < 0 (treatment lowers mortality)"
  ## 3. positivity of the additive hazard
  checks$positivity <- setNames(calib$add_share_floored, calib$shape)
  if (any(calib$add_share_floored > P$floor_tol))
    stop(sprintf(paste0("Additive hazard falls below 0 for up to %.3f%% of subjects ",
                        "(tolerance %.3f%%). Adjust the parameters (see check_positivity())."),
                 100 * max(calib$add_share_floored), 100 * P$floor_tol))
  ## 4. closed form vs g-computation (AH)
  cf_gap <- max(abs(truth_add$true - truth_add_cf$true[match(
    paste(truth_add$shape, truth_add$effect), paste(truth_add_cf$shape, truth_add_cf$effect))]))
  checks$closed_form_gap <- cf_gap
  if (cf_gap > 1e-6) stop("Closed-form and g-computation AH truths differ by ", signif(cf_gap, 3))
  ## 5. decomposition sums exactly
  for (tr in list(truth_add, truth_mult)) {
    chk <- tapply(tr$true * ifelse(tr$effect == "Total", -1, 1), tr$shape, sum)
    stopifnot(all(abs(chk) < 1e-10))
  }
  checks$decomposition <- "Direct + Indirect = Total (both scales)"
  ## 6. Monte Carlo and discretisation error of the truths: recompute on an
  ##    independent grid (other seed, half the time step)
  grid2 <- make_cal_grid(P, cal, seed = cal$seed_check, dt = cal$dt / 2)
  truth_mult2 <- do.call(rbind, lapply(SHAPES, function(s) as_truth(
    effects_from_coef(P$coef[[s]]$alpha_mult, P$coef[[s]]$eta_mult, "multiplicative",
                      grid2$gvec[[s]], grid2, exact = TRUE)$rd_seq, s)))
  truth_add2 <- do.call(rbind, lapply(SHAPES, function(s) as_truth(
    effects_from_coef(P$coef[[s]]$alpha_add, P$coef[[s]]$eta_add, "additive",
                      grid2$gvec[[s]], grid2, exact = TRUE)$haz_seq, s)))
  checks$truth_error_rd_JM  <- max(abs(truth_mult2$true - truth_mult$true))
  checks$truth_error_haz_AH <- max(abs(truth_add2$true - truth_add$true))

  out <- list(P = P, calib = calib, truth_add = truth_add, truth_add_cf = truth_add_cf,
              truth_mult = truth_mult, truth_km_add = truth_km_add, checks = checks, key = key)
  if (!is.null(cache)) { dir.create(dirname(cache), FALSE, TRUE); saveRDS(out, cache) }
  out
}

## Quick positivity screen for candidate parameters, before calibrating:
## share of subjects whose additive hazard would drop below 0 for given
## (alpha, eta), under each intervention. Use with the calibrated values in
## dgm$calib, or to explore alternative parameter settings.
check_positivity <- function(alpha, eta, shape, P, n = 1e5, dt = 0.1, seed = 1) {
  set.seed(seed)
  ug <- seq(0, P$tstar, by = dt)
  B  <- MASS::mvrnorm(n, c(0, 0), sigma_b(P))
  M0 <- outer(B[, 1], rep(1, length(ug))) + outer(B[, 2], ug)
  g  <- matrix(med_effect(ug, shape, P), n, length(ug), byrow = TRUE)
  h0 <- baseline_hazard(ug, P)
  sapply(list(`00` = c(0, 0), `10` = c(1, 0), `11` = c(1, 1)), function(a)
    mean(rowSums(hazard_raw(M0 + a[2] * g, a[1], h0, "additive", alpha, eta) < 0) > 0))
}

## ---------------------------------------------------------------------
## 4. Generate one trial
## ---------------------------------------------------------------------
## Subjects with treatment, random effects, and observed (censored) survival.
gen_subjects <- function(n, shape, hazard, P, dt = 0.05) {
  cf    <- P$coef[[shape]]
  alpha <- if (hazard == "additive") cf$alpha_add else cf$alpha_mult
  eta   <- if (hazard == "additive") cf$eta_add   else cf$eta_mult
  A  <- rbinom(n, 1, 0.5)
  b  <- MASS::mvrnorm(n, c(0, 0), sigma_b(P))
  ug <- seq(0, P$t_max, by = dt)
  h0 <- baseline_hazard(ug, P)
  Mg <- outer(b[, 1], rep(1, length(ug))) + outer(b[, 2], ug) +
        matrix(P$beta0 + P$beta1 * ug, n, length(ug), byrow = TRUE) +
        A * matrix(med_effect(ug, shape, P), n, length(ug), byrow = TRUE)
  hz_raw <- hazard_raw(Mg, A, h0, hazard, alpha, eta)
  share_floored <- mean(rowSums(hz_raw < 0) > 0)
  hz <- pmax(hz_raw, 0)
  ## cumulative hazard at each grid time by the trapezoidal rule
  cumH <- t(apply(hz, 1, cumsum)) * dt - (hz[, 1] + hz) * dt / 2
  ## Continuous event times: invert the cumulative hazard, interpolating
  ## linearly within the grid step. Times are NOT snapped to the grid,
  ## because tied event times (in particular deaths tied with administrative
  ## censoring at t_max) make timereg's tie-breaking produce extreme jumps in
  ## the cumulative coefficients at the end of follow-up.
  E  <- -log(runif(n))                                   # unit-exponential thresholds
  Tt <- vapply(seq_len(n), function(i) {
    j <- which(cumH[i, ] >= E[i])[1]
    if (is.na(j)) return(P$t_max + 1)                    # survives beyond t_max
    if (j == 1) return(ug[1])
    H1 <- cumH[i, j - 1]; H2 <- cumH[i, j]
    ug[j - 1] + (E[i] - H1) / (H2 - H1) * dt
  }, numeric(1))
  Cc  <- pmin(runif(n, 0, P$cens_max), P$t_max)
  obs <- pmin(Tt, Cc); death <- as.integer(Tt <= Cc & Tt <= P$t_max)
  list(id = seq_len(n), A = A, b = b, shape = shape, Tobs = obs, death = death,
       share_floored = share_floored)
}

## ---------------------------------------------------------------------
## 5. Observation process: analysis data sets
## ---------------------------------------------------------------------
## scheduled measurement times observed for a subject: within the window
## (inclusive of the window end, e.g. day 7 for the short window) and while
## alive and uncensored; the baseline measurement (day 0) is always observed.
obs_times <- function(Tobs, w, P) {
  tm <- P$schedule[(P$schedule <= w & P$schedule < Tobs) | P$schedule == 0]
  if (length(tm) == 0) 0 else tm
}

## one row per subject (survival submodel / Kaplan-Meier)
make_surv_id <- function(subj) {
  keep <- is.finite(subj$Tobs) & subj$Tobs > 0
  data.frame(id = subj$id[keep], Time = subj$Tobs[keep], death = subj$death[keep],
             treat = factor(subj$A[keep], levels = c(0, 1), labels = c("control", "treated")))
}

## long format for the joint model: measurements on schedule within window w
make_long_jm <- function(subj, w, P) {
  rows <- lapply(seq_along(subj$id), function(i) {
    Tobs <- subj$Tobs[i]; if (!is.finite(Tobs) || Tobs <= 0) return(NULL)
    tm <- obs_times(Tobs, w, P)
    Mt <- mediator_true(tm, subj$A[i], subj$b[i, 1], subj$b[i, 2], subj$shape, P) +
          rnorm(length(tm), 0, P$sd_eps)
    data.frame(id = subj$id[i], time = tm, biomarker = Mt, treat = subj$A[i])
  })
  out <- do.call(rbind, rows)
  out$treat <- factor(out$treat, levels = c(0, 1), labels = c("control", "treated"))
  out
}

## counting-process format for dpasurv: last observed value carried forward,
## event indicator only in each subject's final interval
make_cp_ah <- function(subj, w, P) {
  rows <- lapply(seq_along(subj$id), function(i) {
    Tobs <- subj$Tobs[i]; if (!is.finite(Tobs) || Tobs <= 0) return(NULL)
    wv <- obs_times(Tobs, w, P)
    Mv <- mediator_true(wv, subj$A[i], subj$b[i, 1], subj$b[i, 2], subj$shape, P) +
          rnorm(length(wv), 0, P$sd_eps)
    brk <- sort(unique(c(wv, Tobs))); brk <- brk[brk >= 0]
    if (length(brk) < 2) brk <- c(0, Tobs)
    st <- head(brk, -1); sp <- tail(brk, -1)
    if (length(st) == 0 || length(st) != length(sp)) return(NULL)
    val <- vapply(st, function(s) { j <- which(wv <= s)
                                    if (length(j) == 0) Mv[1] else Mv[max(j)] }, numeric(1))
    data.frame(subject = subj$id[i], start = st, stop = sp,
               event = 0L, biomarker = val, treat = subj$A[i])
  })
  cp <- do.call(rbind, rows)
  if (is.null(cp) || nrow(cp) == 0) stop("make_cp_ah produced no rows")
  last <- !duplicated(cp$subject, fromLast = TRUE)
  cp$event[last] <- as.integer(subj$death[match(cp$subject[last], subj$id)] == 1)
  cp$treat <- as.numeric(cp$treat)
  cp
}
