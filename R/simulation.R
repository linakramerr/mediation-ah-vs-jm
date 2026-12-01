## =====================================================================
## simulation.R -- simulation study: additive hazards (dpasurv) versus
## joint-model g-computation (jmed::jm_mediate) when the mediator is
## observed over a short or full window
##
## Run from the repository root:   Rscript R/simulation.R
##
## Design (ADEMP)
##   Aims       Bias and coverage of the total, direct, and indirect effect
##              at day 28 for both approaches, by mediator observation
##              window and post-window trajectory shape.
##   DGMs       See R/dgm.R. Treatment LOWERS the mediator, higher mediator
##              values increase the hazard, and the direct effect is
##              protective, so treatment lowers 28-day mortality (as in
##              ARMA). Each method is fitted to data from its own outcome
##              mechanism (AH: additive hazard; JM: multiplicative hazard),
##              so each is evaluated under a correctly specified outcome
##              model. 3 shapes x 2 windows, n = 400 per trial.
##   Estimands  Sequential decomposition at day 28 on each method's native
##              scale (AH: cumulative hazard difference; JM: cumulative
##              risk difference), treatment minus control: all true
##              effects are negative.
##   Methods    AH: dynamic path analysis (dpasurv), bootstrap intervals.
##              JM: JMbayes2 joint model with a natural-spline mediator
##              trajectory + jm_mediate g-computation, credible intervals.
##   Performance  Bias, relative bias, Monte Carlo SE, empirical SE, RMSE,
##              coverage, number of converged fits, MCMC convergence (Rhat).
##              Relative bias = bias / true value: because true effects are
##              negative, relative bias > 0 means the MAGNITUDE of the
##              effect is overestimated, and < 0 that it is underestimated.
##
## Checks (each stops the script or is printed for inspection)
##   A. DGM checks in setup_dgm(): calibration targets, signs, positivity of
##      the additive hazard, closed form = g-computation, decomposition
##      sums, Monte Carlo error of the truths (see R/dgm.R).
##   B. Non-differential survivor selection under the additive DGM: among
##      survivors, the between-arm mediator difference equals the
##      treatment effect on the mediator (justifies the closed-form AH truth).
##   C. Negative controls with the full window (nothing is extrapolated):
##      dpasurv (mean of 10 x n = 5000) and the joint model (n = 2000)
##      recover their truths.
##   D. Smoke test: two replications end to end.
##   E. Full run: Kaplan-Meier total-effect check, distinct data sets per
##      cell, hazard flooring in the generated data, MCMC convergence.
##
## Reproducibility: all data of a replication are generated before any
## fitting, from that replication's own random-number stream. (fit_ah() and
## jm_mediate() call set.seed() internally; drawing data after a fit would
## reset the stream.)
## =====================================================================

## ---------------------------------------------------------------------
## 0. Configuration
## ---------------------------------------------------------------------
OUT_DIR   <- "output"
N_SUBJ    <- 400
NREP      <- 500
WORKERS   <- NULL           # NULL = all cores but one
pm_target <- 0.60           # proportion mediated at the DGM level (RD scale, sequential)
rd_target <- -0.15          # total risk difference at day 28: treatment LOWERS mortality

## Parameter changes relative to default_par() (R/dgm.R). kappa scales the
## treatment effect on the mediator (all three shapes keep their form); it is
## raised from 0.10 so that the additive hazard stays positive when treatment
## is protective (checked in setup_dgm()).
PAR_MOD <- list(kappa = 0.25)

RUN_SELECTION_CHECK <- FALSE # check B (seconds)
RUN_NEG_CONTROL     <- FALSE # check C, dpasurv part (minutes)
RUN_NEG_CONTROL_JM  <- FALSE # check C, joint-model part (minutes)
RUN_SMOKE           <- FALSE # check D (minutes)
RUN_FULL            <- TRUE # the full simulation (hours)

## Joint-model MCMC. With 6000 iterations (1000 burn-in) the longitudinal
## spline coefficients mixed slowly in test fits (effective sample sizes
## ~30-120 and Rhat up to 1.35 in the reversed scenario), so the default is
## longer. Lower these to speed up the run, at the cost of less reliable
## credible intervals; check E4 reports how many fits did not converge.
JM_ITER   <- 15000L
JM_BURNIN <- 3000L
JM_THIN   <- 3L
RHAT_MAX  <- 1.10           # threshold for flagging non-converged joint models

## ---------------------------------------------------------------------
## 1. Packages and the data-generating mechanisms
## ---------------------------------------------------------------------
suppressPackageStartupMessages({
  library(MASS); library(survival); library(splines); library(nlme)
  library(JMbayes2); library(dpasurv); library(jmed)
  library(dplyr); library(purrr)
})
source("dgm.R")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

## jm_mediate must un-centre JMbayes2's baseline hazard (fixed in jmed)
if (!any(grepl("W_std_gammas", deparse(body(jmed:::extract_mcmc_draws)))))
  stop("The installed jmed does not un-centre the baseline hazard; ",
       "install the current version of jmed.")

P0 <- default_par(N_SUBJ); for (nm in names(PAR_MOD)) P0[[nm]] <- PAR_MOD[[nm]]

## Check A runs inside setup_dgm(); it stops if a check fails.
dgm <- setup_dgm(P0, pm_target, rd_target,
                 cache = file.path(OUT_DIR, "dgm_calibration.rds"))
PAR <- dgm$P
truths <- dgm[c("truth_add", "truth_mult", "truth_km_add")]

cat(sprintf("\nDGM calibration (RD scale, sequential decomposition): PM = %.2f, total RD = %.3f\n",
            pm_target, rd_target))
print(within(dgm$calib, rm(add_conv, mult_conv)), digits = 4, row.names = FALSE)
cat("\n28-day mortality (control -> treated):\n")
print(with(dgm$calib, data.frame(shape,
  additive = sprintf("%.1f%% -> %.1f%%", 100 * add_risk_ctrl, 100 * add_risk_trt),
  multiplicative = sprintf("%.1f%% -> %.1f%%", 100 * mult_risk_ctrl, 100 * mult_risk_trt))),
  row.names = FALSE)
cat("\nScoring truths at day", PAR$tstar, "\n")
print(merge(setNames(dgm$truth_add,  c("shape", "effect", "AH_cumhaz")),
            setNames(dgm$truth_mult, c("shape", "effect", "JM_riskdiff"))),
      digits = 4, row.names = FALSE)
cat("\nCheck A (DGM):\n"); str(dgm$checks)

## ---------------------------------------------------------------------
## 2. Estimators (effect at tstar)
## ---------------------------------------------------------------------
## Each table (estimate, lower, upper) is read at its own time points: the
## bootstrap bands can contain time points that the estimate does not.
## Cumulative coefficients are step functions, so the value at t is the last
## value at or before t (method = "constant").
read_dpa_at <- function(e, t) {
  at <- function(d) approx(d[[1]], d[[2]], xout = t, method = "constant", rule = 2, f = 0)$y
  data.frame(estimate = at(e$coefs), lower = at(e$lower), upper = at(e$upper))
}

## additive hazards: dynamic path analysis with bootstrap intervals
fit_ah <- function(cp, P, boot.n = 200, seed = 15) {
  set.seed(seed)
  s  <- dpasurv::dpa(Surv(start, stop, event) ~ biomarker + treat,
            list(biomarker ~ treat), id = "subject", data = cp, boot.n = boot.n)
  de <- dpasurv::effect(treat ~ outcome, s)
  ie <- dpasurv::effect(treat ~ biomarker ~ outcome, s)
  te <- sum(de, ie)
  bind_rows(cbind(effect = "Direct",   read_dpa_at(de, P$tstar)),
            cbind(effect = "Indirect", read_dpa_at(ie, P$tstar)),
            cbind(effect = "Total",    read_dpa_at(te, P$tstar))) %>%
    mutate(method = "AH", effect = factor(effect, levels = EFF_LVLS))
}

## largest Rhat (point estimate) over the parameters jm_mediate uses
max_rhat <- function(jm_f) {
  r <- jm_f$statistics$Rhat[c("betas1", "alphas", "gammas", "D", "bs_gammas")]
  max(unlist(lapply(r, function(m) if (length(m)) m[, 1] else NULL)), na.rm = TRUE)
}

## joint model + g-computation
fit_jm <- function(long, surv_id, P, n_iter = JM_ITER, n_burnin = JM_BURNIN,
                   n_thin = JM_THIN, n_mcmc = 200, L_inner = 25, seed = 15) {
  df   <- min(3, length(unique(long$time)) - 1)
  form <- as.formula(sprintf("biomarker ~ ns(time,%d) + ns(time,%d):treat", df, df))
  lme_f <- lme(form, random = ~ time | id, data = long,
               control = lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200))
  cox_f <- coxph(Surv(Time, death) ~ treat, data = surv_id, x = TRUE)
  jm_f  <- JMbayes2::jm(cox_f, lme_f, time_var = "time", n_chains = 2,
                        n_iter = n_iter, n_burnin = n_burnin, n_thin = n_thin,
                        data_Surv = surv_id)
  ## capture.output() silences jm_mediate's progress bar
  invisible(utils::capture.output(suppressMessages(
    med <- jm_mediate(jointfit = jm_f, ds_surv = surv_id, ds_long = long,
                      time_eval = c(0, P$tstar), L_inner = L_inner, trt_name = "treat",
                      time_var = "time", n_mcmc = n_mcmc, seed = seed))))
  med$summary %>% filter(time == P$tstar) %>%
    transmute(effect = factor(effect, levels = EFF_LVLS),
              estimate, lower, upper, method = "JM-spline", rhat = max_rhat(jm_f))
}

## model-free check: Kaplan-Meier risk difference at tstar (treated - control)
km_rd <- function(surv_id, P, label) {
  s <- tryCatch(summary(survfit(Surv(Time, death) ~ treat, data = surv_id),
                        times = P$tstar, extend = TRUE)$surv,
                error = function(e) c(NA, NA))
  data.frame(effect = factor("Total", levels = EFF_LVLS),
             estimate = (1 - s[2]) - (1 - s[1]),
             lower = NA_real_, upper = NA_real_, method = label)
}

## ---------------------------------------------------------------------
## 3. One replication
## ---------------------------------------------------------------------
run_rep <- function(shape, window, P, rep_id = 1, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  w    <- if (window == "short") P$w_short else P$w_full
  safe <- function(expr) tryCatch(expr, error = function(e) NULL)
  ## (a) all data first, from this replication's own stream
  subj_a <- gen_subjects(P$n, shape, "additive", P)
  cp_a   <- make_cp_ah(subj_a, w, P)
  subj_m <- gen_subjects(P$n, shape, "multiplicative", P)
  surv_m <- make_surv_id(subj_m)
  long_m <- make_long_jm(subj_m, w, P)
  ## (b) then the fits
  jm_s <- safe(fit_jm(long_m, surv_m, P))
  ah   <- safe(fit_ah(cp_a, P))
  bind_rows(ah, jm_s,
            km_rd(make_surv_id(subj_a), P, "KM-add"),
            km_rd(surv_m, P, "KM-mult")) %>%
    mutate(shape = shape, window = window, rep = rep_id,
           floored_add = subj_a$share_floored,           # share of subjects with a floored hazard
           deaths_add = sum(subj_a$death), deaths_mult = sum(subj_m$death))
}

## sequential driver (used for the smoke test)
run_simulation <- function(nrep, P, shapes = SHAPES, windows = c("short", "full"),
                           base_seed = 1000) {
  grid <- expand.grid(shape = shapes, window = windows, stringsAsFactors = FALSE)
  purrr::pmap_dfr(grid, function(shape, window)
    purrr::map_dfr(seq_len(nrep), function(r)
      run_rep(shape, window, P, rep_id = r,
              seed = base_seed + r + 1e4 * match(shape, shapes) + 1e6 * match(window, windows))))
}

## ---------------------------------------------------------------------
## 4. Performance measures
## ---------------------------------------------------------------------
## AH vs truth_add; JM-spline and KM-mult vs truth_mult; KM-add vs truth_km_add.
## Joint-model replications with Rhat > RHAT_MAX are counted (n_rhat_high);
## they are kept in the summaries so that nothing is silently dropped.
summarise_sim <- function(sim, truths) {
  tt <- bind_rows(
    truths$truth_add    %>% mutate(method = "AH"),
    truths$truth_mult   %>% mutate(method = "JM-spline"),
    truths$truth_mult   %>% filter(effect == "Total") %>% mutate(method = "KM-mult"),
    truths$truth_km_add %>% mutate(method = "KM-add"))
  if (!"rhat" %in% names(sim)) sim$rhat <- NA_real_
  sim %>%
    left_join(tt, by = c("shape", "effect", "method")) %>%
    mutate(covered = ifelse(is.na(lower), NA, true >= lower & true <= upper)) %>%
    group_by(shape, window, method, effect) %>%
    summarise(true      = first(true),
              mean_est  = mean(estimate, na.rm = TRUE),
              bias      = mean(estimate - true, na.rm = TRUE),
              mcse_bias = sd(estimate, na.rm = TRUE) / sqrt(sum(!is.na(estimate))),
              emp_se    = sd(estimate, na.rm = TRUE),
              rmse      = sqrt(mean((estimate - true)^2, na.rm = TRUE)),
              coverage  = if (all(is.na(covered))) NA_real_ else mean(covered, na.rm = TRUE),
              n_ok      = sum(!is.na(estimate)),
              n_rhat_high = sum(rhat > RHAT_MAX, na.rm = TRUE), .groups = "drop") %>%
    mutate(rel_bias_pct = 100 * bias / true,          # > 0: magnitude overestimated
           rel_mcse_pct = 100 * mcse_bias / abs(true)) %>%
    arrange(effect, shape, window, method)
}

## ---------------------------------------------------------------------
## 5. Check B: non-differential survivor selection (additive DGM)
## ---------------------------------------------------------------------
## Under the additive DGM the random effects enter survival through a term
## that does not depend on treatment, so survivors' random effects shift
## equally in both arms. Among patients still measured at time t, the
## between-arm difference in the mean observed mediator should therefore
## equal the treatment effect on the mediator, med_effect(t).
if (RUN_SELECTION_CHECK) {
  cat("\n---- check B: between-arm mediator difference among survivors (additive DGM, n = 20000) ----\n")
  set.seed(2)
  selB <- do.call(rbind, lapply(SHAPES, function(s) {
    subj <- gen_subjects(20000, s, "additive", PAR)
    lg   <- make_long_jm(subj, PAR$w_full, PAR)
    d    <- lg %>% group_by(time) %>%
      summarise(n = n(),
                diff = mean(biomarker[treat == "treated"]) - mean(biomarker[treat == "control"]),
                se   = sqrt(var(biomarker[treat == "treated"]) / sum(treat == "treated") +
                            var(biomarker[treat == "control"]) / sum(treat == "control")),
                .groups = "drop")
    d$expected <- med_effect(d$time, s, PAR); d$z <- (d$diff - d$expected) / d$se
    cbind(shape = s, d)
  }))
  print(selB, digits = 3, row.names = FALSE)
  cat(sprintf("max |z| = %.2f (values within about +/- 3 support non-differential selection)\n",
              max(abs(selB$z), na.rm = TRUE)))
}

## ---------------------------------------------------------------------
## 6. Check C: negative controls (large n, full window: no extrapolation)
## ---------------------------------------------------------------------
if (RUN_NEG_CONTROL) {
  ## The AH estimator is noisy (empirical SE ~0.1 on the cumulative hazard
  ## scale at n = 400), so a single large data set cannot show unbiasedness.
  ## Average NC_REPS data sets of NC_N subjects instead and compare the mean
  ## with the truth using its Monte Carlo SE. (Memory use of dpasurv grows
  ## with n x number of event times; n = 5000 needs about 1 GB.)
  NC_N <- 5000; NC_REPS <- 10
  ah_point <- function(cp, P) {
    s  <- dpasurv::dpa(Surv(start, stop, event) ~ biomarker + treat,
              list(biomarker ~ treat), id = "subject", data = cp, boot.n = 1)
    de <- effect(treat ~ outcome, s); ie <- effect(treat ~ biomarker ~ outcome, s)
    pick <- function(e) read_dpa_at(e, P$tstar)$estimate
    c(Direct = pick(de), Indirect = pick(ie), Total = pick(de) + pick(ie))
  }
  cat(sprintf("\n---- check C: dpasurv vs truth (additive DGM, full window, %d x n = %d) ----\n",
              NC_REPS, NC_N))
  set.seed(1)
  nc <- do.call(rbind, lapply(SHAPES, function(s) {
    est <- t(replicate(NC_REPS, {
      subj <- gen_subjects(NC_N, s, "additive", PAR)
      ah_point(make_cp_ah(subj, PAR$w_full, PAR), PAR)
    }))
    tru <- dgm$truth_add[dgm$truth_add$shape == s, ]
    tru <- setNames(tru$true, as.character(tru$effect))[colnames(est)]
    data.frame(shape = s, effect = colnames(est), true = tru,
               mean_est = colMeans(est), mcse = apply(est, 2, sd) / sqrt(NC_REPS),
               rel_diff_pct = 100 * (colMeans(est) - tru) / tru,
               z = (colMeans(est) - tru) / (apply(est, 2, sd) / sqrt(NC_REPS)))
  }))
  print(nc, digits = 3, row.names = FALSE)
  cat("(|z| below about 2-3: dpasurv recovers the truth when the mediator is observed",
      "throughout; small remaining differences reflect the step-function approximation",
      "between visits)\n")
}

if (RUN_NEG_CONTROL_JM) {
  cat("\n---- check C: joint model vs truth (multiplicative DGM, full window, n = 2000) ----\n")
  set.seed(3)
  ncj <- do.call(rbind, lapply(SHAPES, function(s) {
    subj <- gen_subjects(2000, s, "multiplicative", PAR)
    est  <- fit_jm(make_long_jm(subj, PAR$w_full, PAR), make_surv_id(subj), PAR)
    tru  <- dgm$truth_mult[dgm$truth_mult$shape == s, c("effect", "true")]
    merge(est, tru, by = "effect") %>%
      mutate(shape = s, rel_diff_pct = 100 * (estimate - true) / true,
             covered = true >= lower & true <= upper)
  }))
  print(ncj[order(ncj$shape, ncj$effect),
            c("shape", "effect", "true", "estimate", "lower", "upper", "rel_diff_pct", "covered", "rhat")],
        digits = 3, row.names = FALSE)
  cat("(estimates close to the truth, intervals covering it, Rhat < ", RHAT_MAX, ")\n", sep = "")
}

## ---------------------------------------------------------------------
## 7. Check D: smoke test
## ---------------------------------------------------------------------
if (RUN_SMOKE) {
 # cat("\n---- check D: smoke test (2 replications, n = 300) ----\n")
  P_smoke <- PAR; P_smoke$n <- 300
  smoke <- run_simulation(nrep = 2, P = P_smoke)
  print(summarise_sim(smoke, truths), n = 100)
  stopifnot(all(c("AH", "JM-spline", "KM-add", "KM-mult") %in% smoke$method))
}

## ---------------------------------------------------------------------
## 8. Full run (parallel) and check E
## ---------------------------------------------------------------------
if (RUN_FULL) {
  suppressPackageStartupMessages({ library(future); library(furrr); library(progressr) })
  if (is.null(WORKERS)) WORKERS <- max(1, future::availableCores() - 1)
  tasks <- expand.grid(shape = SHAPES, window = c("short", "full"),
                       rep = seq_len(NREP), stringsAsFactors = FALSE)
  plan(multisession, workers = WORKERS)
  set.seed(15); handlers(global = TRUE); handlers("txtprogressbar")
  with_progress({
    p <- progressor(steps = nrow(tasks))
    sim <- furrr::future_pmap_dfr(
      tasks,
      function(shape, window, rep) {
        out <- run_rep(shape, window, PAR, rep_id = rep); p(); out
      },
      .options = furrr_options(
        seed = TRUE, chunk_size = 1,
        globals = c("run_rep", "fit_ah", "fit_jm", "km_rd", "read_dpa_at", "max_rhat",
                    "gen_subjects", "make_long_jm", "make_surv_id", "make_cp_ah", "obs_times",
                    "mediator_true", "med_effect", "sigma_b", "hinge", "hazard_raw",
                    "hazard_matrix", "baseline_hazard", "g_shape",
                    "PAR", "EFF_LVLS", "SHAPES", "JM_ITER", "JM_BURNIN", "JM_THIN", "p"),
        packages = c("MASS", "survival", "splines", "nlme", "JMbayes2",
                     "dpasurv", "jmed", "dplyr", "purrr")))
  })
  plan(sequential)

  res <- summarise_sim(sim, truths)
  saveRDS(list(sim = sim, res = res, dgm = dgm, nrep = NREP, session = sessionInfo()),
          file.path(OUT_DIR, "simulation_results.rds"))
  readr::write_csv(sim, file.path(OUT_DIR, "simulation_raw.csv"))
  readr::write_csv(res, file.path(OUT_DIR, "simulation_summary.csv"))
  print(res, n = 100)

  cat("\nCheck E1 -- Kaplan-Meier total effect (relative bias %, should be within ~2 MCSE of 0):\n")
  print(res %>% filter(grepl("^KM", method)) %>%
          select(shape, window, method, true, mean_est, rel_bias_pct, rel_mcse_pct), n = 100)
  cat("\nCheck E2 -- distinct simulated data sets per cell (should equal NREP):\n")
  print(sim %>% filter(grepl("^KM", method)) %>% group_by(method, shape, window) %>%
          summarise(n_distinct = n_distinct(round(estimate, 10)), .groups = "drop"), n = 100)
  cat("\nCheck E3 -- share of subjects with a floored additive hazard (should be ~0, <= floor_tol):\n")
  print(sim %>% distinct(shape, window, rep, floored_add) %>% group_by(shape, window) %>%
          summarise(max_share_floored = max(floored_add), .groups = "drop"))
  cat(sprintf("\nCheck E4 -- joint models with Rhat > %.2f (per cell):\n", RHAT_MAX))
  print(res %>% filter(method == "JM-spline", effect == "Total") %>%
          select(shape, window, n_ok, n_rhat_high))
  cat("\nCheck E4 (sensitivity) -- joint-model performance excluding fits with Rhat >", RHAT_MAX, ":\n")
  res_conv <- summarise_sim(sim %>% filter(method != "JM-spline" | rhat <= RHAT_MAX), truths)
  print(res_conv %>% filter(method == "JM-spline") %>%
          select(shape, window, effect, n_ok, rel_bias_pct, coverage), n = 100)
  readr::write_csv(res_conv, file.path(OUT_DIR, "simulation_summary_converged_only.csv"))
  cat("\nCheck E5 -- sign of the mean total-effect estimates (all should be < 0):\n")
  print(res %>% filter(effect == "Total") %>% select(shape, window, method, mean_est))
}

