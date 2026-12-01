##
## Author: L. Kramer
##
## =====================================================================
## cirrhosis_analysis.R -- applied example 1
##
## Prednisone versus placebo in liver cirrhosis (Copenhagen trial,
## n = 488). Mediator: prothrombin index, measured throughout up to 12
## years of follow-up. Outcome: death.
##
## Two mediation analyses of the same data:
##   * additive hazards dynamic path analysis (dpasurv), cumulative-hazard
##     scale, bootstrap intervals
##   * joint model (JMbayes2) + g-computation (jm_mediate()),
##     cumulative-risk-difference scale, credible intervals
##
## Data: JMbayes2::prothro (one row per measurement, also in counting-
## process format: start, stop, event) and JMbayes2::prothros (one row per
## patient).
##
## =====================================================================

library(ggplot2)
library(JMbayes2)
library(survminer)
library(patchwork)

source("R/applied_functions.R")
source("R/jm_mediate.R")

OUT_DIR <- "cirrhosis_analysis/output"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# data
data("prothro",  package = "JMbayes2")   # long format
data("prothros", package = "JMbayes2")   # one row per patient

# kaplan-meier curve
fit_km <- survfit(Surv(Time, death) ~ treat, data = prothros)

km_cirrhosis<- ggsurvplot(fit_km, data = prothros, censor.shape = "|", censor.size = 4,
                      size = 1, conf.int = TRUE, risk.table = TRUE,
                      risk.table.height = 0.25, ylim = c(0.25, 1), break.time.by = 2,
                      xlab = "Years after randomization",
                      legend.labs = c("Placebo", "Prednisone"),
                      ggtheme = theme_bw(base_family = "serif"))
km_cirrhosis

# observed mediator trajectories
traj_plot<- ggplot(prothro, aes(time, pro, group = id, colour = treat)) +
  geom_line(alpha = 0.3) +
  labs(x = "Years after randomization", y = "Prothrombin index", colour = NULL) +
  theme_bw(base_family = "serif")

traj_plot


## Joint model + g-computation mediation #######################################

## longitudinal submodel: natural-spline trajectory, arm-specific shape,
## no baseline difference between arms (randomized)
lmefit <- lme(pro ~ ns(time, 3):treat + ns(time, 3),
              random = ~ time | id, data = prothro,
              control = lmeControl(opt = "optim"))
## survival submodel
coxfit <- coxph(Surv(Time, death) ~ treat, data = prothros, x = TRUE)

set.seed(15)
jointfit <-  JMbayes2::jm(coxfit, lmefit, time_var = "time", n_chains = 2L,
               n_iter = 50000L, n_burnin = 5000L, n_thin = 7L,
               data_Surv = prothros)
summary(jointfit)

# mediation with jm_mediate function
med_jm <- jm_mediate(jointfit = jointfit, ds_surv = prothros, ds_long = prothro,
             time_eval = 0:12, L_inner = 50, trt_name = "treat",
             time_var = "time", n_mcmc = 500, seed = 15)

joint_data <- med_jm$summary %>%
  transmute(time, effect = as.character(effect), estimate, lower, upper,
            model = "Joint model")

## Additive hazards dynamic path analysis ######################################

prothro_cp <- prothro %>%
  transmute(subject = id,
            start   = as.numeric(start),
            stop    = as.numeric(stop),
            event   = as.integer(event),                    # interval-level
            pro     = as.numeric(pro),
            treat   = as.numeric(treat == "prednisone"))    # prednisone = 1

s_dpa <- {

  dpa(Surv(start, stop, event) ~ pro + treat, list(pro ~ treat),
      id = "subject", data = prothro_cp, boot.n = 500)
}

direct_e   <- effect(treat ~ outcome, s_dpa)
indirect_e <- effect(treat ~ pro ~ outcome, s_dpa)
total_e    <- sum(direct_e, indirect_e)

aalen_data <- bind_rows(
  tidy_dpa(total_e,    "Total"),
  tidy_dpa(direct_e,   "Direct"),
  tidy_dpa(indirect_e, "Indirect")
) %>% mutate(model = "Additive hazards")

combined_cirrhosis <- bind_rows(aalen_data, joint_data) %>%
  mutate(effect = factor(effect, levels = c("Total", "Direct", "Indirect")),
         model  = factor(model,  levels = c("Additive hazards", "Joint model")))


## Path components ############################################################

## additive hazards: cumulative treatment -> mediator and mediator -> outcome
paths_ah <- bind_rows(
  tidy_dpa(effect(treat ~ pro, s_dpa),   PATH_LVLS[1]),
  tidy_dpa(effect(pro ~ outcome, s_dpa), PATH_LVLS[2])
) %>% mutate(study = "Cirrhosis (prothrombin)")

## joint model: posterior between-arm trajectory difference, and the
## (constant) hazard ratio per unit prothrombin
grid_c   <- seq(0, 12, length.out = 200)
paths_jm <- bind_rows(
  jm_apath(jointfit, prothro, grid_c, trt_name = "treat", time_var = "time",
           study = "Cirrhosis (prothrombin)"),
  jm_bpath(jointfit, grid_c, study = "Cirrhosis (prothrombin)"))


## Save results ################################################################

readr::write_csv(combined_cirrhosis, file.path(OUT_DIR, "effects_cirrhosis.csv"))
readr::write_csv(paths_ah, file.path(OUT_DIR, "paths_ah_cirrhosis.csv"))
readr::write_csv(paths_jm, file.path(OUT_DIR, "paths_jm_cirrhosis.csv"))

## effects at selected years (additive hazards: value of the step function at
## that time; NA after the last event time)
at_years <- c(3, 6, 9, 12)
key_numbers <- combined_cirrhosis %>%
  group_by(model, effect) %>%
  reframe(year = at_years,
          estimate = approx(time, estimate, xout = at_years, method = "constant", rule = 1)$y,
          lower    = approx(time, lower,    xout = at_years, method = "constant", rule = 1)$y,
          upper    = approx(time, upper,    xout = at_years, method = "constant", rule = 1)$y)
cat("\nEffects of prednisone at selected years (AH: cumulative hazard; JM: cumulative risk):\n")
print(as.data.frame(key_numbers), digits = 3, row.names = FALSE)
readr::write_csv(key_numbers, file.path(OUT_DIR, "key_numbers_cirrhosis.csv"))


## Figures ####################################################################

fig_layout1 <- make_composite(
  combined = combined_cirrhosis, ah_paths = paths_ah, jm_paths = paths_jm,
  xlab = "Years after randomization",
  title = "Liver cirrhosis: prednisone, prothrombin (N = 488)",
  a_lab = "Prednisone → prothrombin", b_lab = "Prothrombin → mortality",
  x_breaks = c(0, 3, 6, 9, 12))
ggsave(file.path(OUT_DIR, "figure_cirrhosis_composite.pdf"), fig_layout1,
       width = 9, height = 10, device = cairo_pdf)

fig_layout2 <- make_composite_by_method(
  combined = combined_cirrhosis, ah_paths = paths_ah, jm_paths = paths_jm,
  xlab = "Years after randomization",
  title = "Liver cirrhosis: prednisone, prothrombin (N = 488)",
  a_lab = "Prednisone → prothrombin", b_lab = "Prothrombin → mortality",
  x_breaks = c(0, 3, 6, 9, 12))
ggsave(file.path(OUT_DIR, "figure_cirrhosis_composite_bymethod.pdf"), fig_layout2,
       width = 14, height = 7.5, device = cairo_pdf)

writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
