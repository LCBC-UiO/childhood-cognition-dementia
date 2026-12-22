# ADD-ON: COHORT-SPECIFIC INTRINSIC AND EXTERNAL MORTALITY
# 22 December 2026
#
# Run in the same R session AFTER the corrected revision master.
# No need to rerun the master if its objects are still in memory.
# Uses the same samples, predictors and covariates as Tables S2A/B and S4A/B.
# Prints only the eight new supplementary models to the console.
# No changes to existing data, models, figures or files.

local({
  library(survival)

  # Verify the corrected event definitions and analytic sample.
  d <- model_army_all
  stopifnot(nrow(d) == 9412, !anyDuplicated(d$ID),
            sum(d$death) == 2247,
            sum(d$ev_intrinsic) == 1915,
            sum(d$ev_external) == 332,
            all(d$ev_intrinsic + d$ev_external == d$death))

  # Transfer the corrected cause-specific event indicators by ID
  # into the original cohort-specific contextual-variable datasets.
  refresh <- function(x, co) {
    stopifnot(!anyDuplicated(x$ID), nrow(x) == sum(d$cohort == co))
    ix <- match(x$ID, d$ID)
    stopifnot(!anyNA(ix), all(as.character(d$cohort[ix]) == co),
              all(x$death == d$death[ix]),
              all(x$start_age == d$start_age[ix]),
              all(x$stop_age == d$stop_age[ix]))
    x$ev_intrinsic <- d$ev_intrinsic[ix]
    x$ev_external <- d$ev_external[ix]
    x
  }

  d48 <- refresh(model_army_data1948, "1948")
  d53 <- refresh(model_army_data1953, "1953")

  # Identical specifications to the previously fitted S2/S4 models:
  # childhood cognitive level (z) and adolescent change (residual g).
  basic <- "child_g_z + army_g_resid"
  adj48 <- paste(basic, "+ z_parentedu_mean + RS6ROTJ + paternal_occ_cat")
  adj53 <- paste(basic, "+ z_parentedu_mean + army_edu_sko12 +",
                 "dis_no_psych + psych_no_substance + any_substance_abuse + SYN")

  # Cause-specific Cox models on the attained-age time scale.
  # Deaths from other causes are censored at their observed stop_age.
  fit <- function(dat, event, rhs) {
    coxph(as.formula(paste0("Surv(start_age, stop_age, ", event, ") ~ ", rhs)),
          data = dat)
  }

  models <- list(
    S2C = fit(d48, "ev_intrinsic", basic),
    S2D = fit(d48, "ev_intrinsic", adj48),
    S2E = fit(d48, "ev_external", basic),
    S2F = fit(d48, "ev_external", adj48),
    S4C = fit(d53, "ev_intrinsic", basic),
    S4D = fit(d53, "ev_intrinsic", adj53),
    S4E = fit(d53, "ev_external", basic),
    S4F = fit(d53, "ev_external", adj53)
  )

  # Check that the denominators match Tables S2A/B and S4A/B
  # and that the two broad cause groups exhaust all deaths.
  stopifnot(models$S2C$n == 5001, models$S2E$n == 5001,
            models$S2D$n == 4779, models$S2F$n == 4779,
            models$S4C$n == 4411, models$S4E$n == 4411,
            models$S4D$n == 4353, models$S4F$n == 4353,
            models$S2C$nevent + models$S4C$nevent == 1915,
            models$S2E$nevent + models$S4E$nevent == 332,
            models$S2C$nevent + models$S2E$nevent == 1416,
            models$S2D$nevent + models$S2F$nevent == 1340,
            models$S4C$nevent + models$S4E$nevent == 831,
            models$S4D$nevent + models$S4F$nevent == 818)

  # Print three decimals to allow accurate rounding for the SI.
  show_model <- function(m, label) {
    s <- summary(m)
    cat("\n", label, ": N = ", m$n, "; deaths = ", m$nevent, "\n", sep = "")
    out <- data.frame(
      Predictor = rownames(s$coefficients),
      HR_CI = sprintf("%.3f (%.3f-%.3f)", s$conf.int[, 1],
                      s$conf.int[, 3], s$conf.int[, 4]),
      p = format.pval(s$coefficients[, 5], digits = 3, eps = 1e-16),
      row.names = NULL
    )
    print(out, row.names = FALSE, right = FALSE)
  }

  cat("\n===== 1948 COHORT: INTRINSIC AND EXTERNAL MORTALITY =====\n")
  for (nm in c("S2C", "S2D", "S2E", "S2F"))
    show_model(models[[nm]], nm)

  cat("\n===== 1953 COHORT: INTRINSIC AND EXTERNAL MORTALITY =====\n")
  for (nm in c("S4C", "S4D", "S4E", "S4F"))
    show_model(models[[nm]], nm)

  cat("\n===== ALL CHECKS PASSED =====\n")
})
