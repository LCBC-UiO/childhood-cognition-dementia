###############################################################################
## Add-on analyses for the ARTh revision
## Childhood inductive reasoning, CVD/cardiometabolic morbidity and dementia
##
## Drop these blocks into current in-vault script (they use the same
## objects/variable names). Names to double-check against current code
## are flagged with  ### CHECK NAME .
##
## Assumes I already have:
##   cox_ugu1948      : main 1948 analysis data frame (one row per person)
##   cox_all          : primary Cox model
##                      coxph(Surv(start_age, end_age, dementia_any) ~
##                            z_TS6IITP + z_TS6ISTP + z_TS6IVOTP +
##                            z_parentedu_mean + sex01, data = cox_ugu1948)
##   cox_ugu1948_tv   : the tmerge (counting-process) data set for the
##                      time-varying morbidity models              ### CHECK NAME
###############################################################################

library(survival)

## ===========================================================================
## 1. Proportional-hazards assumption (Schoenfeld residuals + GLOBAL test)
##    -> reports the global p-value quoted in the paper (~0.59)
## ===========================================================================
ph_primary <- cox.zph(cox_all)
print(ph_primary)          # per-covariate rows + a GLOBAL row (the reported p)
# plot(ph_primary)         # optional: Schoenfeld residual plots per covariate


## ===========================================================================
## 2. Fine-Gray competing-risk model, FULL primary covariate set
##    My earlier version dropped spatial + verbal; this matches the primary
##    Cox model (all three cognitive scores + parental education + sex).
##
##    Status coding: 0 = censored, 1 = dementia (event of interest),
##                   2 = death before dementia (competing event).
##    NB: a dementia case who later dies is still coded 1 (dementia observed
##    first), which the ifelse() below handles because dementia is tested first.
## ===========================================================================

## ---- Option A: cmprsk::crr (same engine already used, just full covars)
## Because every participant enters follow-up at ~age 13 in 1961, start_age is
## nearly constant, so time-on-study (end_age - start_age) and the age scale
## give essentially the same risk set here.
library(cmprsk)

fg_data <- subset(cox_ugu1948,
                  !is.na(z_TS6IITP) & !is.na(z_TS6ISTP) & !is.na(z_TS6IVOTP) &
                  !is.na(z_parentedu_mean) & !is.na(sex01))

fg_data$status_cr <- with(fg_data,
  ifelse(dementia_any == 1L, 1,
  ifelse(!is.na(CDR_death_date), 2, 0)))                    ### CHECK NAME: CDR_death_date
fg_data$ftime <- fg_data$end_age - fg_data$start_age

covs <- model.matrix(~ z_TS6IITP + z_TS6ISTP + z_TS6IVOTP +
                        z_parentedu_mean + sex01, data = fg_data)[, -1]

fg_crr <- crr(ftime = fg_data$ftime, fstatus = fg_data$status_cr,
              cov1 = covs, failcode = 1, cencode = 0)
summary(fg_crr)     # exp(coef) for z_TS6IITP = subdistribution HR (SHR)

## ---- Option B (cleaner, age timescale via survival::finegray) ----------
## Gives a Fine-Gray weighted data set, then an ordinary weighted Cox model.
cox_ugu1948$cr_status <- factor(
  with(cox_ugu1948,
       ifelse(dementia_any == 1L, "dementia",
       ifelse(!is.na(CDR_death_date), "death", "censor"))),  ### CHECK NAME: CDR_death_date
  levels = c("censor", "dementia", "death"))

## age scale with delayed entry (start_age); if finegray objects to the
## (start, stop) form, use Surv(ftime, cr_status) instead — equivalent here
## because start_age is ~constant.
fg <- finegray(Surv(start_age, end_age, cr_status) ~ ., data = cox_ugu1948,
               etype = "dementia")

fg_cox <- coxph(Surv(fgstart, fgstop, fgstatus) ~
                  z_TS6IITP + z_TS6ISTP + z_TS6IVOTP + z_parentedu_mean + sex01,
                weight = fgwt, data = fg)
summary(fg_cox)     # exp(coef) for z_TS6IITP = subdistribution HR


## ===========================================================================
## 3. Time-varying "morbidity must precede dementia" sanity checks
##    Confirms no morbidity diagnosis is counted ON or AFTER the dementia event
##    (the 15th-of-month birth-date approximation can create ties).
## ===========================================================================

## (a) tmerge bookkeeping: the "tcount" table shows where each tdc() value fell.
##     Look for anything landing on the trailing/boundary of the event interval.
attr(cox_ugu1948_tv, "tcount")                              ### CHECK NAME: cox_ugu1948_tv

## (b) Direct check on the person-level data: among dementia cases, every
##     morbidity age should be STRICTLY LESS THAN the dementia age.
##     Each line should return 0.
cases <- subset(cox_ugu1948, dementia_any == 1L)
c(CCI      = sum(cases$CCI_event_age >= cases$end_age, na.rm = TRUE),   ### CHECK NAMEs
  CVD      = sum(cases$cvd_any_age   >= cases$end_age, na.rm = TRUE),
  diabetes = sum(cases$diabetes_age  >= cases$end_age, na.rm = TRUE))
## If any are > 0, those are ties/look-ahead cases. To enforce "strictly
## before", switch the covariate on only when diagnosis age < end_age, e.g.
## build the tdc() age as: ifelse(dx_age < end_age, dx_age, NA).


## ===========================================================================
## 4. Sex-stratified models (descriptive; underpowered) — full primary covars
##    sex omitted (constant within each subset). Matches Table S6.
## ===========================================================================
cox_men <- coxph(Surv(start_age, end_age, dementia_any) ~
                   z_TS6IITP + z_TS6ISTP + z_TS6IVOTP + z_parentedu_mean,
                 data = subset(cox_ugu1948, sex01 == 0))
cox_women <- coxph(Surv(start_age, end_age, dementia_any) ~
                     z_TS6IITP + z_TS6ISTP + z_TS6IVOTP + z_parentedu_mean,
                   data = subset(cox_ugu1948, sex01 == 1))
summary(cox_men)     # men:   z_TS6IITP HR (95% CI), n events
summary(cox_women)   # women: z_TS6IITP HR (95% CI), n events


## ===========================================================================
## 5. Reproducibility footer for the public repo
## ===========================================================================
sessionInfo()        # paste output (or use renv::snapshot()) so package
                     # versions are recorded alongside the code
