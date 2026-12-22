# FINAL REVISION CHECKS - 22 December 2026
# Updated: include cohort-specific suicide mortality (S3C/D and S5C/D).
# Run AFTER the corrected revision master has completed in the same R session.
# This script makes no changes to the original data, models, or figures.
# All output is aggregate and printed to the console for screenshots.

local({
  library(survival)

  # Confirm we are using the corrected analytic sample and event definitions.
  d <- model_army_all
  stopifnot(nrow(d) == 9412, !anyDuplicated(d$ID),
            sum(d$death) == 2247,
            sum(d$ev2_accidental) == 169,
            sum(d$ev2_suicide) == 118,
            sum(d$ev_external) == 332,
            sum(d$ev_intrinsic) == 1915)

  cat("\n===== 1. EVENT COUNTS BY COHORT =====\n")
  print(with(d, table(cohort, ev2_accidental)))
  print(with(d, table(cohort, ev2_suicide)))

  # Use the original contextual-variable data frames, but explicitly obtain
  # event indicators from the verified corrected pooled dataset by ID.
  refresh <- function(x, co) {
    stopifnot(!anyDuplicated(x$ID), nrow(x) == sum(d$cohort == co))
    ix <- match(x$ID, d$ID)
    stopifnot(!anyNA(ix), all(as.character(d$cohort[ix]) == co))
    stopifnot(all(x$death == d$death[ix]),
              all(x$start_age == d$start_age[ix]),
              all(x$stop_age == d$stop_age[ix]))
    x$ev2_accidental <- d$ev2_accidental[ix]
    x$ev2_suicide <- d$ev2_suicide[ix]
    x
  }
  d48 <- refresh(model_army_data1948, "1948")
  d53 <- refresh(model_army_data1953, "1953")

  # Refit the original supplementary models and repeat the identical
  # specifications for suicide. No new covariates or alternative samples.
  # S2 and S4: all-cause; S3/S5 A-B: accidental; S3/S5 C-D: suicide.
  basic <- "child_g_z + army_g_resid"
  adj48 <- paste(basic, "+ z_parentedu_mean + RS6ROTJ + paternal_occ_cat")
  adj53 <- paste(basic, "+ z_parentedu_mean + army_edu_sko12 +",
                 "dis_no_psych + psych_no_substance + any_substance_abuse + SYN")

  fit <- function(dat, event, rhs) {
    coxph(as.formula(paste0("Surv(start_age, stop_age, ",event,") ~ ",rhs)),
          data=dat)
  }

  models <- list(
    S2A=fit(d48, "death", basic),
    S2B=fit(d48, "death", adj48),
    S3A=fit(d48, "ev2_accidental", basic),
    S3B=fit(d48, "ev2_accidental", adj48),
    S3C=fit(d48, "ev2_suicide", basic),
    S3D=fit(d48, "ev2_suicide", adj48),
    S4A=fit(d53, "death", basic),
    S4B=fit(d53, "death", adj53),
    S5A=fit(d53, "ev2_accidental", basic),
    S5B=fit(d53, "ev2_accidental", adj53),
    S5C=fit(d53, "ev2_suicide", basic),
    S5D=fit(d53, "ev2_suicide", adj53)
  )
  stopifnot(models$S3A$nevent + models$S5A$nevent == 169,
            models$S3C$nevent + models$S5C$nevent == 118,
            models$S2A$nevent + models$S4A$nevent == 2247,
            models$S3A$n == models$S3C$n,
            models$S3B$n == models$S3D$n,
            models$S5A$n == models$S5C$n,
            models$S5B$n == models$S5D$n)

  cat("\n===== 2. SUPPLEMENTARY TABLES S2-S5 =====\n")
  show_model <- function(m, label) {
    s <- summary(m)
    cat("\n", label, ": N =",m$n, "; deaths =",m$nevent,"\n",sep=" ")
    out <- data.frame(
      Predictor=rownames(s$coefficients),
      HR_CI=sprintf("%.3f (%.3f-%.3f)",s$conf.int[,1],
                    s$conf.int[,3],s$conf.int[,4]),
      p=format.pval(s$coefficients[,5],digits=3,eps=1e-16),
      row.names=NULL)
    print(out,row.names=FALSE,right=FALSE)
  }
  for (nm in names(models)) show_model(models[[nm]],nm)

  cat("\n===== 3. RESIDUALIZATION BY COHORT =====\n")
  rr <- do.call(rbind,lapply(split(d,d$cohort),function(x) {
    m <- lm(army_g_z ~ child_g_z,data=x)
    data.frame(N=nrow(x), slope=unname(coef(m)[2]),
      r_child_army=cor(x$child_g_z,x$army_g_z),
      r_child_resid=cor(x$child_g_z,x$army_g_resid),
      residual_SD=sd(x$army_g_resid),
      max_resid_difference=max(abs(resid(m)-x$army_g_resid)))
  }))
  print(rr,digits=7)
  cat("Pooled residual SD:",sd(d$army_g_resid),"\n")

  cat("\n===== 4. PRIMARY ALL-CAUSE: BOTH SCALES =====\n")
  m <- coxph(Surv(start_age,stop_age,ev_allcause) ~
             child_g_z + army_g_resid + z_parentedu_mean + strata(cohort),
             data=d)
  show_model(m,"Primary per g unit")
  # Convert the exact coefficient and its CI to one pooled residual SD.
  s <- summary(m)
  ci <- s$conf.int["army_g_resid",c(1,3,4)]
  sd_res <- sd(d$army_g_resid)
  cat("Change per pooled residual SD: ",
      sprintf("%.3f (%.3f-%.3f)",ci[1]^sd_res,ci[2]^sd_res,ci[3]^sd_res),
      "\n",sep="")
  # Original sensitivity model standardized the residual within each cohort.
  mz <- coxph(Surv(start_age,stop_age,ev_allcause) ~
              child_g_z + army_g_resid_z + z_parentedu_mean + strata(cohort),
              data=d)
  show_model(mz,"Sensitivity: residual standardized within cohort")

  cat("\n===== 5. INTRINSIC VS EXTERNAL HETEROGENEITY =====\n")
  # Retrieve the already-computed WP2 contrast, without refitting WP2.
  if (exists("wp2_heterogeneity",inherits=TRUE)) {
    h <- wp2_heterogeneity
    h <- h[h$comparison=="Intrinsic vs External",
           c("battery","comparison","term","chi_square","df","p")]
    if (nrow(h)>0) print(h,row.names=FALSE,digits=5)
    else cat("No intrinsic/external rows found in wp2_heterogeneity.\n")
  } else {
    cat("wp2_heterogeneity is unavailable; run the existing WP2 block first.\n")
  }

  cat("\n===== 6. RELIABILITY: OLE'S REQUESTED NUMBERS =====\n")
  # Same equal-error model and observed r as the existing CR2 block.
  r <- cor(d$child_g_z,d$army_g_z)
  anchor_table <- do.call(rbind,lapply(c(.861,.891,.920),function(c_lat) {
    s2 <- 1/c_lat^2 - 1
    rel <- (r^2*s2 + sqrt(r^4*s2^2 + 4*r^2))/2
    data.frame(stability=c_lat, rel13=rel,
               share_pct=100*s2/(s2+(1-rel)^2))
  }))
  cat("Observed correlation:",r,"\n")
  cat("Change share across the external anchor CI (not the broad grid):\n")
  print(anchor_table,row.names=FALSE,digits=5)

  if (exists("build_K",mode="function",inherits=TRUE)) {
    terms <- c("child_g_z","army_g_resid")
    b <- coef(m)[terms]
    V <- vcov(m)[terms,terms,drop=FALSE]
    endpoint_table <- do.call(rbind,lapply(c(.78,.92),function(rel) {
      s2 <- (rel^2/r^2 - 1)/rel
      if (s2 <= 0) return(NULL)
      K <- build_K(rel,s2)
      bc <- (K %*% b)[2]
      se <- sqrt((K %*% V %*% t(K))[2,2])
      data.frame(rel13=rel, share_pct=100*s2/(s2+(1-rel)^2),
                 HR=exp(bc), low=exp(bc-1.96*se), high=exp(bc+1.96*se))
    }))
    cat("All-cause change HRs and conditional 95% CIs at .78 and .92:\n")
    print(endpoint_table,row.names=FALSE,digits=5)
  } else {
    cat("build_K unavailable; obtain the all-cause CR2 rows from the master script.\n")
  }

  cat("\n===== 7. SOFTWARE VERSIONS =====\n")
  print(R.version.string)
  print(packageVersion("survival"))
  if (requireNamespace("dplyr",quietly=TRUE)) print(packageVersion("dplyr"))
  if (requireNamespace("ggplot2",quietly=TRUE)) print(packageVersion("ggplot2"))
  cat("\n===== CHECKS COMPLETE =====\n")
})
