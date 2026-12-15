# WP2 2026-12-15: append after successful WP1 script, or run in same session.
# Preserve original sample, childhood scores, event definitions and scaling.
wp2_four <- model_army_all
wp2_four$.id_stack <- seq_len(nrow(wp2_four))
wp2_tests <- c('raw_points_testA','raw_points_testB','raw_points_testC')
wp2_events <- c('All-cause'='ev_allcause', Intrinsic='ev_intrinsic', Cancer='ev_cancer', Cardiovascular='ev_cvd', Respiratory='ev_resp', External='ev_external', Other='ev_other', Accidental='ev2_accidental', Suicide='ev2_suicide')
stopifnot(nrow(wp2_four)==9412, !anyDuplicated(wp2_four$ID),
          all(complete.cases(wp2_four[,c(wp2_tests,'child_g_z','army_g_z','army_g_resid','z_parentedu_mean','start_age','stop_age','cohort',unname(wp2_events))])),
          all(colSums(wp2_four[,unname(wp2_events)])==c(2247,1915,768,571,88,332,488,169,118)))
wp2_three <- wp2_four
wp2_three$army_g_z <- NA_real_
wp2_three$army_g_resid <- NA_real_
wp2_three$army_g_resid_z <- NA_real_
wp2_factors <- list()
for (co in levels(factor(wp2_four$cohort))) {
  ix <- which(wp2_four$cohort==co)
  fa <- factanal(wp2_four[ix,wp2_tests], factors=1, scores='regression')
  score <- fa$scores[,1]
  # Orient toward higher performance on the original adolescent factor.
  if (cor(score,wp2_four$army_g_z[ix])<0) score <- -score
  wp2_three$army_g_z[ix] <- as.numeric(scale(score))
  r <- resid(lm(army_g_z ~ child_g_z, data=wp2_three[ix,]))
  wp2_three$army_g_resid[ix] <- r
  wp2_three$army_g_resid_z[ix] <- as.numeric(scale(r))
  wp2_factors[[co]] <- fa
  cat('\nWP2: cohort',co,'three-test loadings (original factor orientation)\n')
  print(fa$loadings)
  print(c(N=length(ix), child_army4=cor(wp2_four$child_g_z[ix],wp2_four$army_g_z[ix]),
          child_army3=cor(wp2_three$child_g_z[ix],wp2_three$army_g_z[ix]),
          army3_army4=cor(wp2_three$army_g_z[ix],wp2_four$army_g_z[ix]),
          resid3_resid4=cor(r,wp2_four$army_g_resid[ix]),
          resid_sd4=sd(wp2_four$army_g_resid[ix]),resid_sd3=sd(r),
          child_resid3=cor(wp2_three$child_g_z[ix],r)))
}
wp2_fit <- function(d, ev, adjusted=TRUE) {
  f <- as.formula(paste0('Surv(start_age, stop_age, ',ev,') ~ child_g_z + army_g_resid + ',if(adjusted) 'z_parentedu_mean + ' else '', 'strata(cohort)'))
  m <- coxph(f,data=d)
  stopifnot(m$n==nrow(d),m$nevent==sum(d[[ev]]))
  m
}
wp2_extract <- function(m) {
  s <- summary(m)
  data.frame(N=m$n, events=m$nevent, term=rownames(s$coefficients), HR=s$conf.int[,1], lower=s$conf.int[,3],upper=s$conf.int[,4],p=s$coefficients[,5],row.names=NULL)
}
wp2_models <- list(); wp2_tables <- list()
for (battery in c('four','three')) {
  d <- if(battery=='four') wp2_four else wp2_three
  for (outcome in names(wp2_events)) {
    key <- paste(battery,outcome,sep='_')
    m <- wp2_fit(d,wp2_events[[outcome]])
    wp2_models[[key]] <- m
    wp2_tables[[key]] <- cbind(battery=battery,outcome=outcome,wp2_extract(m))
  }
  key <- paste0(battery,'_All-cause_unadjusted')
  wp2_models[[key]] <- wp2_fit(d,'ev_allcause',FALSE)
  wp2_tables[[key]] <- cbind(battery=battery,outcome='All-cause unadjusted',wp2_extract(wp2_models[[key]]))
}
wp2_results <- do.call(rbind,wp2_tables)
cat('\nWP2: FOUR- AND THREE-TEST COX MODELS (original g-unit scaling)\n')
print(wp2_results,row.names=FALSE,digits=4)
# Same stacked Cox specification and robust Wald tests as WP1.
wp2_pairs <- list(c('Cancer','Accidental'),c('Cancer','Suicide'),c('Intrinsic','Suicide'),c('Accidental','Suicide'),c('Intrinsic','External'))
wp2_het_models <- list(); wp2_het_tables <- list()
for (battery in c('four','three')) {
  d <- if(battery=='four') wp2_four else wp2_three
  for (pair in wp2_pairs) {
    a <- pair[1]; b <- pair[2]
    key <- paste(battery,a,b,sep='_')
    st <- make_stack(d,wp2_events[[a]],wp2_events[[b]],a,b)
    m <- coxph(Surv(start_age,stop_age,event_stack) ~ child_g_z*cause_group + army_g_resid*cause_group + z_parentedu_mean + strata(cohort,cause_group) + cluster(.id_stack),data=st)
    stopifnot(m$n==2*nrow(d),m$nevent==sum(d[[wp2_events[[a]]]])+sum(d[[wp2_events[[b]]]]))
    wp2_het_models[[key]] <- m
    cat('\nWP2 HETEROGENEITY:',key,'\n')
    print(summary(m)); test_interactions(m)
    cn <- names(coef(m))
    ci <- grep('child_g_z:cause_group|cause_group.*:child_g_z',cn,value=TRUE)
    ri <- grep('army_g_resid:cause_group|cause_group.*:army_g_resid',cn,value=TRUE)
    stopifnot(length(ci)==1,length(ri)==1)
    wald <- function(terms,label) {
      beta <- coef(m)[terms]; V <- vcov(m)[terms,terms,drop=FALSE]
      chi <- as.numeric(t(beta)%*%solve(V,beta)); df <- length(beta)
      se <- sqrt(diag(V))
      data.frame(battery=battery,comparison=paste(a,b,sep=' vs '),term=label,
        HR=if(df==1) exp(beta) else NA_real_,lower=if(df==1) exp(beta-1.96*se) else NA_real_,upper=if(df==1) exp(beta+1.96*se) else NA_real_,chi_square=chi,df=df,p=pchisq(chi,df,lower.tail=FALSE),row.names=NULL)
    }
    wp2_het_tables[[key]] <- rbind(wald(ci,'Childhood level'),wald(ri,'Adolescent change'),wald(c(ci,ri),'Joint'))
  }
}
wp2_heterogeneity <- do.call(rbind,wp2_het_tables)
cat('\nWP2: HETEROGENEITY SUMMARY (nominal exploratory p-values)\n')
print(wp2_heterogeneity,row.names=FALSE,digits=4)
# Do not reuse four-test measurement-error calibration for three-test scores.
# Original model_army_all and WP1 results are untouched.
