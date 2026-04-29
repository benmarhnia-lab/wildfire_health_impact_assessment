######################
#### Title: 3_health_impact_assessment.R
#### Purpose: conduct helath impact assessments
#### written by Chen Chen
######################

library(data.table)
library(msm)

indir1 <- "health_data"
indir2 <- "other_data"
outdir1 <- "cal_wildfire_hia"
if (!file.exists(file.path(outdir1, "results"))) dir.create(file.path(outdir1, "results"))

################################################################################
## Below are health impact assessment for binary and linear CRF
################################################################################
sink(file.path(outdir1, "results", "binary_linear_hia_040725.txt"))
##################
outcome <- "respiratory"
N <- 1000 ## number of random samples for MCMC

ha <- fread(file.path(indir1, "combo_99_19_patzip_cvd_resp_EM.csv"))
names(ha)[1:2] <- c("zcta", "date")
## Focus on overall population
ha <- ha[ha$date > as.Date("2007-12-31") & ha$date < as.Date("2019-01-01"), 
         .(zcta, date, respiratory)]
ha$year <- year(ha$date)

out1 <- fread(file.path(outdir1, "results", "binary_linear_state_model_summary.csv"))
nn <- nrow(out)
out <- out[rep(out[, .I], 12)]
out$year <- rep(c(2008:2018, "all"), each=nn)
out$hia_crf <- "state_period_delta" ## used delta method to calculate confidence interval
out$hia_exposure <- "zcta"
out$hia_count <- "wf_days" ## used only wf days for counts of hospitalization and delta pm for OR
temp <- out
temp$hia_count <- "all_days"## used all days for counts of hospitalization and delta pm for OR 
out <- rbind(out, temp)
temp1 <- temp2 <- out
temp1$hia_crf <- "state_period_mcmc" ## use MCMC to calculate confidence interval
out <- rbind(out, temp1)
temp2$hia_crf <- "state_period_direct" ## use MCMC to calculate confidence interval
out <- rbind(out, temp2)

out$deltapm <- out$an <- out$an.se <- out$an.ll <- out$an.ul <- NA
out$used.zcta <- out$exposed.zcta <- out$case.count <- out$exposed.zcta.day <- 0

for (dataset_ in c("cmaq", "childs", "aguilera", "emory")) {
  locs <- which(out$dataset==dataset_)
  exposure <- fread(file.path(outdir1, "data", paste0(dataset_, "_daily_zcta.csv")))
  exposure$year <- year(exposure$date)
  names(exposure)[1] <- "zcta"
  
  exposure <- exposure[exposure$zcta %in% ha$zcta, ]
  
  for (i in locs) {
    if (out$year[i]=="all") {
      new <- copy(exposure)
      ha.new <- copy(ha)
    } else {
      new <- exposure[exposure$year==out$year[i], ]
      ha.new <- ha[ha$year==out$year[i], ]
    }
    
    ha.new <- ha.new[ha.new$zcta %in% new$zcta, ]
    
    if (out$type[i] =="binary") {
      names(new)[4] <- "smoke_pm25"
      
      if (out$threshold[i] =="0") {
        new[, wf:= as.numeric(smoke_pm25 > as.numeric(out$threshold[i]))]
      } else {
        new[, wf:= as.numeric(smoke_pm25 >= as.numeric(out$threshold[i]))]
      }
      
      cat("# of zctas with exposure data for", out$dataset[i], out$type[i], out$threshold[i], 
          out$estimate[i], out$year[i], "is", length(unique(new$zcta)), "\n")
      cat("# of zctas with health data for", out$dataset[i], out$type[i], out$threshold[i], 
          out$estimate[i], out$year[i], "is", length(unique(ha.new$zcta)), "\n")
      out$exposed.zcta.day[i] <- sum(new$wf == 1)
      out$exposed.zcta[i] <- length(unique(new$zcta[new$wf == 1]))
      
      dt <- merge(new, ha.new, by = c("zcta", "date"), all.x = TRUE)
      out$used.zcta[i] <- length(unique(dt[!is.na(wf) & !is.na(eval(as.name(outcome))), zcta]))
      cat("# of zctas in final hia calculation for", out$dataset[i], out$type[i], out$threshold[i], 
          out$estimate[i], out$year[i], "is", out$used.zcta[i], "\n")
      
      if (out$hia_count[i] == "wf_days") {
        out$case.count[i] <- dt[dt$wf == 1, sum(eval(as.name(outcome)), na.rm=T)]
      } else if (out$hia_count[i] == "all_days") {
        out$case.count[i] <- dt[, sum(eval(as.name(outcome)), na.rm = T)]
      }
      
      out$deltapm[i] <- 1
      
    } else if (out$threshold[i] =="linear") {
      
      names(new)[4] <- "wf"
      
      cat("# of zctas with exposure data for", out$dataset[i], out$type[i], out$threshold[i], 
          out$estimate[i], out$year[i], "is", length(unique(new$zcta)), "\n")
      cat("# of zctas with health data for", out$dataset[i], out$type[i], out$threshold[i], 
          out$estimate[i], out$year[i], "is", length(unique(ha.new$zcta)), "\n")
      out$exposed.zcta.day[i] <- sum(new$wf > 0)
      out$exposed.zcta[i] <- length(unique(new$zcta[new$wf > 0]))
      
      dt <- merge(new, ha.new, by = c("zcta", "date"), all.x = TRUE)
      out$used.zcta[i] <- length(unique(dt[!is.na(wf) & !is.na(eval(as.name(outcome))), zcta]))
      cat("# of zctas in final hia calculation for", out$dataset[i], out$type[i], out$threshold[i], 
          out$estimate[i], out$year[i], "is", out$used.zcta[i], "\n")
      
      if (out$hia_count[i] == "wf_days") {
        out$case.count[i] <- dt[dt$wf > 0, sum(eval(as.name(outcome)), na.rm=T)]
        out$deltapm[i] <- mean(dt$wf[dt$wf > 0], na.rm=TRUE)
      } else if (out$hia_count[i] == "all_days") {
        out$case.count[i] <- dt[, sum(eval(as.name(outcome)), na.rm=T)]
        out$deltapm[i] <- mean(dt$wf, na.rm=TRUE)
      }
      
    }
    
    case.count <- out$case.count[i]
    deltapm <- out$deltapm[i]    
    out$an[i] <- (1-1/(exp(log(out$est[i])*deltapm))) * case.count
    if (out$hia_crf[i]=="state_period_delta") {
      out$an.se[i] <- deltamethod(~(1-1/(exp(x1*deltapm))) * case.count,
                                  mean = log(out$est[i]), 
                                  cov = (out$se[i])^2)
      out$an.ll[i] <- out$an[i] - 1.96 * out$an.se[i]
      out$an.ul[i] <- out$an[i] + 1.96 * out$an.se[i]
    } else if (out$hia_crf[i]=="state_period_mcmc") {
      set.seed(824)
      rs <- rnorm(n=N, mean=log(out$est[i]), sd=out$se[i])
      rs.est <- (1-1/(exp(rs*deltapm))) * case.count
      out$an.ll[i] <- quantile(rs.est, 0.025)
      out$an.ul[i] <- quantile(rs.est, 0.975)
    } else if (out$hia_crf[i]=="state_period_direct") {
      out$an.ll[i] <- (1-1/exp((log(out$est[i]) - out$se[i]) * deltapm)) * case.count
      out$an.ul[i] <- (1-1/exp((log(out$est[i]) + out$se[i]) * deltapm)) * case.count
    }
    
  }
}

write.csv(out, file.path(outdir1, "results", "an_binary_linear_state_hia_040725.csv"), row.names = FALSE)
##################
sink()


################################################################################
## Below are health impact assessment for binary and linear CRF considering subgroups
################################################################################
sink(file.path(outdir1, "results", "binary_linear_hia_race_age_040725.txt"))
### calculate overall hia using age and race specific OR
### delta method and mcmc to calculate the sum of age and race specific hia
##################
N <- 1000 ## number of random samples for MCMC

ha <- fread(file.path(indir1, "combo_99_19_patzip_cvd_resp_EM.csv"))
names(ha)[1:2] <- c("zcta", "date")
## combine other, native and raceunknown for statistical power consideration
ha$respiratory_raceother <- ha$respiratory_other + ha$respiratory_native + ha$respiratory_raceunknown
## create few age groups
ha$respiratory_age65up <- ha$respiratory_age65to74 + ha$respiratory_age75to84 + ha$respiratory_age85up

## Focus on subgroup population
ha <- ha[ha$date > as.Date("2007-12-31") & ha$date < as.Date("2019-01-01"), 
         .(zcta, date, respiratory_white, respiratory_black, respiratory_hispanic, 
           respiratory_asian, respiratory_raceother, 
           respiratory_age0to14, respiratory_age15to64, respiratory_age65up)]

ha$year <- year(ha$date)

out1 <- fread(file.path(outdir1, "results", "binary_linear_state_model_summary_race_age.csv"))
out <- rbind(out1, out2)
out$year <- "all"
out$hia_crf <- "state_period_delta"
out$hia_exposure <- "zcta"
out$hia_count <- "wf_days" ## used only wf days for counts of hospitalization and delta pm for OR in linear model
temp <- out[out$threshold=="linear", ]
temp$hia_count <- "all_days"## used all days for counts of hospitalization and delta pm for OR in linear model
out <- rbind(out, temp)
temp <- out
temp$hia_crf <- "state_period_mcmc" ## use MCMC to calculate confidence interval
out <- rbind(out, temp)

out$deltapm <- out$an <- out$an.se <- out$an.ll <- out$an.ul <- NA
out$used.zcta <- out$exposed.zcta <- out$case.count <- out$exposed.zcta.day <- 0

for (dataset_ in c("cmaq", "childs", "aguilera", "emory")) {
  locs <- which(out$dataset==dataset_)
  exposure <- fread(file.path(outdir1, "data", paste0(dataset_, "_daily_zcta.csv")))
  exposure$year <- year(exposure$date)
  names(exposure)[1] <- "zcta"
  
  for (i in locs) {
    if (out$year[i]=="all") {
      new <- copy(exposure)
      ha.new <- ha[, .(zcta, date, year, get(out$outcome[i]))]
    } else {
      new <- exposure[exposure$year==out$year[i], ]
      ha.new <- ha[ha$year==out$year[i], .(zcta, date, year, get(out$outcome[i]))]
    }
    names(ha.new)[4] <- "respiratory"
    
    if (out$type[i] =="binary") {
      names(new)[4] <- "smoke_pm25"
      
      if (out$threshold[i] =="0") {
        new[, wf:= as.numeric(smoke_pm25 > as.numeric(out$threshold[i]))]
      } else {
        new[, wf:= as.numeric(smoke_pm25 >= as.numeric(out$threshold[i]))]
      }
      
      
      cat("# of zctas with exposure data for", out$dataset[i], out$outcome[i], out$type[i], out$threshold[i], 
          out$estimate[i], out$year[i], "is", length(unique(new$zcta)), "\n")
      cat("# of zctas with health data for", out$dataset[i], out$type[i], out$outcome[i], out$threshold[i], 
          out$estimate[i], out$year[i], "is", length(unique(ha.new$zcta)), "\n")
      out$exposed.zcta.day[i] <- sum(new$wf == 1)
      out$exposed.zcta[i] <- length(unique(new$zcta[new$wf == 1]))
      
      dt <- merge(new, ha.new, by = c("zcta", "date"), all.x = TRUE)
      out$used.zcta[i] <- length(unique(dt[!is.na(wf) & !is.na(respiratory) & respiratory > 0, zcta]))
      cat("# of zctas in final hia calculation for", out$dataset[i],  out$outcome[i], out$type[i], out$threshold[i], 
          out$estimate[i], out$year[i], "is", out$used.zcta[i], "\n")
      
      if (out$hia_count[i] == "wf_days") {
        out$case.count[i] <- dt[dt$wf == 1, sum(respiratory, na.rm=T)]
      } else if (out$hia_count[i] == "all_days") {
        out$case.count[i] <- dt[,  sum(respiratory, na.rm=T)]
      }
      
      out$deltapm[i] <- 1
      
    } else if (out$threshold[i] =="linear") {
      
      names(new)[4] <- "wf"
      
      cat("# of zctas with exposure data for", out$dataset[i], out$outcome[i], out$type[i], out$threshold[i], 
          out$estimate[i], out$year[i], "is", length(unique(new$zcta)), "\n")
      cat("# of zctas with health data for", out$dataset[i], out$outcome[i], out$type[i], out$threshold[i], 
          out$estimate[i], out$year[i], "is", length(unique(ha.new$zcta)), "\n")
      out$exposed.zcta.day[i] <- sum(new$wf > 0)
      out$exposed.zcta[i] <- length(unique(new$zcta[new$wf > 0]))
      
      dt <- merge(new, ha.new, by = c("zcta", "date"), all.x = TRUE)
      out$used.zcta[i] <- length(unique(dt[!is.na(wf) & !is.na(respiratory) & respiratory > 0, zcta]))
      cat("# of zctas in final hia calculation for", out$dataset[i], out$outcome[i],  out$type[i], out$threshold[i], 
          out$estimate[i], out$year[i], "is", out$used.zcta[i], "\n")
      
      if (out$hia_count[i] == "wf_days") {
        out$case.count[i] <- dt[dt$wf > 0, sum(respiratory, na.rm=T)]
        out$deltapm[i] <- mean(dt$wf[dt$wf > 0], na.rm=TRUE)
      } else if (out$hia_count[i] == "all_days") {
        out$case.count[i] <- dt[, sum(respiratory, na.rm=T)]
        out$deltapm[i] <- mean(dt$wf, na.rm=TRUE)
      }
      
    }
    
    case.count <- out$case.count[i]
    deltapm <- out$deltapm[i]    
    out$an[i] <- (1-1/(exp(log(out$est[i])*deltapm))) * case.count
    if (out$hia_crf[i]=="state_period_delta") {
      out$an.se[i] <- deltamethod(~(1-1/(exp(x1*deltapm))) * case.count,
                                  mean = log(out$est[i]), 
                                  cov = (out$se[i])^2)
      out$an.ll[i] <- out$an[i] - 1.96 * out$an.se[i]
      out$an.ul[i] <- out$an[i] + 1.96 * out$an.se[i]
    } else if (out$hia_crf[i]=="state_period_mcmc") {
      set.seed(824)
      rs <- rnorm(n=N, mean=log(out$est[i]), sd=out$se[i])
      rs.est <- (1-1/(exp(rs*deltapm))) * case.count
      out$an.ll[i] <- quantile(rs.est, 0.025)
      out$an.ul[i] <- quantile(rs.est, 0.975)
    }
    
  }
}

write.csv(out, file.path(outdir1, "results", "an_binary_linear_state_hia_race_age_040725.csv"), row.names = FALSE)
##################

### calculate age and race specific hia using all group OR
### delta method and mcmc to calculate the sum of age and race specific hia
##################
out <- fread(file.path(outdir1, "results", "an_binary_linear_state_hia_race_age_040725.csv"))

out1 <- fread(file.path(outdir1, "results", "binary_linear_state_model_summary.csv"))[, .(dataset, type, threshold, lag, estimate, est, se, ll, ul)]
names(out1)[6:9] <- c("est_overall", "se_overall", "ll_overall", "ul_overall")

out <- merge(out, out1, all.x=TRUE, by = c("dataset", "type", "threshold", "lag", "estimate"))
out$an_overall <- out$an.se_overall <- out$an.ll_overall <- out$an.ul_overall <- NA

for (dataset_ in c("cmaq", "childs", "aguilera", "emory")) {
  locs <- which(out$dataset==dataset_)
  
  for (i in locs) {
    
    case.count <- out$case.count[i]
    deltapm <- out$deltapm[i]
    out$an_overall[i] <- (1-1/(exp(log(out$est_overall[i])*deltapm))) * case.count
    if (out$hia_crf[i]=="state_period_delta") {
      out$an.se_overall[i] <- deltamethod(~(1-1/(exp(x1*deltapm))) * case.count,
                                          mean = log(out$est_overall[i]), 
                                          cov = out$se_overall[i])
      out$an.ll_overall[i] <- out$an[i] - 1.96 * out$an.se[i]
      out$an.ul_overall[i] <- out$an[i] + 1.96 * out$an.se[i]
      
    } else if (out$hia_crf[i]=="state_period_mcmc") {
      
      set.seed(824)
      rs <- rnorm(n=N, mean=log(out$est_overall[i]), sd=out$se_overall[i])
      rs.est <- (1-1/(exp(rs*deltapm))) * case.count
      out$an.ll_overall[i] <- quantile(rs.est, 0.025)
      out$an.ul_overall[i] <- quantile(rs.est, 0.975)
    }
    
  }
}

write.csv(out, file.path(outdir1, "results", "an_binary_linear_state_hia_race_age_overall_specific_040725.csv"), row.names = FALSE)

### calculate the sum of age and race specific hia with overall and specific crf
foo <- out[, .N, by = c("dataset", "type", "threshold", "lag", "estimate", "year", "hia_crf", "hia_exposure", "hia_count")]
foo$N <- NULL
bar <- rbind(cbind(foo, subgroup = rep("age", each=nrow(foo))), cbind(foo, subgroup = rep("race", each=nrow(foo))))
ots <- list(c(paste0("respiratory_", c("white", "black", "hispanic", "asian", "raceother"))),
            c(paste0("respiratory_", c("age0to14", "age15to64", "age65up"))))
names(ots) <- c("race", "age")

bar$an <- bar$an.se <- bar$an.ll <- bar$an.ul <- NA
bar$an_overall <- bar$an_overall.se <- bar$an_overall.ll <- bar$an_overall.ul <- NA
for (i in 1:nrow(bar)) {
  locs <- which(out$dataset==bar$dataset[i] & out$type==bar$type[i] & out$threshold==bar$threshold[i] &
                  out$lag==bar$lag[i] & out$estimate==bar$estimate[i] & out$outcome %in% ots[[bar$subgroup[i]]] &
                  out$hia_count==bar$hia_count[i] & out$hia_crf==bar$hia_crf[i])
  
  bar$an[i] <- sum((1-1/exp(log(out$est[locs])*out$deltapm[locs])) * out$case.count[locs]) ## estimates based on subgroup specific OR, base count and exposure
  bar$an_overall[i] <- sum((1-1/exp(log(out$est_overall[locs])*out$deltapm[locs])) * out$case.count[locs]) ## based on overall OR, subgroup specific base count and exposure
  bar$dif[i] <- bar$an_overall[i] - bar$an[i]
  
  if (bar$subgroup[i]=="age") {
    case.count1 <- out$case.count[locs][1]
    case.count2 <- out$case.count[locs][2]
    case.count3 <- out$case.count[locs][3]
    deltapm1 <- out$deltapm[locs][1]
    deltapm2 <- out$deltapm[locs][2]
    deltapm3 <- out$deltapm[locs][3]
    
    if (bar$hia_crf[i]=="state_period_delta") {
      bar$an.se[i] <- deltamethod(~(1-1/(exp(x1*deltapm1))) * case.count1 + 
                                    (1-1/(exp(x2*deltapm2))) * case.count2 +
                                    (1-1/(exp(x3*deltapm3))) * case.count3,
                                  mean = log(out[locs, est]), 
                                  cov = diag((out[locs, se])^2, nrow = 3))
      bar$an.ll[i] <- bar$an[i] - 1.96*bar$an.se[i]
      bar$an.ul[i] <- bar$an[i] + 1.96*bar$an.se[i]
      
      bar$an_overall.se[i] <- deltamethod(~(1-1/(exp(x1*deltapm1))) * case.count1 + 
                                            (1-1/(exp(x2*deltapm2))) * case.count2 +
                                            (1-1/(exp(x3*deltapm3))) * case.count3,
                                          mean = log(out[locs, est_overall]), 
                                          cov = diag((out[locs, se_overall])^2, nrow = 3))
      bar$an_overall.ll[i] <- bar$an_overall[i] - 1.96*bar$an_overall.se[i]
      bar$an_overall.ul[i] <- bar$an_overall[i] + 1.96*bar$an_overall.se[i]
      
      bar$dif.se[i] <- sqrt(bar$an.se[i]^2 + bar$an_overall.se[i]^2)
      bar$dif.ll[i] <- bar$dif[i] - 1.96*bar$dif.se[i]
      bar$dif.ul[i] <- bar$dif[i] + 1.96*bar$dif.se[i]
      
    } else if (bar$hia_crf[i]=="state_period_mcmc") {
      set.seed(824)
      rs.an1 <- rnorm(n=N, mean=log(out[locs[1], est]), sd=(out[locs[1], se]))
      rs.an2 <- rnorm(n=N, mean=log(out[locs[2], est]), sd=(out[locs[2], se]))
      rs.an3 <- rnorm(n=N, mean=log(out[locs[3], est]), sd=(out[locs[3], se]))
      rs.est.an <- (1-1/(exp(rs.an1*deltapm1))) * case.count1 + 
        (1-1/(exp(rs.an2*deltapm2))) * case.count2 +
        (1-1/(exp(rs.an3*deltapm3))) * case.count3
      bar$an.ll[i] <- quantile(rs.est.an, 0.025)
      bar$an.ul[i] <- quantile(rs.est.an, 0.975)
      
      rs.overall1 <- rnorm(n=N, mean=log(out[locs[1], est_overall]), sd=(out[locs[1], se_overall]))
      rs.overall2 <- rnorm(n=N, mean=log(out[locs[2], est_overall]), sd=(out[locs[2], se_overall]))
      rs.overall3 <- rnorm(n=N, mean=log(out[locs[3], est_overall]), sd=(out[locs[3], se_overall]))
      rs.est.overall <- (1-1/(exp(rs.overall1*deltapm1))) * case.count1 + 
        (1-1/(exp(rs.overall2*deltapm2))) * case.count2 +
        (1-1/(exp(rs.overall3*deltapm3))) * case.count3
      bar$an_overall.ll[i] <- quantile(rs.est.overall, 0.025)
      bar$an_overall.ul[i] <- quantile(rs.est.overall, 0.975)
      
      rs.dif <- rs.est.overall - rs.est.an
      bar$dif.ll[i] <- quantile(rs.dif, 0.025)
      bar$dif.ul[i] <- quantile(rs.dif, 0.975)
    } 
    
  }  else if (bar$subgroup[i]=="race") {
    
    case.count1 <- out$case.count[locs][1]
    case.count2 <- out$case.count[locs][2]
    case.count3 <- out$case.count[locs][3]
    case.count4 <- out$case.count[locs][4]
    case.count5 <- out$case.count[locs][5]
    deltapm1 <- out$deltapm[locs][1]
    deltapm2 <- out$deltapm[locs][2]
    deltapm3 <- out$deltapm[locs][3]
    deltapm4 <- out$deltapm[locs][4]
    deltapm5 <- out$deltapm[locs][5]
    
    if (bar$hia_crf[i]=="state_period_delta") {
      bar$an.se[i] <- deltamethod(~(1-1/(exp(x1*deltapm1))) * case.count1 + 
                                    (1-1/(exp(x2*deltapm2))) * case.count2 +
                                    (1-1/(exp(x3*deltapm3))) * case.count3 +
                                    (1-1/(exp(x3*deltapm4))) * case.count4 +
                                    (1-1/(exp(x3*deltapm5))) * case.count5,
                                  mean = log(out[locs, est]), 
                                  cov = diag((out[locs, se])^2, nrow = 5))
      bar$an.ll[i] <- bar$an[i] - 1.96*bar$an.se[i]
      bar$an.ul[i] <- bar$an[i] + 1.96*bar$an.se[i]
      
      bar$an_overall.se[i] <- deltamethod(~(1-1/(exp(x1*deltapm1))) * case.count1 + 
                                            (1-1/(exp(x2*deltapm2))) * case.count2 +
                                            (1-1/(exp(x3*deltapm3))) * case.count3 +
                                            (1-1/(exp(x3*deltapm4))) * case.count4 +
                                            (1-1/(exp(x3*deltapm5))) * case.count5,
                                          mean = log(out[locs, est_overall]), 
                                          cov = diag((out[locs, se_overall])^2, nrow = 5))
      bar$an_overall.ll[i] <- bar$an_overall[i] - 1.96*bar$an_overall.se[i]
      bar$an_overall.ul[i] <- bar$an_overall[i] + 1.96*bar$an_overall.se[i]
      
      bar$dif.se[i] <- sqrt(bar$an.se[i]^2 + bar$an_overall.se[i]^2)
      bar$dif.ll[i] <- bar$dif[i] - 1.96*bar$dif.se[i]
      bar$dif.ul[i] <- bar$dif[i] + 1.96*bar$dif.se[i]
      
    } else if (bar$hia_crf[i]=="state_period_mcmc") {
      set.seed(824)
      rs.an1 <- rnorm(n=N, mean=log(out[locs[1], est]), sd=(out[locs[1], se]))
      rs.an2 <- rnorm(n=N, mean=log(out[locs[2], est]), sd=(out[locs[2], se]))
      rs.an3 <- rnorm(n=N, mean=log(out[locs[3], est]), sd=(out[locs[3], se]))
      rs.an4 <- rnorm(n=N, mean=log(out[locs[4], est]), sd=(out[locs[4], se]))
      rs.an5 <- rnorm(n=N, mean=log(out[locs[5], est]), sd=(out[locs[5], se]))
      rs.est.an <- (1-1/(exp(rs.an1*deltapm1))) * case.count1 + 
        (1-1/(exp(rs.an2*deltapm2))) * case.count2 +
        (1-1/(exp(rs.an3*deltapm3))) * case.count3 +
        (1-1/(exp(rs.an4*deltapm4))) * case.count4 +
        (1-1/(exp(rs.an5*deltapm5))) * case.count5 
      bar$an.ll[i] <- quantile(rs.est.an, 0.025)
      bar$an.ul[i] <- quantile(rs.est.an, 0.975)
      
      rs.overall1 <- rnorm(n=N, mean=log(out[locs[1], est_overall]), sd=(out[locs[1], se_overall]))
      rs.overall2 <- rnorm(n=N, mean=log(out[locs[2], est_overall]), sd=(out[locs[2], se_overall]))
      rs.overall3 <- rnorm(n=N, mean=log(out[locs[3], est_overall]), sd=(out[locs[3], se_overall]))
      rs.overall4 <- rnorm(n=N, mean=log(out[locs[4], est_overall]), sd=(out[locs[4], se_overall]))
      rs.overall5 <- rnorm(n=N, mean=log(out[locs[5], est_overall]), sd=(out[locs[5], se_overall]))
      rs.est.overall <- (1-1/(exp(rs.overall1*deltapm1))) * case.count1 + 
        (1-1/(exp(rs.overall2*deltapm2))) * case.count2 +
        (1-1/(exp(rs.overall3*deltapm3))) * case.count3 +
        (1-1/(exp(rs.overall4*deltapm4))) * case.count4 +
        (1-1/(exp(rs.overall5*deltapm3))) * case.count5
      bar$an_overall.ll[i] <- quantile(rs.est.overall, 0.025)
      bar$an_overall.ul[i] <- quantile(rs.est.overall, 0.975)
      
      rs.dif <- rs.est.overall - rs.est.an
      bar$dif.ll[i] <- quantile(rs.dif, 0.025)
      bar$dif.ul[i] <- quantile(rs.dif, 0.975)
    } 
  }
}

write.csv(bar, file.path(outdir1, "results", "an_binary_linear_state_hia_race_age_overall_total_040725.csv"), row.names = FALSE)
##################
sink()
