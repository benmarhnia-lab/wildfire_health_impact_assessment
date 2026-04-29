######################
#### Title: 2_case-crossover.R
#### Purpose: conduct case-crossover anlaysis
#### written by Chen Chen
######################

library(data.table)
library(msm)

indir1 <- "health_data"
indir2 <- "other_data"
outdir1 <- "cal_wildfire_hia"
if (!file.exists(file.path(outdir1, "results"))) dir.create(file.path(outdir1, "results"))

################################################################################
## Below are case-crossover analysis for binary and linear CRF
################################################################################
sink(file.path(outdir1, "results", "binary_linear_casecrossover.txt"))
## read in the health data-- daily respiratory hospitalization summarized previously
## restrict to 2008-01-01 to 2018-12-31
######################
## clean health data to create dataset for case-crossover
ha <- fread(file.path(indir1, "combo_99_19_patzip_cvd_resp_EM.csv"))
names(ha)[1:2] <- c("zcta", "case_date")
## Focus on overall population
ha <- ha[ha$case_date > as.Date("2007-12-31") & ha$case_date < as.Date("2019-01-01"), 
         .(zcta, case_date, respiratory)]
cat("# of unique zctas in the outcome data is", length(unique(ha$zcta)), "\n") ## 1778 zipcodes

## create variables for merging
ha$wday <- wday(ha$case_date)
ha$month <- month(ha$case_date)
ha$year <- year(ha$case_date)
######################

## include temperature and humidity data as confounders
## restrict to 2008-01-01 to 2018-12-31
######################
prism <- readRDS("D:/Chen/temperature/PRISM/prism_t_td_9920.rds")
setDT(prism)
prism[, rmtmpt:=shift(frollmean(tmpt, n = 3, fill = NA, align="right"), n = 1, fill=NA, type="lag"), by=.(zcta5)]
prism[, rmdptp:=shift(frollmean(dptp, n = 3, fill = NA, align="right"), n = 1, fill=NA, type="lag"), by=.(zcta5)]
prism <- prism[prism$date>=as.Date("2008-01-01") & prism$date <= as.Date("2018-12-31"),] 
######################

## binary + linear exposure case-crossover
library(survival)
library(msm)
library(splines)
##################
if (!file.exists(file.path(outdir1, "results", "state_models"))) dir.create(file.path(outdir1, "results", "state_models"))
types <- c("binary_0", "binary_5", "binary_15", "binary_35", "continuous_linear")
datasets <- c("cmaq", "childs", "aguilera", "emory")
lag <- "same_day"
outcome <- "respiratory"

## create empty variable 
out <- numeric()
for (dataset_ in datasets) {
  ## read in exposure dataset
  exposure <- fread(file.path(outdir1, "data", paste0(dataset_, "_daily_zcta.csv")))
  names(exposure)[1] <- "zcta"
  exposure$wday <- wday(exposure$date)
  exposure$month <- month(exposure$date)
  exposure$year <- year(exposure$date)
  exposure <- merge(exposure, prism, by.x = c("zcta", "date"), by.y = c("zcta5", "date"), all.x=TRUE)
  
  for (type_ in types) {
    thresholds <- unlist(strsplit(type_, "_"))
    
    new <- copy(exposure)
    names(new)[4] <- "smoke_pm25"
    new <- new[!is.na(smoke_pm25), ]
    cat("# of zctas with exposure data for", dataset_, "is", length(unique(new$zcta)), "\n")
    
    if (thresholds[1]=="binary") {
      if (thresholds[2]=="0") {
        new[, wf:= as.numeric(smoke_pm25 > as.numeric(thresholds[2]))]
      } else {
        new[, wf:= as.numeric(smoke_pm25 >= as.numeric(thresholds[2]))]
      }
    } else if (thresholds[2]=="linear") {
      names(new)[4] <- "wf"
    }
    new <- new[order(new$date), ]
    
    
    ha.new <- ha[ha$zcta %in% new$zcta, ] ## keep of data from zipcodes with exposure data
    cat("# of zctas with health and exposure data for", dataset_, type_, "is", length(unique(ha.new$zcta)), "\n")
    
    baz <- ha.new[eval(as.name(outcome)) >0 & !is.na(eval(as.name(outcome))), 
                  c("zcta", "case_date", "wday", "month", "year", outcome), with=FALSE]
    baz$id <- 1:nrow(baz)
    dt <- merge(baz, new, by = c("zcta", "wday", "month", "year"), all.x = TRUE, allow.cartesian=TRUE)
    
    dt$case <- ifelse(dt$case_date==dt$date, 1, 0)
    loc <- grep(outcome, names(dt))
    names(dt)[loc] <- "outcome"
    
    foobar1 <- file.path(outdir1, "results", "state_models", 
                         paste0(dataset_, "_", type_, "_", lag, "_", outcome, "_wf.rds"))
    m.wf <- clogit(case ~ wf + strata(id), data=dt, weights=outcome, method="approximate")
    saveRDS(m.wf, foobar1)
    
    foobar2 <- file.path(outdir1, "results", "state_models", 
                         paste0(dataset_, "_", type_, "_", lag, "_", outcome, "_wf_ns6tmpt3dptp.rds"))
    m.wf.dt <- clogit(case ~ wf + ns(tmpt, 6) + ns(dptp, 3) + strata(id), 
                      data=dt, weights=outcome, method="approximate")
    saveRDS(m.wf.dt, foobar2)
    
    foobar3 <- file.path(outdir1, "results", "state_models", 
                         paste0(dataset_, "_", type_, "_", lag, "_", outcome, "_wf_ns6tmpt3dptprm.rds"))
    m.wf.dt.rm <- clogit(case ~ wf + ns(tmpt, 6) + ns(dptp, 3) + ns(rmtmpt, 6) + ns(rmdptp, 3) + strata(id), 
                         data=dt, weights=outcome, method="approximate")
    saveRDS(m.wf.dt.rm, foobar3)
    
    
    ## create results for plotting
    temp <- data.frame(rbind(summary(m.wf)$conf.int[1, c(1, 3, 4)],
                             summary(m.wf.dt)$conf.int[1, c(1, 3, 4)],
                             summary(m.wf.dt.rm)$conf.int[1, c(1, 3, 4)]
    ))
    row.names(temp) <- c("wildfire", "wildfire_ns6tmpt3dptp", "wildfire_ns6tmpt3dptprm")
    names(temp) <- c("est", "ll", "ul")
    temp$se <- c(sqrt(m.wf$var[1,1]), 
                 sqrt(m.wf.dt$var[1,1]), 
                 sqrt(m.wf.dt.rm$var[1,1]))
    temp$estimate <- row.names(temp)
    out <- rbind(out, cbind(dataset=dataset_, type = thresholds[1], threshold = thresholds[2],
                            outcome = outcome, lag = lag, temp))
    
    m.wf <- m.wf.dt <- m.wf.dt.rm <- new <- new.ha <- dt <- temp <- NULL
    
  }
}
write.csv(out, file.path(outdir1, "results", "binary_linear_state_model_summary.csv"), row.names = FALSE)
##################
sink()
# rm(list=ls())




################################################################################
## Below are case-crossover analysis for binary and linear CRF consdiering subgroups
################################################################################
sink(file.path(outdir1, "results", "binary_linear_casecrossover_race_age.txt"))
## read in the health data-- daily respiratory hospitalization summarized previously
## restrict to 2008-01-01 to 2018-12-31
######################
## clean health data to create dataset for case-crossover
ha <- fread(file.path(indir1, "combo_99_19_patzip_cvd_resp_EM.csv"))
names(ha)[1:2] <- c("zcta", "case_date")
## combine other, native and raceunknown for statistical power consideration
ha$respiratory_raceother <- ha$respiratory_other + ha$respiratory_native + ha$respiratory_raceunknown
## create few age groups
ha$respiratory_age65up <- ha$respiratory_age65to74 + ha$respiratory_age75to84 + ha$respiratory_age85up

## Focus on subgroup population
ha <- ha[ha$case_date > as.Date("2007-12-31") & ha$case_date < as.Date("2019-01-01"), 
         .(zcta, case_date, respiratory_white, respiratory_black, respiratory_hispanic, 
           respiratory_asian, respiratory_raceother, 
           respiratory_age0to14, respiratory_age15to64, respiratory_age65up)]
cat("# of unique zctas in the outcome data is", length(unique(ha$zcta)), "\n") ## 1778 zipcodes

## create variables for merging
ha$wday <- wday(ha$case_date)
ha$month <- month(ha$case_date)
ha$year <- year(ha$case_date)
######################

## include temperature and humidity data as confounders
## restrict to 2008-01-01 to 2018-12-31
######################
prism <- readRDS("D:/Chen/temperature/PRISM/prism_t_td_9920.rds")
setDT(prism)
prism[, rmtmpt:=shift(frollmean(tmpt, n = 3, fill = NA, align="right"), n = 1, fill=NA, type="lag"), by=.(zcta5)]
prism[, rmdptp:=shift(frollmean(dptp, n = 3, fill = NA, align="right"), n = 1, fill=NA, type="lag"), by=.(zcta5)]
prism <- prism[prism$date>=as.Date("2008-01-01") & prism$date <= as.Date("2018-12-31"),] 
######################

## binary + linear exposure case-crossover
library(survival)
library(splines)
##################
if (!file.exists(file.path(outdir1, "results", "state_models"))) dir.create(file.path(outdir1, "results", "state_models"))
types <- c("binary_0", "binary_5", "binary_15", "binary_35", "continuous_linear")
datasets <- c("cmaq", "childs", "aguilera", "emory")
lag <- "same_day"
outcomes <- c("respiratory_white", "respiratory_black", "respiratory_hispanic", 
              "respiratory_asian", "respiratory_raceother", 
              "respiratory_age0to14", "respiratory_age15to64", "respiratory_age65up")

## create empty variable 
out <- numeric()
for (dataset_ in datasets) {
  ## read in exposure dataset
  exposure <- fread(file.path(outdir1, "data", paste0(dataset_, "_daily_zcta.csv")))
  names(exposure)[1] <- "zcta"
  exposure$wday <- wday(exposure$date)
  exposure$month <- month(exposure$date)
  exposure$year <- year(exposure$date)
  exposure <- merge(exposure, prism, by.x = c("zcta", "date"), by.y = c("zcta5", "date"), all.x=TRUE)
  
  for (type_ in types) {
    thresholds <- unlist(strsplit(type_, "_"))
    
    new <- copy(exposure)
    names(new)[4] <- "smoke_pm25"
    new <- new[!is.na(smoke_pm25), ]
    cat("# of zctas with exposure data for", dataset_, "is", length(unique(new$zcta)), "\n")
    
    if (thresholds[1]=="binary") {
      if (thresholds[2]=="0") {
        new[, wf:= as.numeric(smoke_pm25 > as.numeric(thresholds[2]))]
      } else {
        new[, wf:= as.numeric(smoke_pm25 >= as.numeric(thresholds[2]))]
      }
    } else if (thresholds[2]=="linear") {
      names(new)[4] <- "wf"
    }
    new <- new[order(new$date), ]
    
    for (outcome in outcomes) {
      
      ha.new <- ha[ha$zcta %in% new$zcta, ] ## keep of data from zipcodes with exposure data
      cat("# of zctas with health and exposure data for", dataset_, type_, "is", length(unique(ha.new$zcta)), "\n")
      
      baz <- ha.new[eval(as.name(outcome)) >0 & !is.na(eval(as.name(outcome))), 
                    c("zcta", "case_date", "wday", "month", "year", outcome), with=FALSE]
      baz$id <- 1:nrow(baz)
      dt <- merge(baz, new, by = c("zcta", "wday", "month", "year"), all.x = TRUE, allow.cartesian=TRUE)
      
      dt$case <- ifelse(dt$case_date==dt$date, 1, 0)
      loc <- grep(outcome, names(dt))
      names(dt)[loc] <- "outcome"
      
      foobar1 <- file.path(outdir1, "results", "state_models", 
                           paste0(dataset_, "_", type_, "_", lag, "_", outcome, "_wf.rds"))
      m.wf <- clogit(case ~ wf + strata(id), data=dt, weights=outcome, method="approximate")
      saveRDS(m.wf, foobar1)
      
      foobar2 <- file.path(outdir1, "results", "state_models", 
                           paste0(dataset_, "_", type_, "_", lag, "_", outcome, "_wf_ns6tmpt3dptp.rds"))
      m.wf.dt <- clogit(case ~ wf + ns(tmpt, 6) + ns(dptp, 3) + strata(id), 
                        data=dt, weights=outcome, method="approximate")
      saveRDS(m.wf.dt, foobar2)
      
      foobar3 <- file.path(outdir1, "results", "state_models", 
                           paste0(dataset_, "_", type_, "_", lag, "_", outcome, "_wf_ns6tmpt3dptprm.rds"))
      m.wf.dt.rm <- clogit(case ~ wf + ns(tmpt, 6) + ns(dptp, 3) + ns(rmtmpt, 6) + ns(rmdptp, 3) + strata(id), 
                           data=dt, weights=outcome, method="approximate")
      saveRDS(m.wf.dt.rm, foobar3)
      
      
      ## create results for plotting
      temp <- data.frame(rbind(summary(m.wf)$conf.int[1, c(1, 3, 4)],
                               summary(m.wf.dt)$conf.int[1, c(1, 3, 4)],
                               summary(m.wf.dt.rm)$conf.int[1, c(1, 3, 4)]
      ))
      row.names(temp) <- c("wildfire", "wildfire_ns6tmpt3dptp", "wildfire_ns6tmpt3dptprm")
      names(temp) <- c("est", "ll", "ul")
      temp$se <- c(sqrt(m.wf$var[1,1]), 
                   sqrt(m.wf.dt$var[1,1]), 
                   sqrt(m.wf.dt.rm$var[1,1]))
      temp$estimate <- row.names(temp)
      out <- rbind(out, cbind(dataset=dataset_, type = thresholds[1], threshold = thresholds[2],
                              outcome = outcome, lag = lag, temp))
      
      m.wf <- m.wf.dt <- m.wf.dt.rm <- ha.new <- dt <- temp <- NULL
      
    }
    
  }
}
write.csv(out, file.path(outdir1, "results", "binary_linear_state_model_summary_race_age.csv"), row.names = FALSE)
##################
sink()
# rm(list=ls())

