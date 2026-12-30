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
## ZCTA-day estimatess--ChatGPT used in drafting codes, reviewed by Chen Chen
######################
outcome <- "respiratory"
N <- 1000

## Health data
ha <- fread(file.path(indir1, "combo_99_19_patzip_cvd_resp_EM.csv"))
setnames(ha, 1:2, c("zcta", "date"))
ha[, date := as.Date(date)]
ha <- ha[
  date > as.Date("2007-12-31") & date < as.Date("2019-01-01"),
  .(zcta, date, respiratory)
]
ha[, year := year(date)]

## Keep one set of MCMC HIA specifications
out <- fread(file.path(outdir1, "results", "binary_linear_state_model_summary.csv"))

hia_specs <- copy(out)

an_total_list <- list()
an_year_list <- list()

for (dataset_ in c("cmaq", "childs", "aguilera", "emory")) {
  
  message("Processing: ", dataset_)
  
  ## Read exposure data
  exposure <- fread(file.path(outdir1, "data",
                              paste0(dataset_, "_daily_zcta.csv")))
  names(exposure)[1] <- "zcta"
  exposure[, date := as.Date(date)]
  exposure[, year := year(date)]
  
  ## This follows your existing convention that the fourth column is smoke PM2.5
  smoke_var <- names(exposure)[4]
  setnames(exposure, smoke_var, "smoke_pm25")
  
  ## Restrict to ZIP codes represented in the health file, then merge
  exposure <- exposure[zcta %in% ha$zcta]
  dt0 <- merge(
    exposure,
    ha[, .(zcta, date, year, outcome_count = get(outcome))],
    by = c("zcta", "date", "year"),
    all.x = TRUE
  )
  
  ## Retain days with above 0 health data and non-missing exposure
  dt0 <- dt0[!is.na(outcome_count) & outcome_count > 0 & !is.na(smoke_pm25)]
  
  spec_ids <- which(hia_specs$dataset == dataset_)
  
  for (j in spec_ids) {
    
    spec <- hia_specs[j]
    
    dt <- copy(dt0)
    
    ## Create the ZIP code-day exposure contrast
    if (spec$type == "binary") {
      
      if (as.numeric(spec$threshold) == 0) {
        dt[, exposure_contrast := as.numeric(smoke_pm25 > 0)]
      } else {
        dt[, exposure_contrast := as.numeric(
          smoke_pm25 >= as.numeric(spec$threshold)
        )]
      }
      
    } else if (spec$threshold == "linear") {
      
      dt[, exposure_contrast := pmax(smoke_pm25, 0)]
      
    } else {
      stop("Unrecognized exposure specification for row ", j)
    }
    
    ## ZIP code-day point estimate:
    ## AN = observed count * [1 - exp(-beta * exposure contrast)]
    beta_hat <- log(spec$est)
    
    ## Draw one CRF coefficient per MCMC iteration.
    ## The same beta draw is applied to all ZIP code-days before summation.
    set.seed(824)
    beta_draws <- sort(rnorm(N, mean = beta_hat, sd = spec$se))
    
    ## Returns the exact type = 7 empirical quantile of AN
    ## without constructing an nrow(dt) x N matrix
    an_mcmc_quantile <- function(beta_draws, p, cases, exposure) {
      
      n <- length(beta_draws)
      h <- 1 + (n - 1) * p
      lo <- floor(h)
      hi <- ceiling(h)
      weight <- h - lo
      
      an_lo_draw <- cases * (1 - exp(-beta_draws[lo] * exposure))
      an_hi_draw <- cases * (1 - exp(-beta_draws[hi] * exposure))
      
      (1 - weight) * an_lo_draw + weight * an_hi_draw
    }
    
    dt[, `:=`(
      an = outcome_count * (1 - exp(-beta_hat * exposure_contrast)),
      
      an.ll = an_mcmc_quantile(
        beta_draws, 0.025,
        cases = outcome_count,
        exposure = exposure_contrast
      ),
      
      an.ul = an_mcmc_quantile(
        beta_draws, 0.975,
        cases = outcome_count,
        exposure = exposure_contrast
      )
    )]
    
    fwrite(
      dt[, .(zcta, date, year, smoke_pm25, exposure_contrast, outcome_count,
             an, an.ll, an.ul)],
      file.path(outdir1, "results", "zcta_day_ans", paste(spec$dataset, spec$type, spec$threshold, spec$estimate, "an_zipcode_day_mcmc.csv", sep="_"))
    )
    
    ## Total AN CI using the sorted beta-draw shortcut;
    ## equivalent to summing AN within each MCMC draw and taking quantiles    
    
    mcmc_total_quantile <- function(beta_draws, p, cases, exposure) {
      
      n <- length(beta_draws)
      h <- 1 + (n - 1) * p
      lo <- floor(h)
      hi <- ceiling(h)
      weight <- h - lo
      
      total_lo <- sum(cases * (1 - exp(-beta_draws[lo] * exposure)), na.rm = TRUE)
      total_hi <- sum(cases * (1 - exp(-beta_draws[hi] * exposure)), na.rm = TRUE)
      
      (1 - weight) * total_lo + weight * total_hi
    }
    
    an_total_list[[length(an_total_list) + 1]] <- data.table(
      dataset = spec$dataset,
      type = spec$type,
      threshold = spec$threshold,
      estimate = spec$estimate,
      year = "all",
      n_zcta_days_used = nrow(dt[dt$exposure_contrast>0]),
      observed_cases = sum(dt$outcome_count, na.rm = TRUE),
      observed_cases_used = sum(dt$outcome_count[dt$exposure_contrast>0], na.rm = TRUE),
      an = sum(dt$an, na.rm = TRUE),
      an.ll = mcmc_total_quantile(
        beta_draws, 0.025,
        cases = dt$outcome_count,
        exposure = dt$exposure_contrast
      ),
      an.ul = mcmc_total_quantile(
        beta_draws, 0.975,
        cases = dt$outcome_count,
        exposure = dt$exposure_contrast
      )
    )
    
    ## Annual AN. For an all-period CRF result, this produces one total per year.
    for (yr in sort(unique(dt$year))) {
      
      yr_dt <- dt[which(dt$year == yr),]
      
      an_year_list[[length(an_year_list) + 1]] <- data.table(
        dataset = spec$dataset,
        type = spec$type,
        threshold = spec$threshold,
        estimate = spec$estimate,
        year = yr,
        n_zcta_days_used = nrow(yr_dt[yr_dt$exposure_contrast>0]),
        observed_cases = sum(yr_dt$outcome_count, na.rm = TRUE),
        observed_cases_used = sum(yr_dt$outcome_count[yr_dt$exposure_contrast>0], na.rm = TRUE),
        an = sum(yr_dt$an, na.rm = TRUE),
        an.ll = mcmc_total_quantile(
          beta_draws, 0.025,
          cases = yr_dt$outcome_count,
          exposure = yr_dt$exposure_contras
        ),
        an.ul = mcmc_total_quantile(
          beta_draws, 0.975,
          cases = yr_dt$outcome_count,
          exposure = yr_dt$exposure_contras
        )
      )
    }
  }
}

an_total <- rbind(rbindlist(an_total_list, fill = TRUE), 
                  rbindlist(an_year_list, fill = TRUE))

fwrite(
  an_total,
  file.path(outdir1, "results", "an_total_study_period_yearly_mcmc.csv")
)
######################

## state-period average
sink(file.path(outdir1, "results", "binary_linear_hia.txt"))
##################
outcome <- "respiratory"
N <- 1000 ## number of random samples for MCMC

ha <- fread(file.path(indir1, "combo_99_19_patzip_cvd_resp_EM.csv"))
names(ha)[1:2] <- c("zcta", "date")
## Focus on overall population
ha <- ha[ha$date > as.Date("2007-12-31") & ha$date < as.Date("2019-01-01"), 
         .(zcta, date, respiratory)]
ha$year <- year(ha$date)

out <- fread(file.path(outdir1, "results", "binary_linear_state_model_summary.csv"))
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

write.csv(out, file.path(outdir1, "results", "an_binary_linear_state_hia.csv"), row.names = FALSE)
##################
sink()


################################################################################
## Below are health impact assessment for binary and linear CRF considering subgroups
################################################################################
## ZCTA-day estimates--ChatGPT used in drafting codes, reviewed by Chen Chen
######################
outcome_prefix <- "respiratory"
N <- 1000

## Prepare ZIP code-day subgroup outcome data
ha <- fread(file.path(indir1, "combo_99_19_patzip_cvd_resp_EM.csv"))
setnames(ha, 1:2, c("zcta", "date"))
ha[, date := as.Date(date)]

## Combine smaller race/ethnicity categories
ha[, respiratory_raceother :=
     respiratory_other + respiratory_native + respiratory_raceunknown]

## Create the age 65+ category
ha[, respiratory_age65up :=
     respiratory_age65to74 + respiratory_age75to84 + respiratory_age85up]

subgroup_outcomes <- c(
  "respiratory_white",
  "respiratory_black",
  "respiratory_hispanic",
  "respiratory_asian",
  "respiratory_raceother",
  "respiratory_age0to14",
  "respiratory_age15to64",
  "respiratory_age65up"
)

ha <- ha[
  date > as.Date("2007-12-31") & date < as.Date("2019-01-01"),
  c("zcta", "date", subgroup_outcomes),
  with = FALSE
]

ha[, year := year(date)]

## Read subgroup-specific and overall CRFs
sub_crf <- fread(file.path(outdir1, "results", "binary_linear_state_model_summary_race_age.csv"))

overall_crf <- fread(file.path(outdir1, "results", "binary_linear_state_model_summary.csv"))

model_keys <- c("dataset", "type", "threshold", "lag", "estimate")

## Retain only variables needed for the HIA
sub_crf <- sub_crf[ ,c(model_keys, "outcome", "est", "se"), with = FALSE]
overall_crf <- overall_crf[, c(model_keys, "est", "se"), with = FALSE]

## A. Subgroup-specific CRF + subgroup-specific outcomes
spec_subgroup <- copy(sub_crf)
spec_subgroup[, crf_source := "subgroup_crf"]
setnames(spec_subgroup, c("est", "se"), c("crf_est", "crf_se"))

## B. Overall CRF + subgroup-specific outcomes
## This duplicates each overall CRF across the relevant subgroup outcomes.
spec_overall <- merge(sub_crf[, c(model_keys, "outcome"), with = FALSE],
                      overall_crf,  by = model_keys,  all.x = TRUE,  allow.cartesian = FALSE
)
spec_overall[, crf_source := "overall_crf"]
setnames(spec_overall, c("est", "se"), c("crf_est", "crf_se"))

## Combined specification file
hia_specs <- rbind(spec_subgroup, spec_overall)
hia_specs[, subgroup_domain :=
            fifelse(grepl("_age", outcome), "age", "race")
]

## Functions for memory-efficient MCMC percentile limits
## beta_draws must be sorted.
## Valid because daily AN is monotonic in beta when counts and
## smoke-PM2.5 exposure contrasts are nonnegative.
an_mcmc_quantile <- function(beta_draws, p, cases, exposure) {
  
  n <- length(beta_draws)
  h <- 1 + (n - 1) * p
  lo <- floor(h)
  hi <- ceiling(h)
  weight <- h - lo
  
  an_lo <- cases * (1 - exp(-beta_draws[lo] * exposure))
  an_hi <- cases * (1 - exp(-beta_draws[hi] * exposure))
  
  (1 - weight) * an_lo + weight * an_hi
}
mcmc_total_quantile <- function(beta_draws, p, cases, exposure) {
  
  n <- length(beta_draws)
  h <- 1 + (n - 1) * p
  lo <- floor(h)
  hi <- ceiling(h)
  weight <- h - lo
  
  total_lo <- sum(
    cases * (1 - exp(-beta_draws[lo] * exposure)),
    na.rm = TRUE
  )
  
  total_hi <- sum(
    cases * (1 - exp(-beta_draws[hi] * exposure)),
    na.rm = TRUE
  )
  
  (1 - weight) * total_lo + weight * total_hi
}

period_an_draws <- function(beta_draws, cases, exposure) {
  
  ## Aggregate counts by exposure contrast. This is exact and reduces
  ## computation substantially for binary exposure definitions.
  exposure_curve <- data.table(
    exposure = exposure,
    cases = cases
  )[
    ,
    .(cases = sum(cases, na.rm = TRUE)),
    by = exposure
  ]
  
  vapply(
    beta_draws,
    function(beta) {
      sum(
        exposure_curve$cases *
          (1 - exp(-beta * exposure_curve$exposure)),
        na.rm = TRUE
      )
    },
    numeric(1)
  )
}

## Calculate and save ZIP code-day ANs
zctaday_dir <- file.path(outdir1, "results", "zcta_day_ans_race_age")
dir.create(zctaday_dir, recursive = TRUE, showWarnings = FALSE)

subgroup_draw_list <- list()
an_period_list <- list()
for (dataset_ in c("cmaq", "childs", "aguilera", "emory")) {
  
  message("Processing: ", dataset_)
  
  exposure <- fread(
    file.path(outdir1, "data", paste0(dataset_, "_daily_zcta.csv"))
  )
  
  setnames(exposure, 1, "zcta")
  exposure[, date := as.Date(date)]
  exposure[, year := year(date)]
  
  ## Retains your prior assumption that smoke PM2.5 is column 4.
  ## Prefer replacing this with its actual source-column name if known.
  smoke_var <- names(exposure)[4]
  setnames(exposure, smoke_var, "smoke_pm25")
  
  exposure <- exposure[zcta %in% ha$zcta]
  
  ## Keep all subgroup outcome columns in the merged data;
  ## select the relevant subgroup later for each CRF.
  dt0 <- merge(
    exposure,
    ha,
    by = c("zcta", "date", "year"),
    all.x = TRUE
  )
  
  spec_ids <- which(hia_specs$dataset == dataset_)
  
  for (j in spec_ids) {
    
    spec <- hia_specs[j]
    
    ## Select the outcome corresponding to this subgroup model
    dt <- dt0[
      ,
      .(
        zcta,
        date,
        year,
        smoke_pm25,
        outcome_count = get(spec$outcome)
      )
    ]
    
    dt <- dt[!is.na(outcome_count) & outcome_count > 0 & !is.na(smoke_pm25)]
    
    ## Define the ZIP code-day exposure contrast
    if (spec$type == "binary") {
      
      threshold_num <- as.numeric(spec$threshold)
      
      if (threshold_num == 0) {
        dt[, exposure_contrast := as.numeric(smoke_pm25 > 0)]
      } else {
        dt[, exposure_contrast := as.numeric(smoke_pm25 >= threshold_num)]
      }
      
    } else if (spec$threshold == "linear") {
      
      ## Assumes the linear CRF is per 1 ug/m3 wildfire-smoke PM2.5.
      dt[, exposure_contrast := pmax(smoke_pm25, 0)]
      
    } else {
      stop(
        "Unrecognized exposure specification: ",
        spec$type, "; ", spec$threshold
      )
    }
    
    ## This check is required for the sorted-beta MCMC shortcut.
    if (any(dt$outcome_count < 0) || any(dt$exposure_contrast < 0)) {
      stop("Negative count or exposure contrast detected.")
    }
    
    beta_hat <- log(spec$crf_est)
    
    ## For subgroup-specific CRFs, use distinct reproducible draws
    ## under the working assumption that subgroup CRF estimates are independent.
    if (spec$crf_source == "subgroup_crf") {
      set.seed(824 + j)
      
      ## For the overall CRF, every subgroup must share the same draws.
    } else if (spec$crf_source == "overall_crf") {
      set.seed(824)
    }
    
    beta_draws_raw <- rnorm(
      N,
      mean = beta_hat,
      sd = spec$crf_se
    )
    
    ## Use only this sorted version for ZIP code-day and individual period CIs
    beta_draws <- sort(beta_draws_raw)
    
    dt[, `:=`(
      an = outcome_count * (
        1 - exp(-beta_hat * exposure_contrast)
      ),
      
      an.ll = an_mcmc_quantile(
        beta_draws,
        p = 0.025,
        cases = outcome_count,
        exposure = exposure_contrast
      ),
      
      an.ul = an_mcmc_quantile(
        beta_draws,
        p = 0.975,
        cases = outcome_count,
        exposure = exposure_contrast
      )
    )]
    
    ## Add identifying variables to the daily output.
    dt[, `:=`(
      dataset = spec$dataset,
      type = spec$type,
      threshold = spec$threshold,
      lag = spec$lag,
      estimate = spec$estimate,
      outcome = spec$outcome,
      subgroup_domain = spec$subgroup_domain,
      crf_source = spec$crf_source,
      crf_est = spec$crf_est,
      crf_se = spec$crf_se
    )]
    
    ## Make a safe, unique filename.
    file_id <- paste(
      spec$dataset,
      spec$crf_source,
      spec$outcome,
      spec$type,
      spec$threshold,
      paste0("lag", spec$lag),
      spec$estimate,
      paste0("spec", j),
      sep = "_"
    )
    
    file_id <- gsub("[^A-Za-z0-9._-]", "-", file_id)
    
    dt_to_save <- dt[exposure_contrast > 0]
    
    fwrite(
      dt_to_save[
        ,
        .(
          dataset, crf_source, subgroup_domain, outcome,
          type, threshold, lag, estimate, crf_est, crf_se,
          zcta, date, year, smoke_pm25, exposure_contrast,
          outcome_count, an, an.ll, an.ul
        )
      ],
      file.path(zctaday_dir, paste0(file_id, ".csv"))
    )
    
    ## Period total: calculated from full dt, including zero-event days.
    ## If dt was already restricted to outcome_count > 0, results are unchanged.
    an_period_list[[length(an_period_list) + 1]] <- data.table(
      dataset = spec$dataset,
      crf_source = spec$crf_source,
      subgroup_domain = spec$subgroup_domain,
      outcome = spec$outcome,
      type = spec$type,
      threshold = spec$threshold,
      lag = spec$lag,
      estimate = spec$estimate,
      crf_est = spec$crf_est,
      crf_se = spec$crf_se,
      
      n_zcta_days_used = nrow(dt[dt$exposure_contrast>0]),
      observed_cases = sum(dt$outcome_count, na.rm = TRUE),
      observed_cases_used = sum(dt$outcome_count[dt$exposure_contrast>0], na.rm = TRUE),
      
      ## Sum of ZIP code-day point estimates
      an = sum(dt$an, na.rm = TRUE),
      
      ## CI for the summed period AN; do not sum daily limits
      an.ll = mcmc_total_quantile(
        beta_draws,
        p = 0.025,
        cases = dt$outcome_count,
        exposure = dt$exposure_contrast
      ),
      
      an.ul = mcmc_total_quantile(
        beta_draws,
        p = 0.975,
        cases = dt$outcome_count,
        exposure = dt$exposure_contrast
      )
    )
    
    ## Store draws needed to combine subgroup-specific CRFs within
    ## each race or age domain.
    if (spec$crf_source == "subgroup_crf") {
      
      an_draws_subgroup <- period_an_draws(
        beta_draws = beta_draws_raw,
        cases = dt$outcome_count,
        exposure = dt$exposure_contrast
      )
      
      subgroup_draw_list[[length(subgroup_draw_list) + 1]] <- data.table(
        dataset = spec$dataset,
        subgroup_domain = spec$subgroup_domain,
        outcome = spec$outcome,
        type = spec$type,
        threshold = spec$threshold,
        lag = spec$lag,
        estimate = spec$estimate,
        crf_source = spec$crf_source,
        draw = seq_len(N),
        an_draw = an_draws_subgroup
      )
    }
    
  }
}
an_period_total <- rbindlist(an_period_list, fill = TRUE)

## period total for each subgroup
fwrite(
  an_period_total,
  file.path(
    outdir1,
    "results",
    "an_period_total_race_age_specific_zctaday_mcmc.csv"
  )
)

## Identifiers defining one HIA result
domain_keys <- c(
  "dataset", "subgroup_domain",
  "type", "threshold", "lag", "estimate", "crf_source"
)

## A. Overall CRF + subgroup-specific outcomes
## The same CRF draw was used for every subgroup outcome.
## Therefore lower and upper limits can be summed directly.
overall_domain_total <- an_period_total[
  crf_source == "overall_crf",
  .(
    n_subgroups = .N,
    observed_cases = sum(observed_cases, na.rm = TRUE),
    observed_cases_used = sum(observed_cases_used, na.rm = TRUE),
    an = sum(an, na.rm = TRUE),
    an.ll = sum(an.ll, na.rm = TRUE),
    an.ul = sum(an.ul, na.rm = TRUE)
  ),
  by = domain_keys
]

## Confirm each overall-CRF domain total truly uses one common CRF
overall_crf_check <- an_period_total[
  crf_source == "overall_crf",
  .(
    n_unique_est = uniqueN(crf_est),
    n_unique_se = uniqueN(crf_se)
  ),
  by = domain_keys
]

if (any(overall_crf_check$n_unique_est != 1) ||
    any(overall_crf_check$n_unique_se != 1)) {
  stop(
    "At least one overall-CRF total includes nonidentical CRFs. ",
    "Do not sum its subgroup-specific CI limits."
  )
}

## B. Subgroup-specific CRF + subgroup-specific outcomes
## Sum AN within each MCMC draw, then obtain the percentile CI.
subgroup_draws <- rbindlist(subgroup_draw_list, fill = TRUE)

subgroup_domain_draws <- subgroup_draws[
  ,
  .(an_draw = sum(an_draw, na.rm = TRUE)),
  by = c(domain_keys, "draw")
]

subgroup_domain_point <- an_period_total[
  crf_source == "subgroup_crf",
  .(
    n_subgroups = .N,
    observed_cases = sum(observed_cases, na.rm = TRUE),
    observed_cases_used = sum(observed_cases_used, na.rm = TRUE),
    an = sum(an, na.rm = TRUE)
  ),
  by = domain_keys
]

subgroup_domain_ci <- subgroup_domain_draws[
  ,
  .(
    an.ll = quantile(an_draw, 0.025, na.rm = TRUE),
    an.ul = quantile(an_draw, 0.975, na.rm = TRUE)
  ),
  by = domain_keys
]

subgroup_domain_total <- merge(
  subgroup_domain_point,
  subgroup_domain_ci,
  by = domain_keys,
  all.x = TRUE
)

## C. Final combined age- and race-domain HIA table
an_domain_total <- rbindlist(
  list(overall_domain_total, subgroup_domain_total),
  fill = TRUE
)

setorder(
  an_domain_total,
  dataset, subgroup_domain, crf_source,
  type, threshold, lag, estimate
)

## period total across domain (ie, summed across subgroups like ages and races)
fwrite(
  an_domain_total,
  file.path(
    outdir1,
    "results",
    "an_period_total_by_race_age_domain_mcmc.csv"
  )
)
######################

## state-period average
sink(file.path(outdir1, "results", "binary_linear_hia_race_age.txt"))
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

out <- fread(file.path(outdir1, "results", "binary_linear_state_model_summary_race_age.csv"))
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

write.csv(out, file.path(outdir1, "results", "an_binary_linear_state_hia_race_age.csv"), row.names = FALSE)
##################

### calculate age and race specific hia using all group OR
### delta method and mcmc to calculate the sum of age and race specific hia
##################
out <- fread(file.path(outdir1, "results", "an_binary_linear_state_hia_race_age.csv"))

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
                                          cov = (out$se_overall[i])^2)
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

write.csv(out, file.path(outdir1, "results", "an_binary_linear_state_hia_race_age_overall_specific.csv"), row.names = FALSE)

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
      
      rs.overall <- rnorm(n=N, mean=log(out[locs[1], est_overall]), sd=(out[locs[1], se_overall]))
      rs.est.overall <- (1-1/(exp(rs.overall*deltapm1))) * case.count1 + 
        (1-1/(exp(rs.overall*deltapm2))) * case.count2 +
        (1-1/(exp(rs.overall*deltapm3))) * case.count3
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
                                    (1-1/(exp(x4*deltapm4))) * case.count4 +
                                    (1-1/(exp(x5*deltapm5))) * case.count5,
                                  mean = log(out[locs, est]), 
                                  cov = diag((out[locs, se])^2, nrow = 5))
      bar$an.ll[i] <- bar$an[i] - 1.96*bar$an.se[i]
      bar$an.ul[i] <- bar$an[i] + 1.96*bar$an.se[i]
      
      bar$an_overall.se[i] <- deltamethod(~(1-1/(exp(x1*deltapm1))) * case.count1 + 
                                            (1-1/(exp(x2*deltapm2))) * case.count2 +
                                            (1-1/(exp(x3*deltapm3))) * case.count3 +
                                            (1-1/(exp(x4*deltapm4))) * case.count4 +
                                            (1-1/(exp(x5*deltapm5))) * case.count5,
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
      
      rs.overall <- rnorm(n=N, mean=log(out[locs[1], est_overall]), sd=(out[locs[1], se_overall]))
      rs.est.overall <- (1-1/(exp(rs.overall*deltapm1))) * case.count1 + 
        (1-1/(exp(rs.overall*deltapm2))) * case.count2 +
        (1-1/(exp(rs.overall*deltapm3))) * case.count3 +
        (1-1/(exp(rs.overall*deltapm4))) * case.count4 +
        (1-1/(exp(rs.overall*deltapm5))) * case.count5
      bar$an_overall.ll[i] <- quantile(rs.est.overall, 0.025)
      bar$an_overall.ul[i] <- quantile(rs.est.overall, 0.975)
      
      rs.dif <- rs.est.overall - rs.est.an
      bar$dif.ll[i] <- quantile(rs.dif, 0.025)
      bar$dif.ul[i] <- quantile(rs.dif, 0.975)
    } 
  }
}

write.csv(bar, file.path(outdir1, "results", "an_binary_linear_state_hia_race_age_overall_total.csv"), row.names = FALSE)
##################
sink()
