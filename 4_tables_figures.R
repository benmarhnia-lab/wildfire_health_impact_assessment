######################
#### Title: 4_tables_figures.R
#### Purpose: create tables and figures for wildfire-related health impact assessment
#### written by Chen Chen
######################

library(data.table)
library(ggplot2)
library(cowplot)
library(RColorBrewer)

outdir1 <- "cal_wildfire_hia"

## read in the data
######################
## effect estimates (ORs)
foo <- fread(file.path(outdir1, "results", "binary_linear_state_model_summary.csv"))
foo$exposure <- ifelse(foo$type=="binary", paste0("binary_", foo$threshold), foo$threshold)
foo.sub <- fread(file.path(outdir1, "results", "binary_linear_state_model_summary_race_age.csv"))
foo.sub$exposure <- ifelse(foo.sub$type=="binary", paste0("binary_", foo.sub$threshold), foo.sub$threshold)
foo$dataset <- factor(foo$dataset, levels = c("cmaq", "emory", "childs", "aguilera"), 
                      labels = c("Wilkins", "Zhang", "Childs", "Aguilera"))
foo.sub$dataset <- factor(foo.sub$dataset, levels = c("cmaq", "emory", "childs", "aguilera"), 
                          labels = c("Wilkins", "Zhang", "Childs", "Aguilera"))

## zcta-day HIA estimates
zipday <- fread(file.path(outdir1, "results", "an_total_study_period_yearly_mcmc.csv"))
zipday$exposure <- ifelse(zipday$type=="binary", paste0("binary_", zipday$threshold), zipday$threshold)
zipday$outcome <- "respiratory"
zipday$lag <- "same_day"
zipday$hia_crf <- "zcta_day_mcmc"
zipday$hia_exposure <- "zcta"
zipday$hia_count <- NA
zipday$used.zcta <- NA
zipday$exposed.zcta <- NA
zipday$exposed.zcta.day <- zipday$n_zcta_days_used
zipday$case.count <- zipday$observed_cases_used
zipday$subgroup <- "all"
sub.zipday <- fread(file.path(outdir1, "results", "an_period_total_by_race_age_domain_mcmc.csv"))
sub.zipday$exposure <- ifelse(sub.zipday$type=="binary", paste0("binary_", sub.zipday$threshold), sub.zipday$threshold)
sub.zipday$outcome <- "respiratory"
sub.zipday$hia_crf <- paste0("zcta_day_mcmc_", gsub("_crf", "", sub.zipday$crf_source))
sub.zipday$hia_exposure <- "zcta"
sub.zipday$hia_count <- NA
sub.zipday$used.zcta <- NA
sub.zipday$exposed.zcta <- NA
sub.zipday$exposed.zcta.day <- NA
sub.zipday$case.count <- sub.zipday$observed_cases_used
sub.zipday$subgroup <- sub.zipday$subgroup_domain
sub.zipday$year <- "all"

## state-period HIA estimates
st <- fread(file.path(outdir1, "results", "an_binary_linear_state_hia.csv"))
st$an.se <- NULL
st$exposure <- ifelse(st$type=="binary", paste0("binary_", st$threshold), st$threshold)
## overall HIA results estimated using group-specific state-level exposures and group-specific and overall CRF
sub <- fread(file.path(outdir1, "results", "an_binary_linear_state_hia_race_age_overall_total.csv"))
sub$exposure <- ifelse(sub$type=="binary", paste0("binary_", sub$threshold), sub$threshold)
sub$outcome <- "respiratory"
sub$used.zcta <- sub$exposed.zcta <- sub$exposed.zcta.day <- sub$case.count <- NA
temp1 <- sub[,.(dataset, type, exposure, outcome, lag, year, estimate, hia_crf, hia_exposure, hia_count, used.zcta, exposed.zcta, exposed.zcta.day, an_overall, an_overall.ll, an_overall.ul, subgroup, case.count)]
names(temp1)[14:16] <- c("an", "an.ll", "an.ul")
temp1$hia_crf <- paste0(temp1$hia_crf, "_overall")
temp2 <- sub[,.(dataset, type, exposure, outcome, lag, year, estimate, hia_crf, hia_exposure, hia_count, used.zcta, exposed.zcta, exposed.zcta.day, an, an.ll, an.ul, subgroup, case.count)]
temp2$hia_crf <- paste0(temp2$hia_crf, "_subgroup")
sub.long <- rbind(temp1, temp2)

## combined HIA results
bar <- st[,.(dataset, type, exposure, outcome, lag, year, estimate, hia_crf, hia_exposure, hia_count, used.zcta, exposed.zcta, exposed.zcta.day, an, an.ll, an.ul, case.count)]
bar$subgroup <- "all"
bar <- rbind(bar, sub.long)
bar <- rbind(bar, 
             zipday[,.(dataset, type, exposure, outcome, lag, year, estimate, hia_crf, hia_exposure, hia_count, used.zcta, exposed.zcta, exposed.zcta.day, an, an.ll, an.ul, case.count, subgroup)])
bar <- rbind(bar, 
             sub.zipday[,.(dataset, type, exposure, outcome, lag, year, estimate, hia_crf, hia_exposure, hia_count, used.zcta, exposed.zcta, exposed.zcta.day, an, an.ll, an.ul, case.count, subgroup)])

## organize variables
bar$hia_count <- ifelse(is.na(bar$hia_count) & substring(bar$hia_crf, 1, 8)=="zcta_day", "zcta_zcta_days", paste("state", bar$hia_count, sep="_"))
bar$method <- paste(bar$hia_count, bar$hia_exposure, sep="_") ## spatial resolution for af_baseline rate_exposure
bar$method <- gsub("_days", "", bar$method)
bar$ci.method <- gsub("state_period_|_overall|_subgroup|zcta_day_", "", bar$hia_crf)
bar$hia_crf <- gsub("_delta|_direct|_mcmc", "", bar$hia_crf)
bar$dataset <- factor(bar$dataset, levels = c("cmaq", "emory", "childs", "aguilera"), 
                      labels = c("Wilkins", "Zhang", "Childs", "Aguilera"))

## race and age specific HIA
### group-specific HIA results estimated using zcta-day level exposures
subspec.zipday <- fread(file.path(outdir1, "results", "an_period_total_race_age_specific_zctaday_mcmc.csv"))
subspec.zipday$exposure <- ifelse(subspec.zipday$type=="binary", paste0("binary_", subspec.zipday$threshold), subspec.zipday$threshold)
subspec.zipday$year <- "all"
subspec.zipday$hia_crf <- paste0("zcta_day_mcmc_", gsub("_crf", "", subspec.zipday$crf_source))
subspec.zipday$hia_exposure <- "zcta"
subspec.zipday$hia_count <- "zcta_zcta_days"
subspec.zipday$used.zcta <- NA
subspec.zipday$exposed.zcta <- NA
subspec.zipday$exposed.zcta.day <- NA
subspec.zipday$case.count <- subspec.zipday$observed_cases_used

## group-specific HIA results estimated using state-level exposures and group-specific and overall CRF
st.sub <- fread(file.path(outdir1, "results", "an_binary_linear_state_hia_race_age_overall_specific.csv"))
st.sub$an.se_overall <- st.sub$an.se <- NULL
st.sub$exposure <- ifelse(st.sub$type=="binary", paste0("binary_", st.sub$threshold), st.sub$threshold)
temp1 <- st.sub[,.(dataset, type, exposure, outcome, lag, year, estimate, hia_crf, hia_exposure, hia_count, used.zcta, exposed.zcta, exposed.zcta.day, an_overall, an.ll_overall, an.ul_overall, case.count)]
names(temp1)[14:16] <- c("an", "an.ll", "an.ul")
temp1$hia_crf <- paste0(temp1$hia_crf, "_overall")
temp2 <- st.sub[,.(dataset, type, exposure, outcome, lag, year, estimate, hia_crf, hia_exposure, hia_count, used.zcta, exposed.zcta, exposed.zcta.day, an, an.ll, an.ul, case.count)]
temp2$hia_crf <- paste0(temp2$hia_crf, "_subgroup")

## combined results
bar.sub <- rbind(temp1, temp2)
bar.sub <- rbind(bar.sub, 
                 subspec.zipday[, .(dataset, type, exposure, outcome, lag, year, estimate, hia_crf, hia_exposure, hia_count, used.zcta, exposed.zcta, exposed.zcta.day, an, an.ll, an.ul, case.count)])

## organize variables
bar.sub$subgroup <- gsub("respiratory_", "", bar.sub$outcome)
bar.sub$ci.method <- gsub("state_period_|_overall|_subgroup|zcta_day_", "", bar.sub$hia_crf)
bar.sub$hia_crf <- gsub("_delta|_direct|_mcmc", "", bar.sub$hia_crf)
bar.sub$type <- ifelse(bar.sub$subgroup %in% c("age0to14", "age15to64", "age65up"), "age", "race and ethnicity")
bar.sub$dataset <- factor(bar.sub$dataset, levels = c("cmaq", "emory", "childs", "aguilera"), 
                          labels = c("Wilkins", "Zhang", "Childs", "Aguilera"))

## Ben-MAP HIA estimates calculated based on dataset-specific ORs (linear)
benmap <- fread(file.path(outdir1, "results", "benmap_all_2008_2018.csv"))
benmap$est <- benmap$ed_resp_point + benmap$ha_resp_point
## below are just approximations--the CI is not symmetric
## I can't directly add the limits because the random sample might have a different order
benmap$ha.se <- (benmap$ha_resp_97.5 - benmap$ha_resp_2.5) / (2*1.96)
benmap$ed.se <- (benmap$ed_resp_97.5 - benmap$ed_resp_2.5) / (2*1.96)
benmap$pooled.se <- sqrt(benmap$ed.se^2 + benmap$ha.se^2)
benmap$est.ll <- benmap$est - 1.96 * benmap$pooled.se
benmap$est.ul <- benmap$est + 1.96 * benmap$pooled.se
benmap$dataset <- factor(benmap$dataset, levels = c("cmaq", "zhang", "childs", "aguilera"), 
                         labels = c("Wilkins", "Zhang", "Childs", "Aguilera"))
######################

## creating etable 1 (HIA estimates)
## calculting percentage changes, percentage among ACU in exposed zipcode-days and all zipcode-days
tab1 <- numeric()
######################
## Figure 1, remove binary_0 and restricted to basic + linear (zcta_zcta_zcta) + wildfire_ns6tmpt3dptprm
## use overall crf + overall count vs. specific crf + specific count
bar3 <- bar[bar$method=="zcta_zcta_zcta" & bar$year=="all" & 
              bar$estimate=="wildfire_ns6tmpt3dptprm" & bar$hia_crf!="zcta_day_overall" 
            & bar$ci.method=="mcmc" & bar$exposure!="binary_0", 
            c("dataset", "exposure", "year", "estimate", "hia_crf", "subgroup", "method", "an", "an.ll", "an.ul", "case.count")]
bar3$figure <- "Figure 1"
tab1 <- rbind(tab1, as.data.frame(bar3))


##  Figure S1, subgroup-specific hias: specific crf vs. overall crf (using subgroup-specific wf-day counts)
## remove binary_0 and restricted to basic + linear (zcta_zcta_zcta) + wildfire_ns6tmpt3dptprm
bar4 <- bar.sub[bar.sub$year=="all" & 
                  # bar.sub$hia_crf!="state_period_overall" &
                  bar.sub$estimate=="wildfire_ns6tmpt3dptprm" & 
                  bar.sub$hia_count=="zcta_zcta_days" & bar.sub$ci.method=="mcmc" & bar.sub$exposure=="linear", 
                c("dataset", "exposure", "year", "estimate", "hia_crf", "subgroup", "an", "an.ll", "an.ul", "case.count")]
bar4$method <- "zcta_zcta_zcta"
bar4$figure <- "Figure S1"
tab1 <- rbind(tab1, as.data.frame(bar4))

## Figure S4, different meteorological adjustment for binary and linear estimates (HIA and OR)
bar2 <- bar[bar$method=="zcta_zcta_zcta" & bar$year=="all" & 
              bar$subgroup=="all" & bar$ci.method=="mcmc" & bar$exposure=="linear", 
            c("dataset", "exposure", "year", "estimate", "hia_crf", "subgroup", "method", "an", "an.ll", "an.ul", "case.count")]
bar2$figure <- "Figure S4A"
tab1 <- rbind(tab1, as.data.frame(bar2))

## Figure S5, different spatial units and baseline counts for linear
bar5 <- bar[bar$year=="all" & bar$subgroup=="all"& bar$exposure!="binary_0" & 
              bar$estimate=="wildfire_ns6tmpt3dptprm" & bar$method!= "state_all_ct" & bar$ci.method=="mcmc", ]
bar.jenny <- bar5[bar5$exposure=="linear" & bar5$method=="state_all_zcta", ]
bar.jenny$an <- bar.jenny$an.ll <- bar.jenny$an.ul <- NULL
bar.jenny <- merge(bar.jenny, jenny[, .(dataset, est, est.ll, est.ul)], by="dataset", all.x = T)
bar.jenny$method <- "BenMAP (daily Census Tract)"
names(bar.jenny)[18:20] <- c("an", "an.ll", "an.ul")
bar5 <- rbind(bar5, bar.jenny)
bar5$figure <- NA
bar5$figure[bar5$exposure=="linear"] <- "Figure S5A"
bar5$figure[bar5$exposure!="linear" & bar5$method %in% c("zcta_zcta_zcta", "state_wf_zcta")] <- "Figure S5B"
tab1 <- rbind(tab1, as.data.frame(bar5[,c("dataset", "exposure", "year", "estimate", "hia_crf", 
                                          "subgroup", "method", "an", "an.ll", "an.ul", "case.count", "figure")]))

## Figure 2 and eFigure, by year and metrics
bar7 <- bar[bar$exposure!="binary_0" &bar$subgroup=="all"  & bar$year!="all" & 
              bar$estimate=="wildfire_ns6tmpt3dptprm" & bar$method== "zcta_zcta_zcta" &
              bar$ci.method=="mcmc", 
            c("dataset", "exposure", "year", "estimate", "hia_crf", "subgroup", "method", "an", "an.ll", "an.ul", "case.count")]
bar7$figure <- ifelse(bar7$exposure=="linear", "Figure 2", "Figure S3")
tab1 <- rbind(tab1, as.data.frame(bar7))

locs <- which(duplicated(tab1[, 1:10]))
tab1 <- tab1[-locs, ]

## calculated % of exposed ACU in the study period
setnames(tab1, "case.count", "exposed.acu")
tab1$exposed.acu[which(!tab1$method %in% c("zcta_zcta_zcta", "state_wf_zcta"))] <- NA
tab1$percentage.exacu.raw <- 100*tab1$an/tab1$exposed.acu
tab1$percentage.exposed.acu <-  as.character(round(tab1$percentage.exacu.raw, digits=2))

## calculated % of all ACU in the study period
totalacu <- rbind(unique(bar[bar$method=="state_all_zcta" & bar$subgroup=="all" & bar$dataset=="Wilkins", 
                             c("year", "case.count", "subgroup")]),
                  unique(bar.sub[bar.sub$hia_count=="all_days" & bar.sub$subgroup!="all" & bar.sub$dataset=="Wilkins" & bar.sub$year=="all", 
                                 c("year", "case.count", "subgroup")])
)
temp <- unique(bar[bar$method=="state_all_zcta" & bar$subgroup=="all" & bar$dataset=="Wilkins" & bar$year=="all", 
                   c("year", "case.count")])
temp <- rbind(temp, temp)
temp$subgroup <- c("age", "race")
totalacu <- rbind(temp, totalacu)
names(totalacu)[2] <- "total.acu"
tab1 <- merge(tab1, totalacu, by=c("year", "subgroup"), all.x = TRUE)
tab1$percentage.totalacu.raw <- 100*tab1$an/tab1$total.acu
tab1$percentage.total.acu <-  as.character(round(tab1$percentage.totalacu.raw, digits=2))
tab1$percentage.total.acu <- ifelse( tab1$percentage.total.acu=="0", "<0.01", tab1$percentage.total.acu)



tab1$exposure <- factor(tab1$exposure, levels = c("binary_5", "binary_15", "binary_35","linear"), 
                        labels = c("Binary with 5 threshold", "Binary with 15 threshold", "Binary with 35 threshold", "Linear"))
tab1$estimate <- factor(tab1$estimate, levels = c("wildfire_ns6tmpt3dptprm", "wildfire", "wildfire_ns6tmpt3dptp"), 
                        labels = c("Reference (-3 to same-day)", "None", "Same-day"))
tab1$method <- factor(tab1$method, 
                      levels = c("zcta_zcta_zcta", "state_wf_zcta", "state_all_zcta", "BenMAP (daily Census Tract)"), 
                      labels = c("Reference (daily exposure & daily case count)", "Alt. 1 (average & sum across WF days)", 
                                 "Alt. 2 (average & sum across all days)", "BenMAP (daily & sum across all days)"))
tab1$hia_crf <- gsub("zcta_day_", "", tab1$hia_crf)
tab1$hia_crf <- gsub("state_period|zcta_day", "Overall", tab1$hia_crf)
tab1$hia_crf <- gsub("overall", "Overall", tab1$hia_crf)
tab1$hia_crf <- ifelse(tab1$subgroup %in% c("age", "age0to14", "age15to64", "age65up") & tab1$hia_crf=="subgroup", "Age group-specific", tab1$hia_crf)
tab1$hia_crf <- ifelse(tab1$subgroup %in% c("race", "asian", "black", "hispanic", "raceother", "white") & tab1$hia_crf=="subgroup", "Race and ethnicity-specific", tab1$hia_crf)
tab1$hia_crf <- factor(tab1$hia_crf, 
                       levels = c(
                         "Overall", 
                         "Age group-specific",
                         "Race and ethnicity-specific"))
tab1$hia_sum <- ifelse(tab1$subgroup %in% c("age", "race"), "all", tab1$subgroup)
tab1$hia_sum <- factor(tab1$hia_sum, 
                       levels = c(
                         "all", 
                         "age0to14", "age15to64", "age65up",
                         "asian", "black", "hispanic", "raceother", "white"),
                       labels = c(
                         "All", 
                         "Age 0 to 14", "Age 15 to 64", "Age 65 up",
                         "Asian", "Black", "Hispanic", "Other races", "White")
)
tab1$subgroup <- NULL

## calculate % of AN relative to reference calculations
ref <- tab1[which(tab1$exposure=="Linear" & tab1$year=="all" & tab1$hia_crf=="Overall" & 
                    tab1$hia_sum=="All" & tab1$method=="Reference (daily exposure & daily case count)" &
                    tab1$estimate == "Reference (-3 to same-day)"), c("dataset", "year", "an")]
names(ref)[3] <- "an.ref"
tab1 <- merge(tab1, ref, all.x = TRUE, by= c("dataset", "year"))
tab1$an.ref[which(tab1$exposure=="Linear" & tab1$year=="all" & tab1$hia_crf=="Overall" & 
                    tab1$hia_sum=="All" & tab1$method=="Reference (daily exposure & daily case count)" &
                    tab1$estimate == "Reference (-3 to same-day)")] <- ref$an.ref[ref$dataset=="Childs"]
tab1$percentage.change <- round(100*(tab1$an - tab1$an.ref)/tab1$an.ref, digits=1)

tab1 <- tab1[order(tab1$dataset), ]
tab1 <- tab1[order(tab1$exposure), ]
tab1 <- tab1[order(tab1$hia_crf), ]
tab1 <- tab1[order(tab1$hia_sum), ]
tab1 <- tab1[order(tab1$method), ]
tab1 <- tab1[order(tab1$estimate), ]
tab1 <- tab1[order(tab1$year, decreasing = T), ]

tab1$figure <- factor(tab1$figure, 
                      levels = c(
                        "Figure 1", "Figure 2", 
                        "Figure S1", "Figure S3", "Figure S4A", "Figure S5A", "Figure S5B"))
tab1 <- tab1[order(tab1$figure), ]

tab1 <- tab1[, c("figure", "year", "dataset", "exposure", "hia_crf", "hia_sum", 
                 "estimate", "method", "an", "an.ll", "an.ul", "an.ref", "percentage.change", 
                 "total.acu", "percentage.total.acu", "exposed.acu", "percentage.exposed.acu")]
names(tab1)[4:12] <- c("exposure.metric", "concentration.response.function", "sum.across", 
                       "meteorologics.adjustment", "temporal.resolution", 
                       "attributable.number", 
                       "an.lower.limit", "an.upper.limit", "an.reference")
write.csv(tab1, file.path(outdir1, "figures", "eTabl1.csv"), row.names = FALSE)
######################

## creating etable 2 (or estimates)
tab2 <- numeric()
######################
## Figure S2, subgroup specific ors
foo.sub.wfajrm <- rbind(
  cbind(foo[foo$estimate=="wildfire_ns6tmpt3dptprm" & foo$exposure %in% c("linear", "binary_5", "binary_15", "binary_35"), 
            c("dataset", "exposure", "estimate", "outcome", "est", "ll", "ul", "se")], figure=NA), 
  cbind(foo.sub[foo.sub$estimate=="wildfire_ns6tmpt3dptprm" & foo.sub$exposure=="linear", 
                c("dataset", "exposure", "estimate", "outcome", "est", "ll", "ul", "se")], figure="Figure S2"))
foo.sub.wfajrm$figure[is.na(foo.sub.wfajrm$figure) & foo.sub.wfajrm$exposure=="linear"] <- "Figure S2"
foo.sub.wfajrm$subgroup <- gsub("respiratory_", "", foo.sub.wfajrm$outcome)
foo.sub.wfajrm$subgroup <- gsub("respiratory", "all", foo.sub.wfajrm$subgroup)
foo.sub.wfajrm$outcome <- NULL
tab2 <- rbind(tab2, as.data.frame(foo.sub.wfajrm))

## Figure S4, different meteorological adjustment for binary and linear estimates (HIA and OR)
foo1 <- foo[foo$exposure=="linear",  c("dataset", "exposure", "estimate", "est", "ll", "ul", "se")]
foo1$figure <- "Figure S4B"
foo1$subgroup <- "all"
tab2 <- rbind(tab2, as.data.frame(foo1))

tab2$subgroup <- factor(tab2$subgroup, 
                        levels = c("all",
                                   "age0to14", "age15to64", "age65up",
                                   "asian", "black", "hispanic", "raceother", "white"),
                        labels = c("All",
                                   "Age 0 to 14", "Age 15 to 64", "Age 65 up",
                                   "Asian", "Black", "Hispanic", "Other races", "White")
)
tab2$estimate <- factor(tab2$estimate, levels = c("wildfire_ns6tmpt3dptprm", "wildfire", "wildfire_ns6tmpt3dptp"), 
                        labels = c("Reference (-3 to same-day)", "None", "Same-day"))
tab2$exposure <- factor(tab2$exposure, levels = c("binary_5", "binary_15", "binary_35","linear"), 
                        labels = c("Binary with 5 threshold", "Binary with 15 threshold", "Binary with 35 threshold", "Linear"))

tab2 <- tab2[order(tab2$dataset), ]
tab2 <- tab2[order(tab2$exposure), ]
tab2 <- tab2[order(tab2$estimate), ]
tab2 <- tab2[order(tab2$figure), ]

tab2 <- tab2[, c("figure", "dataset", "exposure", "subgroup",
                 "estimate", "est", "ll", "ul", "se")]
names(tab2)[3:9] <- c("exposure.metric", "subgroup", 
                      "meteorologics.adjustment", "odds.ratio", 
                      "or.lower.limit", "or.upper.limit", "log.or.standard.error")
write.csv(tab2, file.path(outdir1, "results", "eTabl2.csv"), row.names = FALSE)
######################

dodge <- position_dodge(width=0.8)

## Figure 1, age, race and overall crf based total hia, restricted to one type of estimate (wildfire_ns6tmpt3dptprm), most conservative
## also Figure S1, age, race, and overall crf based group-specific hia for wf_days
## also Figure S2, age, race, and overall ors
######################
## Figure 1
bar3 <- bar[bar$exposure!="binary_0" & bar$method=="zcta_zcta_zcta" & bar$year=="all" & 
              bar$estimate=="wildfire_ns6tmpt3dptprm" & bar$ci.method=="mcmc", ]
bar3$exposure <- factor(bar3$exposure, levels = c("binary_5", "binary_15", "binary_35","linear"), 
                        labels = c("Binary 5", "Binary 15", "Binary 35", "Linear"))
bar3$subgroup <- factor(bar3$subgroup, levels = c("all", "age", "race"), 
                        labels = c("Overall", "Age group-specific", "Race and ethnicity-specific"))
png(file.path(outdir1, "figures", "fiugre1_hia_subgroup_zcta_zcta_zcta_ns6tmpt3dptprm_by_crf.png"),
    width=6,height=4,units="in", res = 600, bg="transparent", 
    pointsize=12, family="sans")
print(ggplot(bar3, aes(y=an, x=exposure, ymax=an.ul, ymin=an.ll, col=subgroup)) +
        geom_hline(yintercept = 0, col="darkgrey", linewidth=1.2) +
        geom_point(position=dodge, size=2) + geom_errorbar(position=dodge, width=0.2, linewidth=1) +
        scale_color_brewer(palette = "Set2") +
        facet_grid(.~dataset) + 
        labs(title="", x="Exposure metrics",
             y= "Attributable number (2008-2018)", color = "Concentration-response\nfunction") +
        guides(color = guide_legend(nrow=2, byrow=T)) +
        theme_bw()+
        theme(text = element_text(size=11), plot.title = element_text(hjust = 0.5),
              axis.text.x=element_text(angle=45, hjust=1, vjust=1),
              legend.position = "bottom")
)
dev.off()

## Figure S2, subgroup specific ors
subgroups <- list("all",
                  c("age0to14", "age15to64", "age65up"),
                  c("asian", "black", "hispanic", "raceother", "white")) 
names(subgroups) <- c("All", "Age", "Race and Ethnicity")

foo.sub.wfajrm <- rbind(foo[foo$estimate=="wildfire_ns6tmpt3dptprm" & foo$exposure=="linear", ], 
                        foo.sub[foo.sub$estimate=="wildfire_ns6tmpt3dptprm" & foo.sub$exposure %in% c("linear", "binary_5", "binary_15", "binary_35"), ])
foo.sub.wfajrm$subgroup <- gsub("respiratory_", "", foo.sub.wfajrm$outcome)
foo.sub.wfajrm$subgroup <- gsub("respiratory", "all", foo.sub.wfajrm$subgroup)
foo.sub.wfajrm$type <- NA
for (type_ in names(subgroups)){
  foo.sub.wfajrm$type <- ifelse(foo.sub.wfajrm$subgroup %in% subgroups[[type_]], type_, foo.sub.wfajrm$type)
}
foo.sub.wfajrm$type <- factor(foo.sub.wfajrm$type, levels = names(subgroups))
foo.sub.wfajrm$subgroup <- factor(foo.sub.wfajrm$subgroup, 
                                  levels = c("all",
                                             "age0to14", "age15to64", "age65up",
                                             "asian", "black", "hispanic", "raceother", "white"),
                                  labels = c("All",
                                             "Age 0 to 14", "Age 15 to 64", "Age 65 up",
                                             "Asian", "Black", "Hispanic", "Other races", "White")
)
sel.colors <- brewer.pal(4, name = "Set2")
png(file.path(outdir1, "figures", "efigure2_or_subgroup_specific_zcta_zcta_ns6tmpt3dptprm_linear.png"),
    width=6,height=4,units="in", res = 600, bg="transparent", 
    pointsize=14, family="sans")
ggplot(foo.sub.wfajrm, aes(y=est, x=subgroup, ymax=ll, ymin=ul, col=dataset)) + 
  geom_hline(yintercept = 1, col="darkgrey", linewidth=1) +
  geom_hline(data = foo.temp[foo.temp$dataset=="Wilkins" & foo.temp$type=="All", .(est, exposure)], 
             aes(yintercept = est), linetype = 1,
             col=sel.colors[1], linewidth=0.8, alpha=0.5) +
  geom_hline(data = foo.temp[foo.temp$dataset=="Zhang" & foo.temp$type=="All", .(est, exposure)], 
             aes(yintercept = est), linetype = 1,
             col=sel.colors[2], linewidth=0.8, alpha=0.5) +
  geom_hline(data = foo.temp[foo.temp$dataset=="Childs" & foo.temp$type=="All", .(est, exposure)], 
             aes(yintercept = est), linetype = 1,
             col=sel.colors[3], linewidth=0.8, alpha=0.5) +
  geom_hline(data = foo.temp[foo.temp$dataset=="Aguilera" & foo.temp$type=="All", .(est, exposure)], 
             aes(yintercept = est), linetype = 1,
             col=sel.colors[4], linewidth=0.8, alpha=0.5) +
  geom_point(position=dodge, size=3) + geom_errorbar(position=dodge, width=0.2, linewidth=1.5) + 
  scale_color_manual(values = sel.colors) +
  facet_grid(.~type, scales = "free", space = "free_x") +
  labs(title="", x="Subgroup",
       y= "Odds Ratio", color = "Exposure dataset") +
  theme_bw()+
  theme(text = element_text(size=14), plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 45, hjust = 1),
        # panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        strip.background = element_blank(),
        strip.placement = "inside", 
        legend.position = "bottom"
  )
dev.off()


##  Figure S1, subgroup-specific hias: specific crf vs. overall crf (using subgroup-specific wf-day counts)
bar4 <- bar.sub[bar.sub$exposure=="linear" & bar.sub$year=="all" & 
                  bar.sub$estimate=="wildfire_ns6tmpt3dptprm" & 
                  bar.sub$hia_count=="zcta_zcta_days" & bar.sub$ci.method=="mcmc", ]
bar4$hia_crf <- gsub("zcta_day_", "", bar4$hia_crf)
bar4$type <- factor(bar4$type, levels = c(
  "age", "race and ethnicity"), 
  labels = c(
    "Age group", "Race and ethnicity"))
bar4$subgroup <- factor(bar4$subgroup, 
                        levels = c(
                          "age0to14", "age15to64", "age65up",
                          "asian", "black", "hispanic", "raceother", "white"),
                        labels = c(
                          "Age 0 to 14", "Age 15 to 64", "Age 65 up",
                          "Asian", "Black", "Hispanic", "Other races", "White")
)
png(file.path(outdir1, "figures", "efigure1_hia_subgroup_specific_zcta_zcta_zcta_ns6tmpt3dptprm_by_crf_linear.png"),
    width=6,height=6,units="in", res = 600, bg="transparent", 
    pointsize=12, family="sans")
ggplot(bar4, aes(y=an, x=subgroup, ymax=an.ul, ymin=an.ll, col=hia_crf, shape=hia_crf)) + 
  geom_hline(yintercept = 1, col="darkgrey", linewidth=1.2) +
  geom_point(position=dodge, size=2) + geom_errorbar(position=dodge, width=0.2, linewidth=1.2) + 
  scale_color_brewer(palette = "Set2") +
  facet_grid(dataset~type, scales = "free", space = "free_x") +
  labs(title="", x="Subgroup",
       y= "Attributable number (2008-2018)", color = "Concentration-response function", shape="Concentration-response function") +
  theme_bw()+
  theme(text = element_text(size=12), plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.background = element_blank(),
        strip.placement = "inside",
        legend.position = "bottom")
dev.off()
######################

## Figure 2 and Figure S3, by year and metrics
######################
for (metric in c("binary_5", "binary_15", "binary_35","linear")) {
  bar7 <- bar[bar$exposure==metric & bar$subgroup=="all"  & bar$year!="all" & 
                bar$estimate=="wildfire_ns6tmpt3dptprm" & bar$method== "zcta_zcta_zcta" &
                bar$ci.method=="mcmc", ]
  
  png(file.path(outdir1, "figures", paste0("hia_all_zcta_zcta_zcta_", metric,"_by_year.png")),
      width=6,height=4,units="in", res = 600, bg="transparent", 
      pointsize=12, family="sans")
  print(ggplot(bar7,aes(y=an, x=year,group = dataset)) +
          geom_hline(yintercept = 0, col="black", size=1) +
          geom_line(aes(color=dataset), size=1) +
          geom_ribbon(aes(ymin = an.ll, ymax = an.ul, fill=dataset), linetype = 0, alpha = 0.5)+
          scale_color_brewer(palette = "Set2") +
          scale_fill_brewer(palette = "Set2") +
          labs(title="", x="Year",
               y= "Annual attributable number", color = "Exposure\ndataset", fill = "Exposure\ndataset") +
          theme_bw()+
          theme(text = element_text(size=11), plot.title = element_text(hjust = 0.5),
                axis.text.x=element_text(angle=45, hjust=1, vjust=1))
  )
  dev.off()
}

######################

## Figure S4, different meteorological adjustment for binary and linear estimates (HIA and OR)
######################
bar2 <- bar[bar$exposure=="linear" & bar$method=="zcta_zcta_zcta" & bar$year=="all" & 
              bar$subgroup=="all" & bar$ci.method=="mcmc", ]
bar2$estimate <- factor(bar2$estimate, levels = c("wildfire_ns6tmpt3dptprm", "wildfire", "wildfire_ns6tmpt3dptp"), 
                        labels = c("Reference (-3 to same-day)", "None", "Same-day"))

p1 <- ggplot(bar2, aes(y=an, x=estimate, ymax=an.ul, ymin=an.ll)) +
  geom_hline(yintercept = 0, col="darkgrey", linewidth=1.2) +
  geom_point(position=dodge, size=2) + geom_errorbar(position=dodge, width=0.2, linewidth=1) +
  facet_grid(.~dataset) + 
  labs(title="", x="Adjustment for meteorological conditions",
       y= "Attributable number (2008-2018)") +
  theme_bw()+
  theme(text = element_text(size=11), plot.title = element_text(hjust = 0.5),
        axis.text.x=element_text(angle=45, hjust=1, vjust=1), legend.position = "none")

foo1 <- foo[foo$exposure=="linear", ]
foo1$estimate <- factor(foo1$estimate, levels = c("wildfire_ns6tmpt3dptprm", "wildfire", "wildfire_ns6tmpt3dptp"), 
                        labels = c("Reference (-3 to same-day)", "None", "Same-day"))
p2 <- ggplot(foo1, aes(y=est, x=estimate, ymax=ul, ymin=ll)) +
  geom_hline(yintercept = 1, col="darkgrey", linewidth=1.2) +
  geom_point(position=dodge, size=2) + geom_errorbar(position=dodge, width=0.2, linewidth=1) +
  facet_grid(.~dataset) + 
  labs(title="", x="Adjustment for meteorological conditions",
       y= "Odds Ratio") +
  theme_bw()+
  theme(text = element_text(size=11), plot.title = element_text(hjust = 0.5),
        axis.text.x=element_text(angle=45, hjust=1, vjust=1), legend.position = "none")

png(file.path(outdir1, "figures", "efigure4_linear_zcta_zcta_zcta_by_meteorological_adjustment_hia_or.png"),
    width=8,height=8,units="in", res = 600, bg="white",
    family="sans")
plot_grid(p1, p2, labels="AUTO", nrow = 2)
dev.off()
######################

## Figure S5, different spatial units and baseline counts for linear
######################
bar5 <- bar[bar$exposure!="binary_0"  & bar$year=="all" & bar$subgroup=="all" & 
              bar$estimate=="wildfire_ns6tmpt3dptprm" & bar$method!= "state_all_ct" & bar$ci.method=="mcmc", ]

bar.benmap <- bar5[bar5$exposure=="linear" & bar5$method=="state_all_zcta", ]
bar.benmap$an <- bar.benmap$an.ll <- bar.benmap$an.ul <- NULL
bar.benmap <- merge(bar.benmap, benmap[, .(dataset, est, est.ll, est.ul)], by="dataset", all.x = T)
bar.benmap$method <- "BenMAP (daily)"
names(bar.benmap)[18:20] <- c("an", "an.ll", "an.ul")

bar5 <- rbind(bar5, bar.benmap)

bar5$method <- factor(bar5$method, 
                      levels = c("zcta_zcta_zcta", "state_wf_zcta", "state_all_zcta", "BenMAP (daily)"), 
                      labels = c("Reference (daily exposure & daily case count)", "Alt. 1 (average & sum across WF days)", 
                                 "Alt. 2 (average & sum across all days)", "BenMAP (daily & sum across all days)"))

bar6 <- bar5[bar5$exposure=="Linear", ]
p1 <- ggplot(bar6, aes(y=an, x=exposure, ymax=an.ul, ymin=an.ll, col=method)) +
  geom_hline(yintercept = 0, col="darkgrey", linewidth=1.2) +
  geom_point(position=dodge, size=2) + geom_errorbar(position=dodge, width=0.2, linewidth=1) +
  facet_grid(.~dataset) +
  scale_color_brewer(palette = "Set2") +
  labs(title="",
       y= "Attributable number (2008-2018)", x= "Exposure metrics") +
  theme_bw()+
  theme(text = element_text(size=11), plot.title = element_text(hjust = 0.5),
        axis.text.x=element_text(angle=45, hjust=1, vjust=1),
        legend.position = "none",
        plot.margin = unit(c(5.5, 5.5, 5.5, 20), "points"))

bar10 <- bar5[bar5$method %in% c("Reference (daily exposure & daily case count)", "Alt. 1 (average & sum across WF days)") & bar5$exposure!="Linear", ]
p2 <- ggplot(bar10, aes(y=an, x=exposure, ymax=an.ul, ymin=an.ll, col=method)) +
  geom_hline(yintercept = 0, col="darkgrey", linewidth=1.2) +
  geom_point(position=dodge, size=2) + geom_errorbar(position=dodge, width=0.2, linewidth=1) +
  scale_color_brewer(palette = "Set2") +
  # scale_linetype_manual(values = c("dashed", "dotted")) +
  facet_grid(~dataset) + 
  labs(title="", x="Exposure metrics",
       y= "Attributable number (2008-2018)", color = "Temporal resolution of\nexposure and health data"
  ) +
  theme_bw()+
  theme(text = element_text(size=11), plot.title = element_text(hjust = 0.5),
        axis.text.x=element_text(angle=45, hjust=1, vjust=1),
        legend.position = "none")

legend_f <- get_plot_component(
  ggplot(bar6, aes(y=an, x=method, ymax=an.ul, ymin=an.ll, col=method)) +
    geom_hline(yintercept = 0, col="darkgrey", linewidth=1.2) +
    geom_point(position=dodge, size=2) + geom_errorbar(position=dodge, width=0.2, linewidth=1) +
    facet_grid(.~dataset) + 
    scale_color_brewer(palette = "Set2") +
    guides(color = guide_legend(nrow=2, byrow=T)) +
    labs(title="",
         y= "Attributable number (2008-2018)", x= "",
         col = "Temporal resolution of\nexposure and health data") +
    theme_bw()+
    theme(text = element_text(size=11), plot.title = element_text(hjust = 0.5),
          axis.text.x=element_blank(), legend.position = "bottom"
    ), "guide-box", return_all = TRUE
)[[3]]

png(file.path(outdir1, "figures", "efigure5_hia_rate_all_linear_by_hia_method.png"),
    width=8,height=8,units="in", res = 600, bg="white",
    family="sans")
p <- plot_grid(p1, p2, labels="AUTO", nrow = 2)
plot_grid(p, legend_f, ncol=1, rel_heights = c(1, 0.15))
dev.off()

######################

