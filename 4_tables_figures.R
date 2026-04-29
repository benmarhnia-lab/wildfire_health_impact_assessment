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

## Main HIA estimates
st <- fread(file.path(outdir1, "results", "an_binary_linear_state_hia_040725.csv"))
st$an.se <- NULL
st$exposure <- ifelse(st$type=="binary", paste0("binary_", st$threshold), st$threshold)
## overall HIA results estimated using group-specific state-level exposures and group-specific and overall CRF
sub <- fread(file.path(outdir1, "results", "an_binary_linear_state_hia_race_age_overall_total_040725.csv"))
sub$exposure <- ifelse(sub$type=="binary", paste0("binary_", sub$threshold), sub$threshold)
sub$outcome <- "respiratory"
sub$used.zcta <- sub$exposed.zcta <- sub$exposed.zcta.day <- sub$case.count <- NA
temp1 <- sub[,.(dataset, type, exposure, outcome, lag, year, estimate, hia_crf, hia_exposure, hia_count, used.zcta, exposed.zcta, exposed.zcta.day, an_overall, an_overall.ll, an_overall.ul, subgroup, case.count)]
names(temp1)[14:16] <- c("an", "an.ll", "an.ul")
temp1$hia_crf <- paste0(temp1$hia_crf, "_overall")
temp2 <- sub[,.(dataset, type, exposure, outcome, lag, year, estimate, hia_crf, hia_exposure, hia_count, used.zcta, exposed.zcta, exposed.zcta.day, an, an.ll, an.ul, subgroup, case.count)]
temp2$hia_crf <- paste0(temp2$hia_crf, "_subgroup")
sub.long <- rbind(temp1, temp2)
## combined results
bar <- st[,.(dataset, type, exposure, outcome, lag, year, estimate, hia_crf, hia_exposure, hia_count, used.zcta, exposed.zcta, exposed.zcta.day, an, an.ll, an.ul, case.count)]
bar$subgroup <- "all"
bar <- rbind(bar, sub.long)
## organize variables
bar$hia_count <- ifelse(is.na(bar$hia_count) & bar$hia_crf=="zcta_day", "zcta_zcta_days", paste("state", bar$hia_count, sep="_"))
bar$method <- paste(bar$hia_count, bar$hia_exposure, sep="_") ## spatial resolution for af_baseline rate_exposure
bar$method <- gsub("_days", "", bar$method)
bar$ci.method <- gsub("state_period_|_overall|_subgroup", "", bar$hia_crf)
bar$hia_crf <- gsub("_delta|_direct|_mcmc", "", bar$hia_crf)
bar$dataset <- factor(bar$dataset, levels = c("cmaq", "emory", "childs", "aguilera"), 
                      labels = c("Wilkins", "Zhang", "Childs", "Aguilera"))

## race and age specific HIA
## group-specific HIA results estimated using state-level exposures and group-specific and overall CRF
st.sub <- fread(file.path(outdir1, "results", "an_binary_linear_state_hia_race_age_overall_specific_040725.csv"))
st.sub$an.se_overall <- st.sub$an.se <- NULL
st.sub$exposure <- ifelse(st.sub$type=="binary", paste0("binary_", st.sub$threshold), st.sub$threshold)
temp1 <- st.sub[,.(dataset, type, exposure, outcome, lag, year, estimate, hia_crf, hia_exposure, hia_count, used.zcta, exposed.zcta, exposed.zcta.day, an_overall, an.ll_overall, an.ul_overall, case.count)]
names(temp1)[14:16] <- c("an", "an.ll", "an.ul")
temp1$hia_crf <- paste0(temp1$hia_crf, "_overall")
temp2 <- st.sub[,.(dataset, type, exposure, outcome, lag, year, estimate, hia_crf, hia_exposure, hia_count, used.zcta, exposed.zcta, exposed.zcta.day, an, an.ll, an.ul, case.count)]
temp2$hia_crf <- paste0(temp2$hia_crf, "_subgroup")
bar.sub <- rbind(temp1, temp2)
## organize variables
bar.sub$subgroup <- gsub("respiratory_", "", bar.sub$outcome)
bar.sub$ci.method <- gsub("state_period_|_overall|_subgroup", "", bar.sub$hia_crf)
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
## calculting percentage changes
tab1 <- numeric()
######################
## Figure 1, remove binary_0 and restricted to basic + linear (state_wf_zcta) + wildfire_ns6tmpt3dptprm
## use overall crf + overall count vs. specific crf + specific count
bar3 <- bar[bar$method=="state_wf_zcta" & bar$year=="all" & 
              bar$estimate=="wildfire_ns6tmpt3dptprm" & bar$hia_crf!="state_period_overall" 
            & bar$ci.method=="mcmc" & bar$exposure!="binary_0", 
            c("dataset", "exposure", "year", "estimate", "hia_crf", "subgroup", "ci.method", "method", "an", "an.ll", "an.ul")]
bar3$figure <- "Figure 1"
tab1 <- rbind(tab1, as.data.frame(bar3))


##  efigure 1, subgroup-specific hias: specific crf vs. overall crf (using subgroup-specific wf-day counts)
## remove binary_0 and restricted to basic + linear (state_wf_zcta) + wildfire_ns6tmpt3dptprm
bar4 <- bar.sub[bar.sub$year=="all" & 
                  # bar.sub$hia_crf!="state_period_overall" &
                  bar.sub$estimate=="wildfire_ns6tmpt3dptprm" & 
                  bar.sub$hia_count=="wf_days" & bar.sub$ci.method=="mcmc" & bar.sub$exposure=="linear", 
                c("dataset", "exposure", "year", "estimate", "hia_crf", "subgroup", "ci.method", "an", "an.ll", "an.ul")]
bar4$method <- "state_wf_zcta"
bar4$figure <- "eFigure 1"
tab1 <- rbind(tab1, as.data.frame(bar4))

## eFigure 4, different meteorological adjustment for binary and linear estimates (HIA and OR)
bar2 <- bar[bar$method=="state_wf_zcta" & bar$year=="all" & 
              bar$subgroup=="all" & bar$ci.method=="mcmc" & bar$exposure=="linear", 
            c("dataset", "exposure", "year", "estimate", "hia_crf", "subgroup", "ci.method", "method", "an", "an.ll", "an.ul")]
bar2$figure <- "eFigure 4A"
tab1 <- rbind(tab1, as.data.frame(bar2))

## eFigure 5, different confidence interval methods for binary and linear estimates
bar8 <- bar[bar$method=="state_wf_zcta" & bar$year=="all" & 
              bar$subgroup=="all" & bar$estimate=="wildfire_ns6tmpt3dptprm" & bar$exposure=="linear", 
            c("dataset", "exposure", "year", "estimate", "hia_crf", "subgroup", "ci.method", "method", "an", "an.ll", "an.ul")]
bar8$figure <- "eFigure 5"
tab1 <- rbind(tab1, as.data.frame(bar8))


## eFigure 6, different spatial units and baseline counts for linear
bar5 <- bar[bar$year=="all" & bar$subgroup=="all" & 
              bar$estimate=="wildfire_ns6tmpt3dptprm" & bar$method!= "state_all_ct" & bar$ci.method=="mcmc" & bar$exposure=="linear", ]
bar.benmap <- bar5[bar5$exposure=="linear" & bar5$method=="state_all_zcta", ]
bar.benmap$an <- bar.benmap$an.ll <- bar.benmap$an.ul <- NULL
bar.benmap <- merge(bar.benmap, benmap[, .(dataset, est, est.ll, est.ul)], by="dataset", all.x = T)
bar.benmap$method <- "BenMAP (daily)"
names(bar.benmap)[18:20] <- c("an", "an.ll", "an.ul")
bar5 <- rbind(bar5, bar.benmap)
bar5$figure <- "eFigure 6"
tab1 <- rbind(tab1, as.data.frame(bar5[,c("dataset", "exposure", "year", "estimate", "hia_crf", 
                                          "subgroup", "ci.method", "method", "an", "an.ll", "an.ul", "figure")]))

## Figure 2 and eFigure, by year and metrics
bar7 <- bar[bar$exposure!="binary_0" &bar$subgroup=="all"  & bar$year!="all" & 
              bar$estimate=="wildfire_ns6tmpt3dptprm" & bar$method== "state_wf_zcta" &
              bar$ci.method=="mcmc", 
            c("dataset", "exposure", "year", "estimate", "hia_crf", "subgroup", "ci.method", "method", "an", "an.ll", "an.ul")]
bar7$figure <- ifelse(bar7$exposure=="linear", "Figure 2", "eFigure 3")
tab1 <- rbind(tab1, as.data.frame(bar7))

locs <- which(duplicated(tab1[, 1:11]))
tab1 <- tab1[-locs, ]

tab1$exposure <- factor(tab1$exposure, levels = c("binary_5", "binary_15", "binary_35","linear"), 
                        labels = c("Binary with 5 threshold", "Binary with 15 threshold", "Binary with 35 threshold", "Linear"))
tab1$ci.method <- factor(tab1$ci.method, levels = c("mcmc", "delta", "direct"), 
                         labels = c("Main (Monte Carlo)", "Delta", "Direct"))
tab1$estimate <- factor(tab1$estimate, levels = c("wildfire_ns6tmpt3dptprm", "wildfire", "wildfire_ns6tmpt3dptp"), 
                        labels = c("Main (-3 to same-day)", "None", "Same-day"))
tab1$method <- factor(tab1$method, 
                      levels = c( "state_wf_zcta", "BenMAP (daily)", "state_all_zcta"), 
                      labels = c("Main (sum across WF days)", "BenMAP (daily)", "Common error (sum across all days)"))
tab1$hia_crf <- gsub("state_period_", "", tab1$hia_crf)
tab1$hia_crf <- gsub("state_period", "Overall", tab1$hia_crf)
tab1$hia_crf <- gsub("overall", "Overall", tab1$hia_crf)
tab1$hia_crf <- gsub("subgroup", "Subgroup", tab1$hia_crf)
tab1$hia_crf <- ifelse(tab1$subgroup=="age", "Age group-specific", tab1$hia_crf)
tab1$hia_crf <- ifelse(tab1$subgroup=="race", "Race and ethnicity-specific", tab1$hia_crf)
tab1$hia_crf <- factor(tab1$hia_crf, 
                       levels = c(
                         "Overall", 
                         "Age group-specific",
                         "Race and ethnicity-specific",
                         "Subgroup"))
tab1$hia_sum <- ifelse(tab1$subgroup %in% c("age", "race"), "all", tab1$subgroup)
tab1$hia_sum <- factor(tab1$hia_sum, 
                       levels = c(
                         "all", 
                         "age0to14", "age15to64", "age65up",
                         "asian", "black", "hispanic", "raceother", "white"),
                       labels = c(
                         "Overall", 
                         "Age 0 to 14", "Age 15 to 64", "Age 65 up",
                         "Asian", "Black", "Hispanic", "Other races", "White")
)
tab1$subgroup <- NULL

## calculate percentage change
ref <- tab1[which(tab1$exposure=="Linear" & tab1$year=="all" & tab1$hia_crf=="Overall" & 
                    tab1$hia_sum=="Overall" & tab1$method=="Main (sum across WF days)" &
                    tab1$ci.method=="Main (Monte Carlo)" & tab1$estimate == "Main (-3 to same-day)"), c("dataset", "year", "an")]
names(ref)[3] <- "an.ref"
tab1 <- merge(tab1, ref, all.x = TRUE, by= c("dataset", "year"))
tab1$an.ref[which(tab1$exposure=="Linear" & tab1$year=="all" & tab1$hia_crf=="Overall" & 
                    tab1$hia_sum=="Overall" & tab1$method=="Main (sum across WF days)" &
                    tab1$ci.method=="Main (Monte Carlo)" & tab1$estimate == "Main (-3 to same-day)")] <- ref$an.ref[ref$dataset=="Zhang"]

tab1$percentage.change <- round(100*(tab1$an - tab1$an.ref)/tab1$an.ref, digits=1)

tab1 <- tab1[order(tab1$dataset), ]
tab1 <- tab1[order(tab1$exposure), ]
tab1 <- tab1[order(tab1$hia_crf), ]
tab1 <- tab1[order(tab1$hia_sum), ]
tab1 <- tab1[order(tab1$method), ]
tab1 <- tab1[order(tab1$estimate), ]
tab1 <- tab1[order(tab1$ci.method), ]
tab1 <- tab1[order(tab1$year, decreasing = T), ]

tab1$figure <- factor(tab1$figure, 
                      levels = c(
                        "Figure 1", "Figure 2", 
                        "eFigure 1", "eFigure 3", "eFigure 4A", "eFigure 5", "eFigure 6"))
tab1 <- tab1[order(tab1$figure), ]

tab1 <- tab1[, c("figure", "year", "dataset", "exposure", "hia_crf", "hia_sum", 
                 "estimate", "method", "ci.method", "an", "an.ll", "an.ul", "an.ref", "percentage.change")]
names(tab1)[4:13] <- c("exposure.metric", "concentration.response.function", "sum.across", 
                       "meteorologics.adjustment", "baseline.rate.calculation", 
                       "confidence.interval.calculation", "attributable.number", 
                       "an.lower.limit", "an.upper.limit", "an.reference")
write.csv(tab1, file.path(outdir1, "results", "eTabl1.csv"), row.names = FALSE)
######################

## creating etable 2 (or estimates)
tab2 <- numeric()
######################
## efigure 2, subgroup specific ors
foo.sub.wfajrm <- rbind(
  cbind(foo[foo$estimate=="wildfire_ns6tmpt3dptprm" & foo$exposure %in% c("linear", "binary_5", "binary_15", "binary_35"), 
            c("dataset", "exposure", "estimate", "outcome", "est", "ll", "ul", "se")], figure=NA), 
  cbind(foo.sub[foo.sub$estimate=="wildfire_ns6tmpt3dptprm" & foo.sub$exposure=="linear", 
                c("dataset", "exposure", "estimate", "outcome", "est", "ll", "ul", "se")], figure="eFigure 2"))
foo.sub.wfajrm$figure[is.na(foo.sub.wfajrm$figure) & foo.sub.wfajrm$exposure=="linear"] <- "eFigure 2"
foo.sub.wfajrm$subgroup <- gsub("respiratory_", "", foo.sub.wfajrm$outcome)
foo.sub.wfajrm$subgroup <- gsub("respiratory", "all", foo.sub.wfajrm$subgroup)
foo.sub.wfajrm$outcome <- NULL
tab2 <- rbind(tab2, as.data.frame(foo.sub.wfajrm))

## eFigure 4, different meteorological adjustment for binary and linear estimates (HIA and OR)
foo1 <- foo[foo$exposure=="linear",  c("dataset", "exposure", "estimate", "est", "ll", "ul", "se")]
foo1$figure <- "eFigure 4B"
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
                        labels = c("Main (-3 to same-day)", "None", "Same-day"))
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
## also efigure 1, age, race, and overall crf based group-specific hia for wf_days
## also efigure 2, age, race, and overall ors
######################
## Figure 1
bar3 <- bar[bar$exposure!="binary_0" & bar$method=="state_wf_zcta" & bar$year=="all" & 
              bar$estimate=="wildfire_ns6tmpt3dptprm" & bar$hia_crf!="state_period_overall" & bar$ci.method=="mcmc", ]
bar3$exposure <- factor(bar3$exposure, levels = c("binary_5", "binary_15", "binary_35","linear"), 
                        labels = c("Binary 5", "Binary 15", "Binary 35", "Linear"))
bar3$subgroup <- factor(bar3$subgroup, levels = c("all", "age", "race"), 
                        labels = c("Overall", "Age group-specific", "Race and ethnicity-specific"))
png(file.path(outdir1, "figures", "fiugre1_hia_subgroup_state_wf_zcta_ns6tmpt3dptprm_by_crf.png"),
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

## efigure 2, subgroup specific ors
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
png(file.path(outdir1, "figures", "efigure2_or_subgroup_specific_state_wf_zcta_ns6tmpt3dptprm_linear.png"),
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


##  efigure 1, subgroup-specific hias: specific crf vs. overall crf (using subgroup-specific wf-day counts)
bar4 <- bar.sub[bar.sub$exposure=="linear" & bar.sub$year=="all" & 
                  bar.sub$estimate=="wildfire_ns6tmpt3dptprm" & 
                  bar.sub$hia_count=="wf_days" & bar.sub$ci.method=="mcmc", ]
bar4$hia_crf <- gsub("state_period_", "", bar4$hia_crf)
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
png(file.path(outdir1, "figures", "efigure1_hia_subgroup_specific_state_wf_zcta_ns6tmpt3dptprm_by_crf_linear.png"),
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

## Figure 2 and eFigure 3, by year and metrics
######################
for (metric in c("binary_5", "binary_15", "binary_35","linear")) {
  bar7 <- bar[bar$exposure==metric & bar$subgroup=="all"  & bar$year!="all" & 
                bar$estimate=="wildfire_ns6tmpt3dptprm" & bar$method== "state_wf_zcta" &
                bar$ci.method=="mcmc", ]
  
  png(file.path(outdir1, "figures", paste0("hia_all_state_wf_zcta_", metric,"_by_year.png")),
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

## eFigure 4, different meteorological adjustment for binary and linear estimates (HIA and OR)
######################
bar2 <- bar[bar$exposure=="linear" & bar$method=="state_wf_zcta" & bar$year=="all" & 
              bar$subgroup=="all" & bar$ci.method=="mcmc", ]
bar2$estimate <- factor(bar2$estimate, levels = c("wildfire_ns6tmpt3dptprm", "wildfire", "wildfire_ns6tmpt3dptp"), 
                        labels = c("Main (-3 to same-day)", "None", "Same-day"))

p1 <- ggplot(bar2, aes(y=an, x=estimate, ymax=an.ul, ymin=an.ll)) +
  geom_hline(yintercept = 0, col="darkgrey", linewidth=1.2) +
  geom_point(position=dodge, size=2) + geom_errorbar(position=dodge, width=0.2, linewidth=1) +
  facet_grid(.~dataset) + 
  labs(title="", x="Adjustement for meteorological conditions",
       y= "Attributable number (2008-2018)") +
  theme_bw()+
  theme(text = element_text(size=11), plot.title = element_text(hjust = 0.5),
        axis.text.x=element_text(angle=45, hjust=1, vjust=1), legend.position = "none")

foo1 <- foo[foo$exposure=="linear", ]
foo1$estimate <- factor(foo1$estimate, levels = c("wildfire_ns6tmpt3dptprm", "wildfire", "wildfire_ns6tmpt3dptp"), 
                        labels = c("Main (-3 to same-day)", "None", "Same-day"))
p2 <- ggplot(foo1, aes(y=est, x=estimate, ymax=ul, ymin=ll)) +
  geom_hline(yintercept = 1, col="darkgrey", linewidth=1.2) +
  geom_point(position=dodge, size=2) + geom_errorbar(position=dodge, width=0.2, linewidth=1) +
  facet_grid(.~dataset) + 
  labs(title="", x="Adjustement for meteorological conditions",
       y= "Odds Ratio") +
  theme_bw()+
  theme(text = element_text(size=11), plot.title = element_text(hjust = 0.5),
        axis.text.x=element_text(angle=45, hjust=1, vjust=1), legend.position = "none")

png(file.path(outdir1, "figures", "efigure4_linear_state_wf_zcta_by_meteorological_adjustment_hia_or.png"),
    width=6,height=8,units="in", res = 600, bg="white",
    family="sans")
plot_grid(p1, p2, labels="AUTO", nrow = 2)
dev.off()
######################


## eFigure 5, different confidence interval methods for binary and linear estimates
######################
bar8 <- bar[bar$exposure=="linear" & bar$method=="state_wf_zcta" & bar$year=="all" & 
              bar$subgroup=="all" & bar$estimate=="wildfire_ns6tmpt3dptprm", ]
bar8$ci.method <- factor(bar8$ci.method, levels = c("mcmc", "delta", "direct"), 
                         labels = c("Main (Monte Carlo)", "Delta", "Direct"))

png(file.path(outdir1, "figures", "efigure5_linear_hia_all_state_wf_zcta_by_ci_method.png"),
    width=6,height=4,units="in", res = 600, bg="transparent", 
    pointsize=12, family="sans")
print(ggplot(bar8, aes(y=an, x=ci.method, ymax=an.ul, ymin=an.ll)) +
        geom_hline(yintercept = 0, col="darkgrey", linewidth=1.2) +
        geom_point(position=dodge, size=2) + geom_errorbar(position=dodge, width=0.2, linewidth=1) +
        facet_grid(.~dataset) + 
        labs(title="", x="Confidence interval method",
             y= "Attributable number (2008-2018)"
        ) +
        theme_bw()+
        theme(text = element_text(size=11), plot.title = element_text(hjust = 0.5),
              axis.text.x=element_text(angle=45, hjust=1, vjust=1),
              legend.position = "bottom"))
dev.off()
######################

## eFigure 6, different spatial units and baseline counts for linear
######################
bar5 <- bar[bar$exposure=="linear" & bar$year=="all" & bar$subgroup=="all" & 
              bar$estimate=="wildfire_ns6tmpt3dptprm" & bar$method!= "state_all_ct" & bar$ci.method=="mcmc", ]

bar.benmap <- bar5[bar5$exposure=="linear" & bar5$method=="state_all_zcta", ]
bar.benmap$an <- bar.benmap$an.ll <- bar.benmap$an.ul <- NULL
bar.benmap <- merge(bar.benmap, benmap[, .(dataset, est, est.ll, est.ul)], by="dataset", all.x = T)
bar.benmap$method <- "BenMAP (daily)"
names(bar.benmap)[18:20] <- c("an", "an.ll", "an.ul")

bar5 <- rbind(bar5, bar.benmap)

bar5$method <- factor(bar5$method, 
                      levels = c( "state_wf_zcta", "BenMAP (daily)", "state_all_zcta"), 
                      labels = c("Main (sum across WF days)", "BenMAP (daily)", "Common error (sum across all days)"))

png(file.path(outdir1, "figures", "efigure6_hia_all_linear_by_hia_method.png"),
    width=6,height=4,units="in", res = 600, bg="transparent", 
    pointsize=12, family="sans")
print( ggplot(bar5, aes(y=an, x=method, ymax=an.ul, ymin=an.ll)) +
         geom_hline(yintercept = 0, col="darkgrey", linewidth=1.2) +
         geom_point(position=dodge, size=2) + geom_errorbar(position=dodge, width=0.2, linewidth=1) +
         facet_grid(.~dataset) + 
         labs(title="",
              y= "Attributable number (2008-2018)", x= "Baseline case count calculation") +
         theme_bw()+
         theme(text = element_text(size=11), plot.title = element_text(hjust = 0.5),
               axis.text.x=element_text(angle=45, hjust=1, vjust=1),
               legend.position = "bottom", 
               plot.margin = unit(c(5.5, 5.5, 5.5, 20), "points"))
)
dev.off()
######################

