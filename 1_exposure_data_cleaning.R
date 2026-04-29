######################
#### Title: 1_exposure_data_cleaning.R
#### Purpose: transform wildfire exposures from CT to ZCTA
#### written by Chen Chen
######################

library(data.table)
library(readxl)

indir <- "other_data"
outdir <- "cal_wildfire_hia"

## read in the crosswalk file
######################
## The HUD-USPS ZIP Code Crosswalk files between 2012 Q1 and 2022 Q4 use the 2010 Census geographies whereas earlier files (2010 Q1 - 2011 Q4) use the 2000 Census geographies.
crosswalk <- read_excel(file.path(indir, "contours", "HUD_crosswalk", "TRACT_ZIP_032012.xlsx")) ## 8019 cts
crosswalk <- crosswalk[substr(crosswalk$TRACT, 1, 2)=="06", ] ## only keep census tracks within California
cs.cts <- unique(crosswalk$TRACT) ## 8019--8057 in 2010 census
cs.zips <- unique(crosswalk$ZIP)  ## 2385

## population size of each ct
ct.pop <- fread(file.path(indir, "population", "census_2010_ct_pop", "DECENNIALSF12010.P12_2021-12-06T172537", 
                          "DECENNIALSF12010.P12_data_with_overlays_2021-12-06T172529.csv"), 
                skip=2, header=FALSE)[, 1:2]
names(ct.pop) <- c("GEOID", "pop")
ct.pop$GEOID <- gsub("1400000US", "", ct.pop$GEOID)
ct.pop$pop <- gsub("\\(r.*?\\)", "", ct.pop$pop)
ct.pop$pop <- as.numeric(ct.pop$pop) ## 8057 cts
sum(cs.cts %in% ct.pop$GEOID) ## 8019 overlap--same as ones in crosswalk
temp1 <- ct.pop[!ct.pop$GEOID %in% cs.cts] ## 38 zipcodes in census file not in crosswalk
temp1 <- temp1[order(temp1$pop), ] ## 23 with zero population, 15 with population 2 to 7634 (median 709)
crosswalk <- merge(crosswalk, ct.pop, by.x="TRACT", by.y="GEOID", all.x=TRUE)

## comparison with zcta list of california based on 2010 and 2000 census
zctas <- fread(file.path(indir, "contours", "zctas_combo_2010_and_2000_CZ.csv")) ## 1779 zctas
sum(cs.zips %in% zctas$ZCTA5) ## 1759 overlap
temp2 <- crosswalk[!crosswalk$ZIP %in% zctas$ZCTA5,] ## 639 ZCTAs in crosswalk but not in zcta file--2010 census has 1769 zctas.
temp <- zctas[!zctas$ZCTA5 %in% cs.zips] ## 20 zipcodes in census zcta file not in crosswalk
temp <- temp[order(temp$ZPOP), ]
temp <- temp[order(temp$ZCTA5), ]
summary(temp$ZPOP[substr(temp$ZCTA5, 1, 1)!="8"]) ## 5 outside of California, 15 with population 0 to 2206 (median 78).
crosswalk <- crosswalk[crosswalk$ZIP %in% zctas$ZCTA5, ] ## restricted to 1759 ZCTAs

## final crosswalk file, weight equal to the pop of the CT in the zip
crosswalk$weight <- crosswalk$TOT_RATIO * crosswalk$pop
crosswalk <- crosswalk[, c("TRACT", "ZIP", "weight")]
setDT(crosswalk)
######################

## CT 06037137000 not in census data; 06037930401 not in exposure data
## 06037930401 combined with part of another CT to form 06037137000 in 2012. Disregarded these CTs.

## transform the childs exposure files from CT to ZCTA
######################
dt <- fread(file.path(outdir, "data", "childs_daily_final.csv"))[, c(2:4)]
dt$GEOID <- paste0("0", dt$GEOID)
names(dt)[3] <- "exposure"

dt <- merge(crosswalk, dt[, .(GEOID, date, exposure)], by.x="TRACT", 
            by.y = "GEOID", all.x=TRUE, allow.cartesian=TRUE)

foo <- dt[, .N, by=.(ZIP, date)]
temp0 <- dt[, .(weighted.mean(exposure, w = weight, na.rm=TRUE)), by=.(ZIP, date)]
foo <- foo[temp0, on=.(ZIP, date), V1:=V1]
names(foo)[3:4] <- c("N_ct", "childs_smoke")
foo[is.na(foo$date), ] 
foo <- foo[!is.na(foo$date), ] ## disregard CTs 06037137000 and 06037930401, see above
write.csv(foo, file.path(outdir, "data", "childs_daily_zcta.csv"), row.names = FALSE)
######################

## transform the wilkins/cmaq exposure files from CT to ZCTA
######################
dt <- fread(file.path(outdir, "data", "cmaq_daily_final.csv"))[, c(2:4)]
dt$GEOID <- paste0("0", dt$GEOID)
names(dt)[3] <- "exposure"

dt <- merge(crosswalk, dt[, .(GEOID, date, exposure)], by.x="TRACT", 
            by.y = "GEOID", all.x=TRUE, allow.cartesian=TRUE)

foo <- dt[, .N, by=.(ZIP, date)]
temp0 <- dt[, .(weighted.mean(exposure, w = weight, na.rm=TRUE)), by=.(ZIP, date)]
foo <- foo[temp0, on=.(ZIP, date), V1:=V1]
names(foo)[3:4] <- c("N_ct", "cmaq_smoke")
foo[is.na(foo$date), ]
foo <- foo[!is.na(foo$date), ] ## disregard CTs 06037137000 and 06037930401, see above
write.csv(foo, file.path(outdir, "data", "cmaq_daily_zcta.csv"), row.names = FALSE)
######################


## transform the aguilera exposure files from CT to ZCTA
######################
dt <- fread(file.path(outdir, "data", "aguilera_daily_final.csv"))[, c(2:4)]
dt$GEOID <- paste0("0", dt$GEOID)
names(dt)[3] <- "exposure"

dt <- merge(crosswalk, dt[, .(GEOID, date, exposure)], by.x="TRACT", 
            by.y = "GEOID", all.x=TRUE, allow.cartesian=TRUE)

foo <- dt[, .N, by=.(ZIP, date)]
temp0 <- dt[, .(weighted.mean(exposure, w = weight, na.rm=TRUE)), by=.(ZIP, date)]
foo <- foo[temp0, on=.(ZIP, date), V1:=V1]
names(foo)[3:4] <- c("N_ct", "aguilera_smoke")
foo[is.na(foo$date), ]
foo <- foo[!is.na(foo$date), ] ## disregard CTs 06037137000 and 06037930401, see above
write.csv(foo, file.path(outdir, "data", "aguilera_daily_zcta.csv"), row.names = FALSE)
######################


## transform the zhang/emory exposure files from CT to ZCTA
######################
dt <- fread(file.path(outdir, "data", "emory_data_daily_ct.csv"))[, .(GEOID, avg_smoke_pm, date)]
dt$GEOID <- paste0("0", dt$GEOID)
names(dt)[2] <- "exposure"

dt <- merge(crosswalk, dt[, .(GEOID, date, exposure)], by.x="TRACT", 
            by.y = "GEOID", all.x=TRUE, allow.cartesian=TRUE)

foo <- dt[, .N, by=.(ZIP, date)]
temp0 <- dt[, .(weighted.mean(exposure, w = weight, na.rm=TRUE)), by=.(ZIP, date)]
foo <- foo[temp0, on=.(ZIP, date), V1:=V1]
names(foo)[3:4] <- c("N_ct", "emory_smoke")
foo[is.na(foo$date), ]
foo <- foo[!is.na(foo$date), ] ## disregard CTs 06037137000 and 06037930401, see above
write.csv(foo, file.path(outdir, "data", "emory_daily_zcta.csv"), row.names = FALSE)
######################
