# prep_samples.R: analysis samples for the Demographic and Health Surveys and PISA 2018.
# DHS: the 40 largest surveys with at least 2,000 complete records, capped at 8,000 records per survey.
# PISA 2018: countries in which every index was observed for more than 5% of students, capped at 8,000 students per country.
# Run in the directory that holds dhs_nodes11.csv and pisa2018_idx.csv; writes prep_dhs.csv and prep_p18.csv there.
suppressMessages(library(data.table))
CAP <- 8000
dhs <- fread("dhs_nodes11.csv")
SVY_SEL <- head(dhs[, .N, by = svy][order(-N)][N >= 2000]$svy, 40)
set.seed(20261001); dhs <- dhs[svy %in% SVY_SEL][, .SD[sample(.N, min(.N, CAP))], by = svy]
p18 <- fread("pisa2018_idx.csv")
P18V <- c("BELONG", "BEINGBULLIED", "EMOSUPS", "COMPETE", "WORKMAST", "GFOFAIL", "EUDMO", "SWBP", "RESILIENCE", "MASTGOAL", "ESCS")
ok18 <- p18[, lapply(.SD, function(z) mean(!is.na(z))), by = CNT, .SDcols = P18V][, CNT[apply(.SD > 0.05, 1, all)], .SDcols = P18V]
set.seed(20261002); p18 <- p18[CNT %in% ok18][, .SD[sample(.N, min(.N, CAP))], by = CNT][, c("CNT", P18V), with = FALSE]
fwrite(dhs, "prep_dhs.csv"); fwrite(p18, "prep_p18.csv")
