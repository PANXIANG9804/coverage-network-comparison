# example_trend.R: worked example for the Software section.
# One country compared between PISA 2012 (rotated student questionnaire) and PISA 2022, seven indices common to both cycles.
# Steps: two estimateNetwork objects -> coverageRatio() -> NCT() with the default permutation and with permute.within = "missingness".
# Country: of the trend comparisons in Study 5 whose global strength test was significant only under the default permutation,
# the one with the largest coverage ratio (KOR). 1,000 permutations, one run, fixed seed.
suppressMessages({library(data.table); library(bootnet)})
library(NetworkComparisonTest, lib.loc = Sys.getenv("NCT_FORK_LIB", .libPaths()[1]))
setwd("."); CNT_EX <- Sys.getenv("EX_CNT", "KOR"); IT <- as.integer(Sys.getenv("EX_IT", "1000"))
vars <- c("ESCS", "MATHEFF", "ANXMAT", "BELONG", "STUREL", "TEACHSUP", "DISCLIM")
d <- fread("multidb/trend_p12p22.csv", colClasses = list(character = "YEAR"))
d12 <- as.data.frame(d[YEAR == "2012" & CNT == CNT_EX, ..vars]); d22 <- as.data.frame(d[YEAR == "2022" & CNT == CNT_EX, ..vars])

est12 <- estimateNetwork(d12, default = "EBICglasso", verbose = FALSE)
est22 <- estimateNetwork(d22, default = "EBICglasso", verbose = FALSE)
cr <- coverageRatio(est12, est22); print(cr)

set.seed(2026); t0 <- Sys.time()
nct_default <- NCT(est12, est22, it = IT, progressbar = FALSE, verbose = FALSE)
t1 <- Sys.time(); set.seed(2026)
nct_within <- NCT(est12, est22, it = IT, permute.within = "missingness", progressbar = FALSE, verbose = FALSE)
t2 <- Sys.time()

out <- data.table(country = CNT_EX, n_2012 = nrow(d12), n_2022 = nrow(d22), it = IT,
  max_ratio = cr$max.ratio, max_pair = paste(cr$max.pair, collapse = "-"), share_ratio2 = cr$share.ratio2, n_zero = cr$n.zero,
  patterns_2012 = cr$patterns[["group1"]], patterns_2022 = cr$patterns[["group2"]], patterns_common = cr$patterns[["common"]], share_exchangeable = cr$share.exchangeable,
  M_obs = nct_default$nwinv.real, S_obs = nct_default$glstrinv.real, S_2012 = nct_default$glstrinv.sep[1], S_2022 = nct_default$glstrinv.sep[2],
  p_M_default = nct_default$nwinv.pval, p_S_default = nct_default$glstrinv.pval, p_M_within = nct_within$nwinv.pval, p_S_within = nct_within$glstrinv.pval,
  share_exch_nct = nct_within$info$permutation$share.exchangeable, n_strata = nct_within$info$permutation$n.strata, n_strata_both = nct_within$info$permutation$n.strata.both.groups,
  secs_default = round(as.numeric(difftime(t1, t0, units = "secs")), 1), secs_within = round(as.numeric(difftime(t2, t1, units = "secs")), 1))
stopifnot(isTRUE(all.equal(nct_default$nwinv.real, nct_within$nwinv.real)), isTRUE(all.equal(out$share_exchangeable, out$share_exch_nct)))
dir.create("example_out", showWarnings = FALSE); fwrite(out, sprintf("example_out/example_trend_%s.csv", CNT_EX))
fwrite(as.data.table(round(cr$ratio, 3), keep.rownames = "var"), sprintf("example_out/example_trend_%s_ratio.csv", CNT_EX))
print(t(out))
