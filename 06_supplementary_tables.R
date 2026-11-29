# Supplementary Tables S1-S11 from the summary tables.
suppressMessages({library(data.table); library(jsonlite)})
SRC <- "."; setwd(SRC); P <- "summaries"; O <- "supplementary_tables"; dir.create(O, showWarnings = FALSE)
stopifnot(file.exists("_SUMMARIES_DONE.txt"))
R <- fread(file.path(P, "post_rates_long.csv")); M <- fread(file.path(P, "post_means_long.csv")); V5 <- fread(file.path(P, "post_study5_summary.csv"), encoding = "UTF-8")
pc <- function(x, n) ifelse(is.na(n) | n == 0, "", sprintf("%.1f", 100 * x / n))
MAN <- list(); out <- function(no, d, title, note) { f <- sprintf("S%d.csv", no); fwrite(d, file.path(O, f), bom = TRUE); MAN[[length(MAN) + 1]] <<- list(no = paste0("S", no), file = f, title = title, note = note, rows = nrow(d)); cat(f, nrow(d), "\n") }
CL <- c(Diff = "Unequal coverage", Ctrl = "Matched control")
cell <- function(X, key) { W <- X[, .(v = pc(n_rej, n_ok), ok = n_ok), by = key]; W }

# S1 the 24 public databases
DS <- fread("multidb_descriptions.csv"); NN <- M[study == "MDB" & measure == "n_nodes", .(nodes_new = unique(round(mean))), by = db]
DS <- merge(DS, NN, by.x = "code", by.y = "db"); stopifnot(nrow(DS) == 24)
DS[code == "TALIS2018", masked_block := "Disciplinary climate, personal and social utility value, value and policy influence, collaboration, exchange, teaching practices"]
stopifnot(DS[code != "TALIS2018", all(nodes == nodes_new)], DS[code == "TALIS2018", nodes_new] == 15)
RUNS <- R[study == "MDB" & measure == "p_glob_naive" & cond == "Diff" & abs(as.numeric(k) - 0.1) < 1e-9, .(db, runs)]; DS <- merge(DS, RUNS, by.x = "code", by.y = "db")
out(1, DS[order(database), .(Database = database, Population = population, `First block` = first_block, `Second block (masked)` = masked_block, Unit = unit, Units = units, Variables = nodes_new,
                              `Respondents per unit` = paste0(format(n_per_unit_min, big.mark = ","), "-", format(n_per_unit_max, big.mark = ",")), `Runs per cell at coverage 0.10` = runs)],
    "The 24 Public Databases of the Replication in Study 1", "The second block was retained for a fraction k of one half of each unit. Units are countries, survey rounds, or disjoint random subsamples of respondents with complete records.")

# S2 DHS, individual women as the permutation unit
X <- R[study == "DHS"]; X[, lev := ifelse(grepl("_ind$", perm), "Individual women", "Households")]; X[, sch := ifelse(grepl("^naive", perm), "Unrestricted", "Within-pattern")]
W <- dcast(X, lev + k + sch ~ cond + what, value.var = c("n_rej", "n_ok"))
out(2, W[order(lev, -as.numeric(k), sch), .(`Permutation unit` = lev, Coverage = sprintf("%.2f", as.numeric(k)), Permutation = sch, `Structure, unequal coverage` = pc(n_rej_Diff_maxe, n_ok_Diff_maxe), `Structure, control` = pc(n_rej_Ctrl_maxe, n_ok_Ctrl_maxe),
       `Global strength, unequal coverage` = pc(n_rej_Diff_glob, n_ok_Diff_glob), `Global strength, control` = pc(n_rej_Ctrl_glob, n_ok_Ctrl_glob), `Completed runs` = n_ok_Diff_maxe)],
    "Design-Based Null in the Demographic and Health Surveys by Permutation Unit", "Percent of 400 runs with p < .05 (40 surveys by 10 replications, 200 permutations). Body mass index and hemoglobin were retained for a fraction k of households in one half.")

# S3, S4 the 24 databases, per database
X <- R[study == "MDB"]; X[, k := as.numeric(k)]; ks <- c(0.5, 0.35, 0.2, 0.1, 0.05)
mk <- function(st) { T <- rbindlist(lapply(sort(unique(X$db)), function(d) { r <- list(Database = DS[code == d, database])
    for (kk in ks) { g <- function(cc, pm) { z <- X[db == d & abs(k - kk) < 1e-9 & cond == cc & perm == pm & what == st]; stopifnot(nrow(z) == 1); z }
      a <- g("Diff", "naive"); b <- g("Diff", "strat"); c0 <- g("Ctrl", "naive")
      r[[sprintf("Coverage %.2f", kk)]] <- sprintf("%s / %s (%s)", ifelse(a$n_ok > 0, pc(a$n_rej, a$n_ok), "nc"), ifelse(b$n_ok > 0, pc(b$n_rej, b$n_ok), "nc"), ifelse(c0$n_ok > 0, pc(c0$n_rej, c0$n_ok), "nc"))
      r[[sprintf("Completed at %.2f", kk)]] <- sprintf("%d / %d (%d) of %d", a$n_ok, b$n_ok, c0$n_ok, a$runs) }
    as.data.table(r) })); stopifnot(nrow(T) == 24); T[order(Database)] }
nt <- "Each rate cell gives unrestricted permutation with unequal coverage / within-pattern permutation with unequal coverage (unrestricted permutation in the matched control), in percent of completed runs with p < .05. The completion cell gives the corresponding numbers of completed runs and the number attempted; nc = no run completed."
out(3, mk("maxe"), "Design-Based Null in the 24 Public Databases: Network Structure Invariance Test", nt)
out(4, mk("glob"), "Design-Based Null in the 24 Public Databases: Global Strength Invariance Test", nt)

# S5 share of affected pairs
X <- R[study == "R13"]; SH <- M[study == "R13" & measure == "share_affected", .(m, sh = mean)][, .(sh = round(100 * mean(sh), 1)), by = m]
W <- dcast(X, m + n + k ~ cond + what, value.var = c("n_rej", "n_ok")); W <- merge(W, SH, by = "m")
out(5, W[order(as.integer(n), -as.numeric(k), as.integer(m)), .(`Students per half` = format(as.integer(n), big.mark = ","), Coverage = sprintf("%.2f", as.numeric(k)), `Masked variables` = m, `Affected pairs, %` = sprintf("%.1f", sh),
       `Structure, unequal coverage` = pc(n_rej_Diff_maxe, n_ok_Diff_maxe), `Structure, control` = pc(n_rej_Ctrl_maxe, n_ok_Ctrl_maxe), `Global strength, unequal coverage` = pc(n_rej_Diff_glob, n_ok_Diff_glob), `Global strength, control` = pc(n_rej_Ctrl_glob, n_ok_Ctrl_glob),
       `Completed runs, unequal coverage` = n_ok_Diff_maxe, `Completed runs, control` = n_ok_Ctrl_maxe)],
    "Rejection Rates Under Unrestricted Permutation by the Share of Affected Pairs (Study 2)", "PISA 2012 booklet 2 records; 60 runs attempted per cell. The masked variables were drawn at random in each run. Percent of completed runs with p < .05; empty cells had no completed run.")

# S6 true networks of the controlled simulation
SC <- M[study == "S2v2" & measure == "shrink_c", .(sn = unique(round(mean, 4))), by = .(p, dens)]   # sim_networks.csv is written by sim_networks.R
RR <- fread("sim_networks.csv"); RR <- merge(RR, SC[, .(p = as.integer(p), dens = as.numeric(dens), sn)], by = c("p", "dens")); stopifnot(nrow(RR) == 6, all(abs(RR$shrink_c - RR$sn) < 5e-3))
out(6, RR[order(p, dens), .(Nodes = p, `Edge probability` = sprintf("%.2f", dens), Edges = n_edges, `Smallest partial correlation` = sprintf("%.2f", realized_min), `Largest partial correlation` = sprintf("%.2f", realized_max), `Mean partial correlation` = sprintf("%.2f", realized_mean))],
    "True Networks of the Controlled Simulation (Study 2)", "Absolute values of the nonzero partial correlations after the rescaling that makes each matrix positive definite.")

# S7 completed runs in the controlled simulation
X <- R[study == "S2v2" & what == "maxe"]; W <- X[, .(done = sum(n_ok), runs = sum(runs)), by = .(cond, k, n, p)]; W <- dcast(W, k + n + p ~ cond, value.var = c("done", "runs"))
out(7, W[order(-as.numeric(k), as.integer(n), as.integer(p)), .(Coverage = sprintf("%.2f", as.numeric(k)), `Observations per sample` = format(as.integer(n), big.mark = ","), Nodes = p, `Completed, unequal coverage` = done_Diff, `Completed, control` = done_Ctrl, `Runs attempted per condition` = runs_Diff)],
    "Completed Runs in the Controlled Simulation by Coverage, Sample Size, and Number of Nodes (Study 2)", "A run is completed when both networks and all 200 pairs of permuted networks could be estimated. Each row pools the two densities and the two variable types (160 runs per condition).")

# S8 simulation with a new true network in every replication
X <- R[study == "S2bv2"]; W <- dcast(X, k + n + p + dens ~ cond + what, value.var = c("n_rej", "n_ok")); RG <- fread("s2bv2_realized_ranges.csv")
W[, `:=`(k = as.numeric(k), n = as.integer(n), p = as.integer(p), dens = as.numeric(dens))]; W <- merge(W, RG, by = c("p", "dens", "n", "k")); stopifnot(nrow(W) == 24)
out(8, W[order(-k, n, p, dens), .(Coverage = sprintf("%.2f", k), `Observations per sample` = format(n, big.mark = ","), Nodes = p, `Edge probability` = sprintf("%.2f", dens),
       `Structure, unequal coverage` = pc(n_rej_Diff_maxe, n_ok_Diff_maxe), `Structure, control` = pc(n_rej_Ctrl_maxe, n_ok_Ctrl_maxe), `Global strength, unequal coverage` = pc(n_rej_Diff_glob, n_ok_Diff_glob), `Global strength, control` = pc(n_rej_Ctrl_glob, n_ok_Ctrl_glob),
       `Completed runs, unequal coverage` = n_ok_Diff_maxe, `Completed runs, control` = n_ok_Ctrl_maxe)],
    "Controlled Simulation With a New True Network in Every Replication (Study 2)", "Continuous variables; 20 runs attempted per cell. Percent of completed runs with p < .05 under unrestricted permutation; empty cells had no completed run.")

# S9 real DHS pairs by permutation unit
X <- V5[study == "R3hh"]; X[, part := c(`all` = "All pairs", `tertile_low` = "Lowest tertile of the coverage ratio", `tertile_mid` = "Middle tertile", `tertile_high` = "Highest tertile")[part]]; stopifnot(!anyNA(X$part), nrow(X) == 8)
out(9, X[order(level != "hh"), .(`Permutation unit` = ifelse(level == "hh", "Households", "Individual women"), Pairs = part, N = pairs, `Coverage ratio, median` = sprintf("%.2f", cov_ratio_median),
       `Global strength significant, unrestricted` = glob_naive_sig, `Global strength significant, within-pattern` = glob_strat_sig, `Only unrestricted` = glob_naive_only, `Only within-pattern` = glob_strat_only,
       `Structure significant, unrestricted` = maxe_naive_sig, `Structure significant, within-pattern` = maxe_strat_sig)],
    "Real Pairs of Demographic and Health Surveys by Permutation Unit (Study 5)", "Numbers of pairs with p < .05 among 200 pairs of surveys, 200 permutations.")
write_json(MAN, file.path(O, "manifest.json"), auto_unbox = TRUE, pretty = TRUE); cat("supplementary tables done:", length(MAN), "\n")
