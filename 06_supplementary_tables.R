# Supplementary Tables S1-S3 from the summary tables.
suppressMessages({library(data.table); library(jsonlite)})
SRC <- "."; setwd(SRC); P <- "summaries"; O <- "supplementary_tables"; dir.create(O, showWarnings = FALSE)
stopifnot(file.exists("_SUMMARIES_DONE.txt"))
R <- fread(file.path(P, "post_rates_long.csv")); M <- fread(file.path(P, "post_means_long.csv"))
pc <- function(x, n) ifelse(is.na(n) | n == 0, "nc", sprintf("%.1f", 100 * x / n))
MAN <- list(); out <- function(no, d, title, note) { f <- sprintf("S%d.csv", no); fwrite(d, file.path(O, f), bom = TRUE); MAN[[length(MAN) + 1]] <<- list(no = paste0("S", no), file = f, title = title, note = note, rows = nrow(d)); cat(f, nrow(d), "\n") }

DS <- fread("multidb_descriptions.csv"); NN <- M[study == "MDB" & measure == "n_nodes", .(nodes_new = unique(round(mean))), by = db]
DS <- merge(DS, NN, by.x = "code", by.y = "db"); stopifnot(nrow(DS) == 24, DS[code != "TALIS2018", all(nodes == nodes_new)], DS[code == "TALIS2018", nodes_new] == 15)
X <- R[study == "MDB"]; X[, k := as.numeric(k)]
g <- function(d, kk, cc, pm, st) { z <- X[db == d & abs(k - kk) < 1e-9 & cond == cc & perm == pm & what == st]; stopifnot(nrow(z) == 1); z }
rate <- function(d, kk, st) { a <- g(d, kk, "Diff", "naive", st); b <- g(d, kk, "Diff", "strat", st); c0 <- g(d, kk, "Ctrl", "naive", st); sprintf("%s / %s (%s)", pc(a$n_rej, a$n_ok), pc(b$n_rej, b$n_ok), pc(c0$n_rej, c0$n_ok)) }
done <- function(d, kk) { a <- g(d, kk, "Diff", "naive", "maxe"); b <- g(d, kk, "Diff", "strat", "maxe"); c0 <- g(d, kk, "Ctrl", "naive", "maxe"); sprintf("%d / %d (%d) of %d", a$n_ok, b$n_ok, c0$n_ok, a$runs) }
TB <- DS[order(database), .(code, Database = database, Population = population, Unit = unit, Units = units, Variables = nodes_new,
                            `Respondents per unit` = paste0(format(n_per_unit_min, big.mark = ","), "-", format(n_per_unit_max, big.mark = ",")))]
for (i in seq_len(nrow(TB))) { d <- TB$code[i]
  set(TB, i, "Structure test, coverage 0.20", rate(d, 0.2, "maxe")); set(TB, i, "Structure test, coverage 0.10", rate(d, 0.1, "maxe"))
  set(TB, i, "Global strength test, coverage 0.20", rate(d, 0.2, "glob")); set(TB, i, "Global strength test, coverage 0.10", rate(d, 0.1, "glob"))
  set(TB, i, "Completed runs, coverage 0.20", done(d, 0.2)); set(TB, i, "Completed runs, coverage 0.10", done(d, 0.1)) }
EDU <- TB$code %in% c("PISA2015", "PISA2018", "PISA2022", "TIMSS2023G4", "TIMSS2023G8", "PIRLS2021", "TALIS2018")
stopifnot(sum(EDU) == 7, sum(!EDU) == 17)
nt <- paste("The second block of variables was retained for the stated fraction of one half of each unit; units are countries, survey rounds, or disjoint random subsamples of respondents with complete records.",
            "Each rate cell gives unrestricted permutation with unequal coverage / within-pattern permutation with unequal coverage (unrestricted permutation in the matched control), in percent of completed runs with p < .05.",
            "The completion cell gives the corresponding numbers of completed runs and the number attempted; nc = no run completed. The variables of the two blocks are listed with the reproduction scripts.")
out(1, TB[EDU][, code := NULL], "Design-Based Null in the Public Databases of Student and Teacher Questionnaires (Study 1)", nt)
out(2, TB[!EDU][, code := NULL], "Design-Based Null in the Public Databases of Health, Attitude, and Personality Surveys (Study 1)", nt)

Xs <- R[study == "S2v2" & what == "maxe"]; W <- Xs[, .(done = sum(n_ok), runs = sum(runs)), by = .(cond, k, n, p)]; W <- dcast(W, k + n + p ~ cond, value.var = c("done", "runs")); stopifnot(nrow(W) == 18)
out(3, W[order(-as.numeric(k), as.integer(n), as.integer(p)), .(Coverage = sprintf("%.2f", as.numeric(k)), `Observations per sample` = format(as.integer(n), big.mark = ","), Nodes = p, `Completed, unequal coverage` = done_Diff, `Completed, control` = done_Ctrl, `Runs attempted per condition` = runs_Diff)],
    "Completed Runs in the Controlled Simulation by Coverage, Sample Size, and Number of Nodes (Study 2)", "A run is completed when both networks and all 200 pairs of permuted networks could be estimated. Each row pools the two densities and the two variable types (160 runs per condition).")
write_json(MAN, file.path(O, "manifest.json"), auto_unbox = TRUE, pretty = TRUE); cat("supplementary tables done:", length(MAN), "\n")
