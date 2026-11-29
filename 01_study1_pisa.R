# Study 1, PISA 2012: design-based null in 20 countries, five coverages, 400 runs per cell, both permutation schemes on the same data.
suppressMessages({library(data.table); library(parallel)})
ROOT <- Sys.getenv("PX_ROOT", "."); setwd(ROOT)
SMOKE <- nzchar(Sys.getenv("STUDY1_SMOKE"))
RD <- if (SMOKE) "res_study1_smoke" else "res_study1"; dir.create(RD, showWarnings = FALSE)
LOGF <- if (SMOKE) "_smoke_study1_log.md" else "log_study1.md"
logm <- function(...) { s <- paste0(format(Sys.time(), "%m-%d %H:%M:%S "), ...); cat(s, "\n"); cat(s, "\n", file = LOGF, append = TRUE) }
NCORE <- as.integer(Sys.getenv("STUDY1_CORES", if (SMOKE) "8" else "9")); B <- if (SMOKE) 100 else 200; REP <- if (SMOKE) 4 else 20; BATCH <- 80
KS <- if (SMOKE) c(0.5, 0.2, 0.1) else c(0.5, 0.35, 0.2, 0.1, 0.05)

pisa <- fread("pisa_f2_20cnt.csv")
PA <- c("MATHEFF","INSTMOT","INTMAT","PERSEV","OPENPS","FAILMAT","SUBNORM","MATINTFC","MATBEH")
PB <- c("ANXMAT","SCMAT","BELONG","ATSCHL","ATTLNACT","STUDREL"); PV <- c(PA, PB, "ESCS")
CNTS <- sort(unique(pisa$CNT)); if (SMOKE) CNTS <- CNTS[1:5]
mask_cov <- function(X, k, blk) { if (k >= 1) return(X); m <- nrow(X); X[sample(m, round((1 - k) * m)), blk] <- NA; X }

run_job <- function(j) {
  f <- file.path(RD, j$study, paste0(j$id, ".csv")); if (file.exists(f)) return(invisible(NULL))
  set.seed(j$seed)
  if (j$study == "S1") {
    X <- as.matrix(pisa[CNT == j$unit, ..PV]); h <- sample(rep(1:2, length.out = nrow(X))); X1 <- X[h == 1, ]; X2 <- X[h == 2, ]
    X1 <- mask_cov(X1, j$k, PB); if (j$cond == "Ctrl") X2 <- mask_cov(X2, j$k, PB)
  }
  a <- nct_test(X1, X2, "naive", B); b <- nct_test(X1, X2, "strat", B)
  row <- c(list(study = j$study, id = j$id, unit = j$unit, cond = j$cond, k = j$k, rep = j$rep, n1 = nrow(X1), n2 = nrow(X2), B = B,
                status_naive = a$status, status_strat = b$status),
           setNames(as.list(a$out), paste0(names(a$out), "_naive")), setNames(as.list(b$out), paste0(names(b$out), "_strat")),
           list(msg = paste(a$msg, b$msg)))
  dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE); fwrite(as.data.table(row), f); invisible(NULL)
}
sd1 <- function(...) (sum(utf8ToInt(paste(...))) * 1000) %% 2147480000
JU <- function(study, unit, cond, k, rep) list(study = study, unit = unit, cond = cond, k = k, rep = rep,
  id = sprintf("%s_%s_%s_k%s_r%03d", study, unit, cond, k, rep), seed = sd1(study, unit, cond, k) + rep)

run_study <- function(study, jobs) {
  pending <- Filter(function(j) !file.exists(file.path(RD, j$study, paste0(j$id, ".csv"))), jobs)
  logm("start ", study, ": total ", length(jobs), ", to run ", length(pending), ", workers ", NCORE, ",B=", B)
  if (length(pending)) {
    cl <- makeCluster(NCORE)
    clusterExport(cl, c("PA", "PB", "PV", "B", "RD", "ROOT", "pisa", "mask_cov", "run_job"), envir = globalenv())
    invisible(clusterEvalQ(cl, { suppressMessages(library(data.table)); setwd(ROOT); source("nct_wrapper.R") }))
    for (s in seq(1, length(pending), by = BATCH)) {
      invisible(parLapplyLB(cl, pending[s:min(s + BATCH - 1, length(pending))], function(j) tryCatch(run_job(j), error = function(e) {
        cat(j$id, conditionMessage(e), "\n", file = file.path(RD, "_errors.txt"), append = TRUE); NULL })))
      logm(study, " progress ", min(s + BATCH - 1, length(pending)), "/", length(pending)) }
    stopCluster(cl)
  }
  R <- rbindlist(lapply(list.files(file.path(RD, study), full.names = TRUE), fread), fill = TRUE)
  rate <- function(p, st) round(mean(p[st == "ok"] < .05), 4)
  S <- R[, .(runs = .N, ok_naive = sum(status_naive == "ok"), ok_strat = sum(status_strat == "ok"),
             fpr_glob_naive = rate(p_glob_naive, status_naive), fpr_maxe_naive = rate(p_maxe_naive, status_naive),
             fpr_glob_strat = rate(p_glob_strat, status_strat), fpr_maxe_strat = rate(p_maxe_strat, status_strat),
             share_exch = round(mean(share_exch_strat, na.rm = TRUE), 3)), by = .(cond, k)][order(cond, -k)]
  fwrite(S, sprintf(if (SMOKE) "smoke_sum_study1_%s.csv" else "sum_study1_%s.csv", study))
  ST <- R[, .N, by = .(cond, k, status_naive, status_strat)][order(cond, -k)]
  fwrite(ST, sprintf(if (SMOKE) "smoke_sum_study1_%s_status.csv" else "sum_study1_%s_status.csv", study))
  logm(study, " summary:\n", paste(capture.output(print(S)), collapse = "\n"), "\nstatus counts:\n", paste(capture.output(print(ST)), collapse = "\n"))
}
cat("# log\n", file = LOGF, append = TRUE)
j <- list(); for (r in seq_len(REP)) for (u in CNTS) for (k in KS) for (cd in c("Diff", "Ctrl")) j[[length(j) + 1]] <- JU("S1", u, cd, k, r)
run_study("S1", j)
writeLines(format(Sys.time()), if (SMOKE) "_SMOKE_STUDY1_DONE.txt" else "_STUDY1_DONE.txt"); logm("all done")
