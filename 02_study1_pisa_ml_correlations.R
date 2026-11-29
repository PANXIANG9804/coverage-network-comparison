# Study 1, PISA 2012, coverages 0.20, 0.10 and 0.05 with full-information maximum likelihood correlations. Seeds and data are those of 01_study1_pisa.R.
suppressMessages({library(data.table); library(parallel)})
ROOT <- "."; setwd(ROOT)
SMOKE <- nzchar(Sys.getenv("STUDY1ML_SMOKE"))
RD <- if (SMOKE) "res_study1_ml_smoke" else "res_study1_ml"; dir.create(RD, showWarnings = FALSE)
LOGF <- if (SMOKE) "_smoke_study1ml_log.md" else "log_study1_ml.md"
logm <- function(...) { s <- paste0(format(Sys.time(), "%m-%d %H:%M:%S "), ...); cat(s, "\n"); cat(s, "\n", file = LOGF, append = TRUE) }
B <- if (SMOKE) 20 else 200; REP <- if (SMOKE) 1 else 20; BATCH <- 16; KS <- c(0.1, 0.05, 0.2)
pisa <- fread("pisa_f2_20cnt.csv")
PA <- c("MATHEFF","INSTMOT","INTMAT","PERSEV","OPENPS","FAILMAT","SUBNORM","MATINTFC","MATBEH")
PB <- c("ANXMAT","SCMAT","BELONG","ATSCHL","ATTLNACT","STUDREL"); PV <- c(PA, PB, "ESCS")
CNTS <- sort(unique(pisa$CNT)); if (SMOKE) CNTS <- CNTS[1:2]
mask_cov <- function(X, k, blk) { if (k >= 1) return(X); m <- nrow(X); X[sample(m, round((1 - k) * m)), blk] <- NA; X }
run_job <- function(j) {
  f <- file.path(RD, j$study, paste0(j$id, ".csv")); if (file.exists(f)) return(invisible(NULL))
  set.seed(j$seed)
  X <- as.matrix(pisa[CNT == j$unit, ..PV]); h <- sample(rep(1:2, length.out = nrow(X))); X1 <- X[h == 1, ]; X2 <- X[h == 2, ]
  X1 <- mask_cov(X1, j$k, PB); if (j$cond == "Ctrl") X2 <- mask_cov(X2, j$k, PB)
  a <- nct_test(X1, X2, "naive", B, missing = "fiml"); b <- nct_test(X1, X2, "strat", B, missing = "fiml")
  row <- c(list(study = j$study, id = j$id, unit = j$unit, cond = j$cond, k = j$k, rep = j$rep, n1 = nrow(X1), n2 = nrow(X2), B = B,
                status_naive = a$status, status_strat = b$status),
           setNames(as.list(a$out), paste0(names(a$out), "_naive")), setNames(as.list(b$out), paste0(names(b$out), "_strat")),
           list(msg = gsub("[\r\n]+", " ", paste(a$msg, b$msg))))
  dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE)
  tmp <- paste0(f, ".tmp"); fwrite(as.data.table(row), tmp); file.rename(tmp, f); invisible(NULL)
}
sd1 <- function(...) (sum(utf8ToInt(paste(...))) * 1000) %% 2147480000
JU <- function(study, unit, cond, k, rep) list(study = "S1fiml", unit = unit, cond = cond, k = k, rep = rep,
  id = sprintf("S1fiml_%s_%s_k%s_r%03d", unit, cond, k, rep), seed = sd1("S1", unit, cond, k) + rep)
jobs <- list(); for (k in KS) for (cn in CNTS) for (cond in c("Diff", "Ctrl")) for (r in seq_len(REP)) jobs[[length(jobs) + 1]] <- JU("S1", cn, cond, k, r)
free_gb <- function() { x <- tryCatch(system2("powershell", c("-NoProfile", "-Command", "\"(Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory\""), stdout = TRUE), error = function(e) NA)
  suppressWarnings(as.numeric(tail(x[nzchar(x)], 1))) / 1024^2 }
CAP_SHARED <- as.integer(Sys.getenv("STUDY1ML_CORES_SHARED", "2")); CAP_FULL <- as.integer(Sys.getenv("STUDY1ML_CORES_FULL", "12")); MIN_FREE <- 1.2; PER_GB <- 0.5
want_cores <- function(nc = 0L, fr = NA_real_) { cap <- if (SMOKE) 2L else if (file.exists("_STUDIES_DONE.txt")) CAP_FULL else CAP_SHARED
  if (is.na(fr)) return(as.integer(max(1L, min(cap, if (nc > 0L) nc else 2L))))
  if (fr < MIN_FREE) return(as.integer(max(1L, min(cap, nc - ceiling((MIN_FREE - fr) / PER_GB)))))
  as.integer(max(1L, min(cap, nc + max(0, floor((fr - MIN_FREE - 0.5) / PER_GB))))) }
mk <- function(n) { cl <- makeCluster(n)
  clusterExport(cl, c("PA", "PB", "PV", "B", "RD", "ROOT", "pisa", "mask_cov", "run_job"), envir = globalenv())
  invisible(clusterEvalQ(cl, { suppressMessages(library(data.table)); setwd(ROOT); source("nct_wrapper.R")
    est_default <- function(X, missing = "pairwise") { X <- as.data.frame(X)
      if (identical(missing, "pairwise")) estimateNetwork(X, default = "EBICglasso", verbose = FALSE)
      else estimateNetwork(X, default = "EBICglasso", corMethod = "cor_auto", corArgs = list(detectOrdinal = FALSE), missing = missing, verbose = FALSE) }
    NULL })); cl }
pending <- Filter(function(j) !file.exists(file.path(RD, j$study, paste0(j$id, ".csv"))), jobs)
logm("start S1fiml: total ", length(jobs), ", to run ", length(pending), ",B=", B)
if (length(pending)) { nc <- 0L; cl <- NULL; t0 <- Sys.time()
  for (s in seq(1, length(pending), by = BATCH)) {
    fr <- free_gb()
    if (isTRUE(fr < MIN_FREE) && nc <= 1L) { if (!is.null(cl)) { stopCluster(cl); cl <- NULL; nc <- 0L }
      logm("free memory ", round(fr, 2), " GB, below ", MIN_FREE, " GB, waiting"); repeat { Sys.sleep(60); fr <- free_gb(); if (is.na(fr) || fr >= MIN_FREE + 0.3) break }; logm("resumed") }
    tc <- want_cores(nc, fr)
    if (tc != nc || is.null(cl)) { if (!is.null(cl)) stopCluster(cl); cl <- mk(tc); logm("workers ", nc, " → ", tc, " (free memory ", if (is.na(fr)) "not available" else paste0(round(fr, 2), " GB"), ")"); nc <- tc }
    invisible(parLapplyLB(cl, pending[s:min(s + BATCH - 1, length(pending))], function(j) tryCatch(run_job(j), error = function(e) {
      cat(format(Sys.time(), "%m-%d %H:%M:%S"), j$id, conditionMessage(e), "\n", file = file.path(ROOT, "_study1ml_task_errors.log"), append = TRUE); NULL })))
    done <- min(s + BATCH - 1, length(pending))
    logm("progress ", done, "/", length(pending), ", elapsed ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
  }
  if (!is.null(cl)) stopCluster(cl) }
fs <- list.files(file.path(RD, "S1fiml"), pattern = "\\.csv$", full.names = TRUE)
d <- rbindlist(lapply(fs, fread), fill = TRUE)
rate <- function(p, st) round(mean(p[st == "ok"] < .05), 4)
sm <- d[, .(runs = .N, ok_naive = sum(status_naive == "ok"), ok_strat = sum(status_strat == "ok"),
            fpr_glob_naive = rate(p_glob_naive, status_naive), fpr_maxe_naive = rate(p_maxe_naive, status_naive),
            fpr_glob_strat = rate(p_glob_strat, status_strat), fpr_maxe_strat = rate(p_maxe_strat, status_strat)), by = .(cond, k)][order(cond, -k)]
pre <- if (SMOKE) "smoke_" else ""
fwrite(sm, paste0(pre, "sum_study1ml_S1fiml.csv")); fwrite(d[, .N, by = .(cond, k, status_naive, status_strat)][order(cond, -k)], paste0(pre, "sum_study1ml_S1fiml_status.csv"))
logm("summary:\n", paste(capture.output(print(sm)), collapse = "\n"))
if (length(fs) == length(jobs)) { writeLines(format(Sys.time()), if (SMOKE) "_SMOKE_STUDY1_ML_DONE.txt" else "_STUDY1_ML_DONE.txt"); logm("done") }
