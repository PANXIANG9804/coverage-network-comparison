# All other analyses, one result file per run: Demographic and Health Surveys (DHS), edge and centrality tests (D2, D2c, D2f), imputation routes (D3, S4, D3p), power (S3v2),
# zero coverage (D4, Z1, Z1v2), real pairs (R3hh, R3p18, R10, R12), real booklets (EXT), grids of Study 2 (D1, R13), simulation (S2v2, S2bv2), 24 databases (MDB).
# Run all studies in order, or a subset with STUDIES_STUDIES=DHS,D2. Runs that exist are skipped, so the script can be restarted.
suppressMessages({library(data.table); library(parallel); library(jsonlite)})
ROOT <- Sys.getenv("PX_ROOT", "."); setwd(ROOT)
SMOKE <- nzchar(Sys.getenv("STUDIES_SMOKE")); TAG <- Sys.getenv("STUDIES_TAG")
ROUTE <- Sys.getenv("STUDIES_ROUTE", "a"); stopifnot(ROUTE %in% c("a", "b"))
DEFS_ONLY <- nzchar(Sys.getenv("STUDIES_DEFS_ONLY"))
SMOKE_OUT <- if (SMOKE) Sys.getenv("STUDIES_SMOKE_OUT", ".") else "."
RD <- Sys.getenv("STUDIES_RD", if (SMOKE) file.path(SMOKE_OUT, paste0("res_studies_smoke", TAG)) else "res_studies"); if (!DEFS_ONLY) dir.create(RD, showWarnings = FALSE, recursive = TRUE)
LOGF <- if (SMOKE) file.path(SMOKE_OUT, paste0("_smoke", TAG, "_studies", if (ROUTE == "b") "b" else "", "_log.md")) else if (ROUTE == "a") "log_studies.md" else "log_studies_reverse.md"
DONEF <- paste0(if (SMOKE) paste0("_SMOKE", TAG) else "", if (ROUTE == "a") "_STUDIES_DONE.txt" else "_STUDIES_REVERSE_DONE.txt"); if (SMOKE) DONEF <- file.path(SMOKE_OUT, DONEF)
logm <- function(...) { s <- paste0(format(Sys.time(), "%m-%d %H:%M:%S "), ...); cat(s, "\n"); if (!DEFS_ONLY) cat(s, "\n", file = LOGF, append = TRUE) }
B <- if (SMOKE) 20 else 200; BM1 <- if (SMOKE) 20 else 1000; BATCH <- 40
MIN_FREE_GB <- as.numeric(if (ROUTE == "a") Sys.getenv("STUDIES_MIN_FREE_GB", "1.0") else Sys.getenv("STUDIES_REVERSE_MIN_FREE_GB", "1.3"))
CORES_SHARED <- as.integer(Sys.getenv("STUDIES_CORES_SHARED", "1"))
CORES_FULL <- as.integer(if (ROUTE == "a") Sys.getenv("STUDIES_CORES", "6") else Sys.getenv("STUDIES_REVERSE_CORES", "4"))
PER_GB <- 0.45
ALL_STUDIES <- c("DHS", "D2", "D2c", "D3", "S4", "D3p", "S3v2", "D4", "Z1", "Z1v2", "M1", "R3hh", "R3p18", "R10", "R12", "EXT", "D1", "R13", "S2v2", "S2bv2", "D2f", "MDB")
SEED_SUM <- c("DHS", "D2", "D3", "S4", "D3p", "D4", "Z1", "M1", "R3hh", "R3p18", "R10", "R12", "D2f")
STUDIES <- if (nzchar(Sys.getenv("STUDIES_STUDIES"))) strsplit(Sys.getenv("STUDIES_STUDIES"), ",")[[1]] else if (ROUTE == "a") ALL_STUDIES else rev(ALL_STUDIES)
stopifnot(all(STUDIES %in% ALL_STUDIES))

PA <- c("MATHEFF","INSTMOT","INTMAT","PERSEV","OPENPS","FAILMAT","SUBNORM","MATINTFC","MATBEH")
PB <- c("ANXMAT","SCMAT","BELONG","ATSCHL","ATTLNACT","STUDREL"); PV <- c(PA, PB, "ESCS")
DV <- c("AGE","EDU","WLTH","URB","MEDIA","PAR","HH","WORK","ATT","BMI","HB"); DBIO <- c("BMI","HB")
P18V <- c("BELONG","BEINGBULLIED","EMOSUPS","COMPETE","WORKMAST","GFOFAIL","EUDMO","SWBP","RESILIENCE","MASTGOAL","ESCS")
TV <- c("ESCS", "MATHEFF", "ANXMAT", "BELONG", "STUREL", "TEACHSUP", "DISCLIM"); BLK_X <- "MATHEFF"; BLK_YZ <- c("ANXMAT", "BELONG", "STUREL", "TEACHSUP", "DISCLIM")
MDBD <- "multidb"
.cache <- new.env()
getd <- function(key) {
  if (is.null(.cache[[key]])) {
    if (startsWith(key, "MDB_")) rm(list = grep("^MDB_", ls(.cache), value = TRUE), envir = .cache)
    .cache[[key]] <- switch(key,
      pisa = fread("pisa_f2_20cnt.csv"), pisa3 = fread("pisa2012_16nodes.csv"), dhs = fread("prep_dhs.csv"), dreal = fread("dhs_real.csv"),
      p18 = fread("prep_p18.csv"), P15 = fread(file.path(MDBD, "real_p15.csv")), P22 = fread(file.path(MDBD, "real_p22.csv")),
      trend = fread(file.path(MDBD, "trend_p12p22.csv"), colClasses = list(character = "YEAR")),
      fread(file.path(MDBD, paste0(sub("^MDB_", "", key), ".csv")), colClasses = list(character = "unit"))) }
  .cache[[key]] }

mask_cov <- function(X, k, blk) { if (k >= 1) return(X); m <- nrow(X); X[sample(m, round((1 - k) * m)), blk] <- NA; X }      # main_run7c / run9
mask_bio_hh <- function(X, hhid, k) { hh <- unique(hhid); keep <- sample(hh, round(k * length(hh))); X[!(hhid %in% keep), DBIO] <- NA; X }
mask_zero <- function(X, a_cols, b_cols) { m <- nrow(X); a <- sample(m, floor(m / 2)); X[a, b_cols] <- NA; X[setdiff(seq_len(m), a), a_cols] <- NA; X }
mask_rule <- function(X, rule) { e <- X[, "ESCS"]; m <- median(e, na.rm = TRUE)
  drop <- switch(rule, high = which(!(e > m)), low = which(!(e <= m)), none = integer(0)); if (length(drop)) X[drop, PB] <- NA; X }
rotate12 <- function(X) { f <- sample(1:3, nrow(X), replace = TRUE); X[f == 1, BLK_YZ] <- NA; X[f == 2, BLK_X] <- NA; X }
gen_pm <- function(p, dens, lo, hi, seed) { saved <- get(".Random.seed", envir = globalenv()); on.exit(assign(".Random.seed", saved, envir = globalenv())); set.seed(seed)
  Pm <- matrix(0, p, p); e <- which(upper.tri(Pm)); on <- e[runif(length(e)) < dens]
  Pm[on] <- sample(c(-1, 1), length(on), TRUE) * runif(length(on), lo, hi); Pm <- Pm + t(Pm); diag(Pm) <- 1; Pm }
need_c <- function(Pm) max(0, -min(eigen(Pm, symmetric = TRUE, only.values = TRUE)$values)) + 0.05
pm_to_net <- function(Pm, c0) { K <- Pm; diag(K) <- diag(K) + c0; d <- sqrt(diag(K)); K <- K / outer(d, d)
  pc <- -K / outer(sqrt(diag(K)), sqrt(diag(K))); diag(pc) <- 0; list(K = K, Sigma = solve(K), realized = pc, c = c0) }
gen_sigma_pc <- function(p, dens, lo, hi, seed) { Pm <- gen_pm(p, dens, lo, hi, seed); pm_to_net(Pm, need_c(Pm)) }
to_ordinal <- function(X) { cuts <- qnorm(c(0.1, 0.3, 0.6, 0.85)); apply(X, 2, function(z) findInterval(z, cuts) + 1) }
marg_pc <- function(Sig, v) { K <- solve(Sig[v, v]); pc <- -K / outer(sqrt(diag(K)), sqrt(diag(K))); diag(pc) <- 0; pc }
cov_ratio <- function(X1, X2) { a <- crossprod(!is.na(X1)) / nrow(X1); b <- crossprod(!is.na(X2)) / nrow(X2); iu <- upper.tri(a)
  q <- pmax(a[iu], b[iu]) / pmax(pmin(a[iu], b[iu]), 1e-6); c(cov_ratio_max = max(q), cov_ratio_med = median(q)) }
norm_fresh <- function() { if ("norm" %in% loadedNamespaces()) { lp <- getNamespaceInfo("norm", "path"); unloadNamespace("norm"); if ("norm" %in% names(getLoadedDLLs())) library.dynam.unload("norm", lp) }
  suppressMessages(loadNamespace("norm")); invisible(TRUE) }
imp_pergroup <- function(X) { if (!anyNA(X)) return(X); norm_fresh(); s <- norm::prelim.norm(X); th <- norm::em.norm(s, showits = FALSE); norm::rngseed(sample.int(1e6, 1)); norm::imp.norm(s, th, X) }
imp_pooled_em <- function(X1, X2, m = 1) { norm_fresh(); P <- rbind(X1, X2); s <- norm::prelim.norm(P); th <- norm::em.norm(s, showits = FALSE); norm::rngseed(sample.int(1e6, 1))
  lapply(seq_len(m), function(i) { Pi <- norm::imp.norm(s, th, P); list(X1 = Pi[seq_len(nrow(X1)), , drop = FALSE], X2 = Pi[-seq_len(nrow(X1)), , drop = FALSE]) }) }
imp_pooled_da <- function(X1, X2, m = 5, burn = 200, thin = 100) { norm_fresh(); P <- rbind(X1, X2); s <- norm::prelim.norm(P); th <- norm::em.norm(s, showits = FALSE); norm::rngseed(sample.int(1e6, 1))
  th <- norm::da.norm(s, th, steps = burn, showits = FALSE)
  lapply(seq_len(m), function(i) { th <<- norm::da.norm(s, th, steps = thin, showits = FALSE); Pi <- norm::imp.norm(s, th, P)
    list(X1 = Pi[seq_len(nrow(X1)), , drop = FALSE], X2 = Pi[-seq_len(nrow(X1)), , drop = FALSE]) }) }

NS <- list(naive = list(mode = "naive"), strat = list(mode = "strat"))
split_half <- function(X) { h <- sample(rep(1:2, length.out = nrow(X))); list(X[h == 1, , drop = FALSE], X[h == 2, , drop = FALSE]) }
keep2 <- function(X) X[rowSums(!is.na(X)) >= 2, , drop = FALSE]

run_job <- function(j) {
  f <- file.path(RD, j$study, paste0(j$id, ".csv")); if (file.exists(f)) return(invisible(NULL))
  set.seed(j$seed); st <- j$study; res <- list()
  if (st == "DHS") {
    D <- getd("dhs")[svy == j$unit]; hhs <- unique(D$hhid); g <- setNames(sample(rep(1:2, length.out = length(hhs))), hhs)
    D1 <- D[g[as.character(hhid)] == 1]; D2 <- D[g[as.character(hhid)] == 2]
    X1 <- mask_bio_hh(as.matrix(D1[, ..DV]), D1$hhid, j$k); X2 <- as.matrix(D2[, ..DV]); if (j$cond == "Ctrl") X2 <- mask_bio_hh(X2, D2$hhid, j$k)
    cl <- c(paste0("a", D1$hhid), paste0("b", D2$hhid))
    res <- nct_many(X1, X2, list(naive_hh = list(mode = "naive", clusters = cl), strat_hh = list(mode = "strat", clusters = cl),
                                 naive_ind = list(mode = "naive"), strat_ind = list(mode = "strat")), B)
    res <- c(res, list(hh1 = length(unique(D1$hhid)), hh2 = length(unique(D2$hhid))))
  } else if (st %in% c("D2", "D2c", "D2f", "D3", "S4", "D3p", "D4", "Z1", "M1")) {
    X <- as.matrix(getd("pisa")[CNT == j$unit, ..PV]); hv <- split_half(X); X1 <- hv[[1]]; X2 <- hv[[2]]
    if (st == "D2") {
      X1 <- mask_cov(X1, j$k, PB); if (j$cond == "Ctrl") X2 <- mask_cov(X2, j$k, PB)
      res <- nct_many(X1, X2, NS[j$method], B, block = PV %in% PB)
    } else if (st == "D2f") {
      X1 <- mask_cov(X1, j$k, PB); if (j$cond == "Ctrl") X2 <- mask_cov(X2, j$k, PB)
      res <- nct_many(X1, X2, NS[j$method], B, block = PV %in% PB, missing = "fiml")
    } else if (st == "D2c") {
      X1 <- mask_cov(X1, j$k, PB); if (j$cond == "Ctrl") X2 <- mask_cov(X2, j$k, PB)
      a <- nct_edgecen(X1, X2, "naive", B, PB); b <- nct_edgecen(X1, X2, "strat", B, PB)
      res <- c(list(status_naive = a$status, status_strat = b$status), setNames(as.list(a$out), paste0(names(a$out), "_naive")), setNames(as.list(b$out), paste0(names(b$out), "_strat")),
               list(msg = gsub("[\r\n]+", " ", paste(a$msg, b$msg))))
    } else if (st == "D3") {
      X1 <- mask_cov(X1, j$k, PB); if (j$cond == "Ctrl") X2 <- mask_cov(X2, j$k, PB)
      if (j$method == "cc") { X1 <- X1[complete.cases(X1), , drop = FALSE]; X2 <- X2[complete.cases(X2), , drop = FALSE] }
      if (j$method == "pergroup") { X1 <- imp_pergroup(X1); X2 <- imp_pergroup(X2) }
      if (j$method == "pooled") { im <- imp_pooled_em(X1, X2, 1)[[1]]; X1 <- im$X1; X2 <- im$X2 }
      res <- nct_many(X1, X2, NS["naive"], B)
    } else if (st %in% c("S4", "D3p")) {
      X1 <- mask_cov(X1, j$k, PB); if (j$cond == "Ctrl") X2 <- mask_cov(X2, j$k, PB)
      ims <- if (st == "S4") imp_pooled_em(X1, X2, 5) else imp_pooled_da(X1, X2, 5)
      rs <- lapply(ims, function(im) nct_test(im$X1, im$X2, "naive", B))
      pg <- vapply(rs, function(a) a$out[["p_glob"]], numeric(1)); pm <- vapply(rs, function(a) a$out[["p_maxe"]], numeric(1))
      res <- list(status_mi = paste(unique(vapply(rs, `[[`, "", "status")), collapse = "+"), p_glob_medmi = median(pg), p_maxe_medmi = median(pm),
                  all5_glob = as.numeric(all(pg < .05)), all5_maxe = as.numeric(all(pm < .05)), msg = "")
    } else if (st == "D4") {
      X1 <- keep2(mask_zero(X1, PA, PB)); if (j$cond == "Ctrl") X2 <- keep2(mask_zero(X2, PA, PB))
      res <- nct_many(X1, X2, NS, B)
    } else if (st == "Z1") {
      X1 <- keep2(mask_zero(X1, PA, PB)); if (j$cond == "Ctrl") X2 <- keep2(mask_zero(X2, PA, PB))
      res <- block_compare(X1, X2)
    } else if (st == "M1") {
      X1 <- mask_rule(X1, "high"); X2 <- mask_rule(X2, switch(j$cond, Diff = "none", Ctrl_same = "high", Diff_opp = "low"))
      P <- rbind(X1, X2); q <- cut(P[, "ESCS"], quantile(P[, "ESCS"], c(0, .25, .5, .75, 1), na.rm = TRUE), include.lowest = TRUE, labels = FALSE)
      res <- nct_many(X1, X2, list(naive = list(mode = "naive"), strat = list(mode = "strat"), strat2 = list(mode = "strat", strata = q)), BM1)
    }
  } else if (st == "S3v2") {
    Pm1 <- gen_pm(16, 0.15, 0.15, 0.35, j$netseed); Pm1[1, 10] <- Pm1[10, 1] <- 0.20
    Pm2 <- Pm1; Pm2[1, 10] <- Pm2[10, 1] <- 0.20 + j$delta
    c0 <- max(need_c(Pm1), need_c(Pm2)); N1 <- pm_to_net(Pm1, c0); N2 <- pm_to_net(Pm2, c0); stopifnot(sum(abs(N1$realized - N2$realized) > 1e-12) == 2)
    X1 <- MASS::mvrnorm(1500, rep(0, 16), N1$Sigma); X2 <- MASS::mvrnorm(1500, rep(0, 16), N2$Sigma); colnames(X1) <- colnames(X2) <- paste0("V", 1:16)
    blk <- paste0("V", 9:16)
    if (j$method == "naive_complete") res <- nct_many(X1, X2, NS["naive"], B) else {
      X1 <- mask_cov(X1, 0.2, blk)
      if (j$method == "strat") res <- nct_many(X1, X2, NS["strat"], B) else { im <- imp_pooled_em(X1, X2, 1)[[1]]; res <- nct_many(im$X1, im$X2, NS["naive"], B) } }
    res <- c(res, list(realized_delta = abs(N2$realized[1, 10]) - abs(N1$realized[1, 10]), shrink_c = c0))
  } else if (st == "Z1v2") {
    A <- 1:9; Bk <- 10:15; BLK_A <- c(A, 16); BLK_B <- c(Bk, 16)
    Pm1 <- gen_pm(16, 0.15, 0.15, 0.35, j$netseed); edge <- switch(j$plant, none = c(1, 2), within = c(1, 2), cross = c(1, 10))
    Pm1[edge[1], edge[2]] <- Pm1[edge[2], edge[1]] <- 0.20; Pm2 <- Pm1
    if (j$plant != "none") Pm2[edge[1], edge[2]] <- Pm2[edge[2], edge[1]] <- 0.40
    c0 <- max(need_c(Pm1), need_c(Pm2)); N1n <- pm_to_net(Pm1, c0); N2n <- pm_to_net(Pm2, c0)
    stopifnot(sum(abs(N1n$realized - N2n$realized) > 1e-12) == if (j$plant == "none") 0 else 2)
    X1 <- MASS::mvrnorm(1300, rep(0, 16), N1n$Sigma); X2 <- MASS::mvrnorm(1300, rep(0, 16), N2n$Sigma); colnames(X1) <- colnames(X2) <- paste0("V", 1:16)
    X1 <- mask_zero(X1, A, Bk); if (j$cond == "Ctrl") X2 <- mask_zero(X2, A, Bk)
    res <- if (j$test == "block") block_compare(X1, X2, list(BLK_A, BLK_B)) else nct_many(X1, X2, NS["naive"], B)
    res <- c(res, list(realized_delta = abs(N2n$realized[edge[1], edge[2]]) - abs(N1n$realized[edge[1], edge[2]]),
                       marg_change_A = max(abs(marg_pc(N1n$Sigma, BLK_A) - marg_pc(N2n$Sigma, BLK_A))),
                       marg_change_B = max(abs(marg_pc(N1n$Sigma, BLK_B) - marg_pc(N2n$Sigma, BLK_B)))))
  } else if (st == "R3hh") {
    D <- getd("dreal"); D1 <- D[svy == j$u1]; D2 <- D[svy == j$u2]; X1 <- as.matrix(D1[, ..DV]); X2 <- as.matrix(D2[, ..DV])
    k1 <- rowSums(!is.na(X1)) >= 2; k2 <- rowSums(!is.na(X2)) >= 2; X1 <- X1[k1, , drop = FALSE]; X2 <- X2[k2, , drop = FALSE]
    cl <- c(paste0("a", D1$hhid[k1]), paste0("b", D2$hhid[k2]))
    res <- nct_many(X1, X2, list(naive_hh = list(mode = "naive", clusters = cl), strat_hh = list(mode = "strat", clusters = cl),
                                 naive_ind = list(mode = "naive"), strat_ind = list(mode = "strat")), B)
    cv <- function(X) mean(!is.na(X[, "BMI"]) & !is.na(X[, "HB"]))
    res <- c(res, list(cov1 = cv(X1), cov2 = cv(X2), covratio = max(cv(X1), cv(X2)) / min(cv(X1), cv(X2))))
  } else if (st %in% c("R3p18", "R10")) {
    D <- getd(if (st == "R3p18") "p18" else j$round); V <- if (st == "R3p18") P18V else setdiff(names(D), "CNT")
    X1 <- keep2(as.matrix(D[CNT == j$u1, ..V])); X2 <- keep2(as.matrix(D[CNT == j$u2, ..V]))
    res <- c(nct_many(X1, X2, NS, B), as.list(cov_ratio(X1, X2)))
  } else if (st == "R12") {
    D <- getd("trend")
    if (j$type == "N") { X <- as.matrix(D[YEAR == "2022" & CNT == j$c1, ..TV]); hv <- split_half(X)
      X1 <- rotate12(hv[[1]]); X2 <- hv[[2]]; if (j$cond == "Ctrl") X2 <- rotate12(X2)
    } else { X1 <- as.matrix(D[YEAR == j$y1 & CNT == j$c1, ..TV]); X2 <- as.matrix(D[YEAR == j$y2 & CNT == j$c2, ..TV]) }
    res <- c(nct_many(X1, X2, NS, B), as.list(cov_ratio(X1, X2)))
  } else if (st == "EXT") {
    d <- getd("pisa3")[CNT == j$unit]; V <- setdiff(names(d), c("CNT", "QuestID")); X <- as.matrix(d[, ..V]); q <- d$QuestID
    h <- sample(rep(1:2, length.out = nrow(X)))
    i1 <- if (j$cond == "C2") which(h == 1 & q == 2) else which(h == 1); i2 <- if (j$cond == "C0") which(h == 2) else which(h == 2 & q == 2)
    X1 <- X[i1, , drop = FALSE]; X2 <- X[i2, , drop = FALSE]
    if (j$cond %in% c("C1", "C2")) X2 <- X2[complete.cases(X2), , drop = FALSE]; if (j$cond == "C2") X1 <- X1[complete.cases(X1), , drop = FALSE]
    res <- c(nct_many(keep2(X1), keep2(X2), NS, B), as.list(cov_ratio(X1, X2)))
  } else if (st == "D1") {
    X <- as.matrix(getd("pisa")[CNT == j$unit, ..PV]); X <- X[sample(nrow(X), 2 * j$n), , drop = FALSE]; hv <- split_half(X)
    X1 <- mask_cov(hv[[1]], j$k, PB); X2 <- hv[[2]]; if (j$cond == "Ctrl") X2 <- mask_cov(X2, j$k, PB)
    res <- nct_many(X1, X2, NS["naive"], B)
  } else if (st == "R13") {
    X <- as.matrix(getd("pisa")[CNT == j$unit, ..PV]); X <- X[sample(nrow(X), 2 * j$n), , drop = FALSE]
    blk <- sample(PV, j$m); X1 <- mask_cov(X[1:j$n, , drop = FALSE], j$k, blk); X2 <- X[(j$n + 1):(2 * j$n), , drop = FALSE]
    if (j$cond == "Ctrl") X2 <- mask_cov(X2, j$k, blk)
    res <- c(nct_many(X1, X2, NS["naive"], B), list(share_affected = (choose(16, 2) - choose(16 - j$m, 2)) / choose(16, 2)))
  } else if (st %in% c("S2v2", "S2bv2")) {
    Sg <- gen_sigma_pc(j$p, j$dens, 0.15, 0.35, j$netseed)
    X <- MASS::mvrnorm(2 * j$n, rep(0, j$p), Sg$Sigma); if (j$type == "ord") X <- to_ordinal(X); colnames(X) <- paste0("V", seq_len(j$p))
    blk <- colnames(X)[(j$p %/% 2 + 1):j$p]; X1 <- X[seq_len(j$n), ]; X2 <- X[-seq_len(j$n), ]
    X1 <- mask_cov(X1, j$k, blk); if (j$cond == "Ctrl") X2 <- mask_cov(X2, j$k, blk)
    res <- c(nct_many(X1, X2, NS["naive"], B), list(shrink_c = Sg$c))
  } else if (st == "MDB") {
    sp <- SPEC[[j$db]]; nodes <- c(sp$A, sp$B); D <- getd(paste0("MDB_", j$db)); X <- as.matrix(D[unit == j$unit, ..nodes]); storage.mode(X) <- "double"
    m <- min(nrow(X), 4000); X <- X[sample(nrow(X), m), , drop = FALSE]; h <- rep(1:2, length.out = m)
    X1 <- X[h == 1, , drop = FALSE]; X2 <- X[h == 2, , drop = FALSE]
    X1 <- mask_cov(X1, j$k, sp$B); if (j$cond == "Ctrl") X2 <- mask_cov(X2, j$k, sp$B)
    res <- c(nct_many(X1, X2, NS, B), list(n_nodes = length(nodes)))
  }
  meta <- j[setdiff(names(j), c("seed", "netseed"))]
  dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE)
  tmp <- paste0(f, ".", Sys.getpid(), ".tmp"); fwrite(as.data.table(c(meta, res)), tmp)
  if (file.exists(f) || !file.rename(tmp, f)) unlink(tmp); invisible(NULL)
}

EC_OUT <- c("p_glob", "p_maxe", "share_exch", "share_edge_unc", "share_edge_unc_cross", "share_edge_unc_inblk", "share_edge_unc_out",
            "share_cen_unc_str_blk", "share_cen_unc_str_oth", "share_cen_unc_ei_blk", "share_cen_unc_ei_oth")
nct_edgecen <- function(X1, X2, mode = c("naive", "strat"), B = 200, blockvars) {
  mode <- match.arg(mode); out <- setNames(rep(NA_real_, length(EC_OUT)), EC_OUT)
  e <- tryCatch(suppressWarnings(suppressMessages(list(est_default(X1), est_default(X2)))), error = function(e) conditionMessage(e))
  if (is.character(e)) return(list(out = out, status = paste0("est_", .classify(e)), msg = e))
  r <- tryCatch(suppressWarnings(suppressMessages(NetworkComparisonTest::NCT(e[[1]], e[[2]], it = B, progressbar = FALSE, verbose = FALSE,
         permute.within = if (mode == "strat") "missingness" else "none", test.edges = TRUE, edges = "all", p.adjust.methods = "none",
         test.centrality = TRUE, centrality = c("strength", "expectedInfluence"), nodes = "all"))), error = function(e) conditionMessage(e))
  if (is.character(r)) return(list(out = out, status = paste0("perm_", .classify(r)), msg = r))
  p <- ncol(X1); nb <- sum(colnames(X1) %in% blockvars)
  ep <- r$einv.pvals; pe <- as.numeric(ep[["p-value"]]); i1 <- as.character(ep$Var1) %in% blockvars; i2 <- as.character(ep$Var2) %in% blockvars
  cross <- xor(i1, i2); inblk <- i1 & i2; outb <- !i1 & !i2
  stopifnot(length(pe) == p * (p - 1) / 2, all(is.finite(pe)), sum(cross) == nb * (p - nb), sum(inblk) == nb * (nb - 1) / 2, sum(outb) == (p - nb) * (p - nb - 1) / 2)
  cp <- r$diffcen.pval; inb <- rownames(cp) %in% blockvars
  stopifnot(identical(colnames(cp), c("strength", "expectedInfluence")), nrow(cp) == p, sum(inb) == nb, all(is.finite(cp)))
  out[] <- c(r$glstrinv.pval, r$nwinv.pval, if (is.null(r$info$permutation)) 1 else r$info$permutation$share.exchangeable,
             mean(pe < .05), mean(pe[cross] < .05), mean(pe[inblk] < .05), mean(pe[outb] < .05),
             mean(cp[inb, "strength"] < .05), mean(cp[!inb, "strength"] < .05), mean(cp[inb, "expectedInfluence"] < .05), mean(cp[!inb, "expectedInfluence"] < .05))
  list(out = out, status = "ok", msg = "")
}

block_compare <- function(X1, X2, blocks = NULL) {
  if (is.null(blocks)) { pats <- unique(apply(!is.na(X1), 1, function(z) paste(which(z), collapse = ",")))
    blocks <- lapply(pats, function(s) as.integer(strsplit(s, ",")[[1]])); blocks <- blocks[lengths(blocks) >= 3] }
  rs <- lapply(blocks, function(v) { Y1 <- X1[complete.cases(X1[, v]), v, drop = FALSE]; Y2 <- X2[complete.cases(X2[, v]), v, drop = FALSE]
    if (nrow(Y1) < 50 || nrow(Y2) < 50) return(NULL); nct_test(Y1, Y2, "naive", B) })
  rs <- Filter(Negate(is.null), rs); nb <- length(rs); stv <- vapply(rs, `[[`, "", "status")
  pg <- vapply(rs, function(a) a$out[["p_glob"]], numeric(1)); pm <- vapply(rs, function(a) a$out[["p_maxe"]], numeric(1))
  list(status_block = if (nb && all(stv == "ok")) "ok" else paste(c("blocks", unique(stv)), collapse = "+"), n_blocks = nb,
       p_glob_block = if (nb) min(1, nb * min(pg)) else NA_real_, p_maxe_block = if (nb) min(1, nb * min(pm)) else NA_real_, msg = "")
}

sd1 <- function(...) (sum(utf8ToInt(paste(...))) * 7919 + nchar(paste(...)) * 104729) %% 2147480000
sd2 <- function(s) { h <- 7; for (cp in utf8ToInt(s)) h <- (h * 131 + cp) %% 2147483629; h }
check_seeds <- function(study, J) { if (!length(J)) return(invisible(TRUE))
  sv <- vapply(J, function(j) as.numeric(j$seed), numeric(1)); stopifnot(all(is.finite(sv)), all(sv >= 0), all(sv <= .Machine$integer.max), all(sv == floor(sv)))
  key <- vapply(J, function(j) { d <- j[setdiff(names(j), c("id", "rep", "seed", "netseed", "study"))]
    paste(j$seed, paste(names(d), vapply(d, as.character, ""), sep = "=", collapse = ";")) }, "")
  if (anyDuplicated(key)) stop("study ", study, ": ", sum(duplicated(key)), " tasks share a seed with another task of the same cell")
  if (!(study %in% SEED_SUM) && anyDuplicated(sv)) stop("study ", study, ": seeds are not unique within the study")
  invisible(TRUE) }
mkid <- function(...) gsub("[^A-Za-z0-9._-]", "", paste(..., sep = "_"))
CNTS <- sort(unique(fread("pisa_f2_20cnt.csv", select = "CNT")$CNT))
if (SMOKE) CNTS <- CNTS[1:2]
REP10 <- if (SMOKE) 1 else 10
build_jobs <- function(study) {
  J <- list(); add <- function(...) { j <- list(study = study, ...); j$id <- do.call(mkid, unname(j[setdiff(names(j), c("study", "seed", "netseed", "u1", "u2", "y1", "y2"))]))
    if (is.null(j$seed)) j$seed <- sd1(study, j$id); J[[length(J) + 1]] <<- j }
  if (study == "DHS") { d0 <- fread("prep_dhs.csv", select = "svy"); SV <- d0[, .N, by = svy][order(-N)]$svy; if (SMOKE) SV <- SV[1:2]
    stopifnot(SMOKE || length(SV) == 40)
    for (r in seq_len(REP10)) for (u in SV) for (k in c(0.1, 0.2)) for (cd in c("Diff", "Ctrl")) add(unit = u, cond = cd, k = k, rep = r) }
  if (study == "D2") for (r in seq_len(REP10)) for (u in CNTS) for (k in c(0.2, 0.1)) for (cd in c("Diff", "Ctrl")) for (m in c("naive", "strat")) add(unit = u, cond = cd, k = k, method = m, rep = r)
  if (study == "D2c") for (r in seq_len(REP10)) for (u in CNTS) for (cd in c("Diff", "Ctrl")) add(unit = u, cond = cd, k = 0.2, rep = r)
  if (study == "D2f") { for (r in seq_len(REP10)) for (u in CNTS) for (cd in c("Diff", "Ctrl")) for (m in c("naive", "strat")) add(unit = u, cond = cd, k = 0.1, method = m, rep = r)
    J <- lapply(J, function(j) { j$seed <- sd1("D2", j$id); j }) }
  if (study == "D3") for (r in seq_len(REP10)) for (u in CNTS) for (cd in c("Diff", "Ctrl")) for (m in c("pergroup", "pooled", "cc")) add(unit = u, cond = cd, k = 0.2, method = m, rep = r)
  if (study %in% c("S4", "D3p")) for (r in seq_len(REP10)) for (u in CNTS) for (cd in c("Diff", "Ctrl")) add(unit = u, cond = cd, k = 0.2, rep = r)
  if (study == "S3v2") for (r in seq_len(if (SMOKE) 2 else 200)) for (m in c("naive_complete", "strat", "pooled_nct")) for (d in c(0.1, 0.2, 0.3, 0.4)) add(method = m, delta = d, rep = r, netseed = 7300 + r)
  if (study == "D4") for (r in seq_len(REP10)) for (u in CNTS) for (cd in c("Diff", "Ctrl")) add(unit = u, cond = cd, rep = r)
  if (study == "Z1") for (r in seq_len(REP10)) for (u in CNTS) for (cd in c("Diff", "Ctrl")) add(unit = u, cond = cd, rep = r)
  if (study == "Z1v2") for (r in seq_len(if (SMOKE) 2 else 200)) {
    for (cd in c("Diff", "Ctrl")) add(cond = cd, plant = "none", test = "block", rep = r, netseed = 8300 + r)
    add(cond = "Diff", plant = "none", test = "naive", rep = r, netseed = 8300 + r)
    for (pl in c("within", "cross")) for (tt in c("block", "naive")) add(cond = "Diff", plant = pl, test = tt, rep = r, netseed = 8300 + r) }
  if (study == "M1") for (r in seq_len(if (SMOKE) 1 else 5)) for (u in CNTS) for (cd in c("Diff", "Ctrl_same", "Diff_opp")) add(unit = u, cond = cd, rep = r)
  if (study %in% c("R3hh", "R3p18")) { R3 <- fread("pairs/real_pairs.csv")[data == if (study == "R3hh") "DHS" else "PISA2018"]; if (SMOKE) R3 <- R3[1:2]
    stopifnot(SMOKE || nrow(R3) == if (study == "R3hh") 200 else 300)
    for (i in seq_len(nrow(R3))) { u <- strsplit(R3$unit[i], "-")[[1]]; stopifnot(length(u) == 2); add(unit = R3$unit[i], u1 = u[1], u2 = u[2]) } }
  if (study == "R10") for (rr in c("P15", "P22")) { ff <- readLines(file.path("pairs", paste0("pisa_", rr, ".txt"))); if (SMOKE) ff <- ff[1]
    stopifnot(SMOKE || length(ff) == 300)
    for (x in ff) { u <- strsplit(x, "-")[[1]]; stopifnot(length(u) == 2); add(round = rr, unit = x, u1 = u[1], u2 = u[2]) } }
  if (study == "R12") for (tp in c("T", "C12", "C22", "N")) { ff <- readLines(file.path("pairs", paste0("trend_", tp, ".txt"))); if (SMOKE) ff <- ff[1]
    stopifnot(SMOKE || length(ff) == c(T = 50, C12 = 150, C22 = 150, N = 1000)[[tp]])
    for (x in ff) {
      if (tp == "T") add(type = tp, unit = x, c1 = sub("_12v22$", "", x), c2 = sub("_12v22$", "", x), y1 = "2012", y2 = "2022", cond = "Real")
      else if (tp == "N") { z <- strsplit(x, "_")[[1]]; add(type = tp, unit = x, c1 = z[1], c2 = z[1], y1 = "2022", y2 = "2022", cond = z[2]) }
      else { u <- strsplit(x, "-")[[1]]; yy <- if (tp == "C12") "2012" else "2022"; add(type = tp, unit = x, c1 = u[1], c2 = u[2], y1 = yy, y2 = yy, cond = "Real") } } }
  if (study == "EXT") { CE <- strsplit(readLines("countries_ext.txt"), ",")[[1]]; if (SMOKE) CE <- CE[1:2]
    for (r in seq_len(if (SMOKE) 1 else 20)) for (u in CE) for (cd in c("C0", "C1", "C2")) add(unit = u, cond = cd, rep = r) }
  if (study == "D1") { CN <- fread("pisa_f2_20cnt.csv", select = "CNT")[, .N, by = CNT]
    for (r in seq_len(if (SMOKE) 1 else 100)) for (n in c(250, 500, 1000, 2000)) { el <- CN[N >= 2 * n]$CNT
      for (k in c(0.6, 0.45, 0.35, 0.28, 0.2)) for (cd in c("Diff", "Ctrl")) add(unit = el[(r - 1) %% length(el) + 1], cond = cd, k = k, n = n, rep = r) } }
  if (study == "R13") { CN <- fread("pisa_f2_20cnt.csv", select = "CNT")[, .N, by = CNT]
    for (r in seq_len(if (SMOKE) 1 else 60)) for (m in c(1, 2, 4, 8)) for (k in c(0.33, 0.2, 0.1)) for (n in c(500, 1000)) for (cd in c("Diff", "Ctrl")) {
      C <- sort(CN[N >= 2 * n]$CNT); add(unit = C[(r - 1) %% length(C) + 1], m = m, k = k, n = n, cond = cd, rep = r) } }
  if (study == "S2v2") for (r in seq_len(if (SMOKE) 1 else 40)) for (p in c(10, 20, 30)) for (dn in c(0.15, 0.40)) for (n in c(300, 1000)) for (k in c(0.5, 0.2, 0.1)) for (tp in c("cont", "ord")) for (cd in c("Diff", "Ctrl"))
    add(cond = cd, k = k, p = p, dens = dn, n = n, type = tp, rep = r, netseed = 7000 + p * 10 + round(dn * 100))
  if (study == "S2bv2") for (r in seq_len(if (SMOKE) 1 else 20)) for (p in c(10, 20)) for (dn in c(0.15, 0.40)) for (n in c(300, 1000)) for (k in c(0.5, 0.2, 0.1)) for (cd in c("Diff", "Ctrl"))
    add(cond = cd, k = k, p = p, dens = dn, n = n, type = "cont", rep = r, netseed = (sum(utf8ToInt(paste("S2bv2", p, dn, n, k))) * 100 + r) %% 2147480000)
  if (study == "MDB") { for (db in names(SPEC)) { us <- SPEC[[db]]$units; if (SMOKE) us <- us[1]; R <- if (SMOKE) 1 else max(10, ceiling(120 / length(us)))
      for (r in seq_len(R)) for (u in us) for (cd in c("Diff", "Ctrl")) {
        for (k in c(0.5, 0.2, 0.1)) add(db = db, unit = u, cond = cd, k = k, rep = r)
        if (r <= (if (R > 10) R else if (SMOKE) 1 else 5)) for (k in c(0.35, 0.05)) add(db = db, unit = u, cond = cd, k = k, rep = r) } }
    J <- J[order(vapply(J, function(j) j$rep, numeric(1)))] }
  if (length(J) && !(study %in% SEED_SUM)) {
    sv <- vapply(J, function(j) sd2(paste(study, j$id)), numeric(1)); a <- 0L
    while (anyDuplicated(sv)) { a <- a + 1L; d <- which(duplicated(sv)); sv[d] <- vapply(J[d], function(j) sd2(paste(study, j$id, "#", a)), numeric(1)) }
    for (i in seq_along(J)) J[[i]]$seed <- sv[i] }
  check_seeds(study, J)
  if (SMOKE && length(J) > 24) J <- J[unique(round(seq(1, length(J), length.out = 24)))]
  J
}
SPEC <- if ("MDB" %in% STUDIES) { dbs <- sub("^spec_(.*)\\.json$", "\\1", list.files(MDBD, "^spec_.*\\.json$")); setNames(lapply(dbs, function(db) fromJSON(file.path(MDBD, paste0("spec_", db, ".json")))), dbs) } else list()

free_gb <- function() { x <- tryCatch(system2("powershell", c("-NoProfile", "-Command", "(Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory"), stdout = TRUE), error = function(e) character())
  v <- suppressWarnings(as.numeric(tail(x[nzchar(x)], 1))) / 1024^2; if (length(v) != 1 || is.na(v)) NA_real_ else v }
target_cores <- function(nc, fr) {
  if (!file.exists("_STUDY1_DONE.txt")) return(CORES_SHARED)
  if (is.na(fr)) return(as.integer(max(1L, min(CORES_FULL, if (nc > 0L) nc else 2L))))
  if (fr < MIN_FREE_GB) return(as.integer(max(1L, nc - ceiling((MIN_FREE_GB - fr) / PER_GB))))
  as.integer(max(1L, min(CORES_FULL, nc + max(0, floor((fr - MIN_FREE_GB - 0.5) / PER_GB))))) }
EXPORTS <- c("PA","PB","PV","DV","DBIO","P18V","TV","BLK_X","BLK_YZ","MDBD","B","BM1","RD","ROOT","SPEC","NS",".cache","getd","mask_cov","mask_bio_hh","mask_zero","mask_rule","rotate12",
             "gen_pm","need_c","pm_to_net","gen_sigma_pc","to_ordinal","marg_pc","cov_ratio","norm_fresh","imp_pergroup","imp_pooled_em","imp_pooled_da","split_half","keep2","block_compare","EC_OUT","nct_edgecen","run_job")
new_cluster <- function(n) { cl <- makeCluster(n); clusterExport(cl, EXPORTS, envir = globalenv())
  invisible(clusterEvalQ(cl, { suppressMessages({library(data.table); library(MASS)}); setwd(ROOT); source(Sys.getenv("NCT_CORE", "nct_wrapper.R")) })); cl }
missing_jobs <- function(study, jobs) Filter(function(j) !file.exists(file.path(RD, study, paste0(j$id, ".csv"))), jobs)
summarise_study <- function(study) {
  R <- rbindlist(lapply(list.files(file.path(RD, study), "\\.csv$", full.names = TRUE), fread), fill = TRUE)
  if (!nrow(R)) return(invisible(NULL))
  byc <- intersect(c("type", "round", "db", "cond", "k", "n", "m", "p", "dens", "method", "delta", "plant", "test"), names(R))
  pc <- grep("^p_|^any_edge_|^any_cen_|^all5_", names(R), value = TRUE)
  oc <- grep("^n_edge|^n_cen|^share_exch_strat|^share_edge_|^share_cen_|^realized_delta$|^marg_change_|^n_blocks$", names(R), value = TRUE)
  binc <- grep("^any_edge_|^any_cen_|^all5_", pc, value = TRUE)
  S <- R[, c(list(runs = .N), setNames(lapply(pc, function(cn) { z <- .SD[[cn]]; round(mean(if (cn %in% binc) z else z < .05, na.rm = TRUE), 4) }), pc), lapply(.SD[, oc, with = FALSE], function(z) round(mean(z, na.rm = TRUE), 4)),
             lapply(.SD[, grep("^status_", names(.SD), value = TRUE), with = FALSE], function(z) sum(z == "ok"))), by = byc]
  setnames(S, grep("^status_", names(S), value = TRUE), sub("^status_", "ok_", grep("^status_", names(S), value = TRUE)))
  fwrite(S, if (SMOKE) file.path(SMOKE_OUT, paste0("smoke", TAG, "_sum_", study, ".csv")) else paste0("sum_", study, ".csv"))
  logm(study, " summary:\n", paste(capture.output(print(S, nrows = 300)), collapse = "\n"))
}
run_study <- function(study) {
  jobs <- build_jobs(study); stopifnot(!anyDuplicated(vapply(jobs, `[[`, "", "id")))
  pending <- missing_jobs(study, jobs); if (ROUTE == "b") pending <- rev(pending)
  logm("start ", study, ": total ", length(jobs), ", to run ", length(pending), ",B=", if (study == "M1") BM1 else B)
  if (length(pending)) {
    cl <- NULL; nc <- 0L; on.exit(if (!is.null(cl)) try(stopCluster(cl), silent = TRUE))
    for (s in seq(1, length(pending), by = BATCH)) {
      batch <- pending[s:min(s + BATCH - 1, length(pending))]
      if (!length(missing_jobs(study, batch))) next
      fr <- free_gb()
      if (!is.na(fr) && fr < MIN_FREE_GB && nc <= 1L) {
        if (!is.null(cl)) { stopCluster(cl); cl <- NULL; nc <- 0L }
        logm("free memory ", round(fr, 2), " GB, below ", MIN_FREE_GB, " GB, waiting")
        repeat { Sys.sleep(60); fr <- free_gb(); if (is.na(fr) || fr >= MIN_FREE_GB + 0.3) break }
        logm("resumed (free memory ", round(fr, 2), " GB)") }
      tc <- target_cores(nc, fr)
      if (tc != nc || is.null(cl)) { if (!is.null(cl)) stopCluster(cl); cl <- new_cluster(tc)
        logm(study, " workers ", nc, " → ", tc, " (free memory ", if (is.na(fr)) "not available" else paste0(round(fr, 2), " GB"), ")"); nc <- tc }
      invisible(parLapplyLB(cl, batch, function(j) tryCatch(run_job(j), error = function(e) {
        cat(j$id, gsub("[\r\n]+", " ", conditionMessage(e)), "\n", file = file.path(RD, paste0("_errors_", j$study, ".txt")), append = TRUE); NULL })))
      logm(study, " progress ", min(s + BATCH - 1, length(pending)), "/", length(pending))
    }
    if (!is.null(cl)) stopCluster(cl); cl <- NULL; on.exit()
  }
  left <- length(missing_jobs(study, jobs))
  if (ROUTE == "a") summarise_study(study) else logm(study, " reverse route finished, missing ", left)
  left
}
if (!DEFS_ONLY) {
  cat("# log", ROUTE, " route log ", format(Sys.time()), "\n", file = LOGF, append = TRUE)
  pass <- 0L
  repeat { pass <- pass + 1L
    left <- vapply(STUDIES, function(st) tryCatch(as.numeric(run_study(st)), error = function(e) { logm("study ", st, " error: ", conditionMessage(e)); NA_real_ }), numeric(1))
    bad <- is.na(left) | left > 0
    if (!any(bad)) break
    logm("pass ", pass, " incomplete:", paste(sprintf("%s %s", STUDIES[bad], ifelse(is.na(left[bad]), "error", paste0("missing ", left[bad]))), collapse = ";"))
    if (pass >= 3L) { logm("incomplete after three passes, exiting with status 1 (task errors in ", RD, "/_errors_<study>.txt)"); quit(save = "no", status = 1) }
    Sys.sleep(60) }
  writeLines(format(Sys.time()), DONEF); logm(if (ROUTE == "a") "all done" else "reverse route done")
}
