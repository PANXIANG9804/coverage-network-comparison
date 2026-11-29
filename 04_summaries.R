# Summary tables from the per-run result files: counts of expected and present runs, status counts, rejection rates with exact binomial intervals, means,
# runs completed under both permutation schemes, pairwise and maximum likelihood correlations side by side, and the real pairs of Study 5.
suppressMessages(library(data.table))
ROOT <- "."; setwd(ROOT); OUT <- "summaries"; dir.create(OUT, showWarnings = FALSE)
LOGF <- file.path(OUT, "_post_log.md"); cat("# 04_summaries.R", format(Sys.time()), "\n", file = LOGF)
lg <- function(...) { s <- paste0(format(Sys.time(), "%m-%d %H:%M:%S "), ...); cat(s, "\n"); cat(s, "\n", file = LOGF, append = TRUE) }
BYC <- c("type", "round", "db", "cond", "k", "n", "m", "p", "dens", "method", "delta", "plant", "test")
rd_dir <- function(d) { fs <- list.files(d, "\\.csv$", full.names = TRUE); if (!length(fs)) return(NULL)
  R <- rbindlist(lapply(fs, function(f) tryCatch(fread(f), error = function(e) NULL)), fill = TRUE); if (is.null(R) || !nrow(R)) NULL else R }
st15 <- list.dirs("res_studies", full.names = FALSE, recursive = FALSE)
SRC <- c(list(S1 = "res_study1/S1", S1fiml = "res_study1_ml/S1fiml"), as.list(setNames(file.path("res_studies", st15), st15)))
DAT <- list(); for (st in names(SRC)) { R <- rd_dir(SRC[[st]]); if (!is.null(R)) { byc <- intersect(BYC, names(R))
    R[, .cell := if (length(byc)) do.call(paste, c(lapply(byc, function(b) paste0(b, "=", R[[b]])), sep = ";")) else "all"]; DAT[[st]] <- R }
  lg(st, ": read ", if (is.null(R)) 0 else nrow(R), " rows") }
ci <- function(x, n) { lo <- ifelse(n == 0, NA_real_, ifelse(x == 0, 0, qbeta(.025, x, n - x + 1))); hi <- ifelse(n == 0, NA_real_, ifelse(x == n, 1, qbeta(.975, x + 1, n - x))); list(round(lo, 4), round(hi, 4)) }
stcol <- function(R, tag) { sc <- paste0("status_", tag); if (sc %in% names(R)) return(as.character(R[[sc]]))
  if ("status_mi" %in% names(R) && tag %in% c("medmi", "glob", "maxe")) return(as.character(R$status_mi)); NULL }
keys <- function(R) unique(R[, c(".cell", intersect(BYC, names(R))), with = FALSE])
safe <- function(name, expr) tryCatch({ force(expr); lg(name, " written") }, error = function(e) lg(name, " error: ", conditionMessage(e)))
wr <- function(x, f) fwrite(x, file.path(OUT, f))

safe("post_status_long.csv", { o <- rbindlist(lapply(names(DAT), function(st) { R <- DAT[[st]]; sc <- grep("^status_", names(R), value = TRUE); if (!length(sc)) return(NULL)
  rbindlist(lapply(sc, function(cc) { v <- as.character(R[[cc]]); a <- !is.na(v) & nzchar(v); if (!any(a)) return(NULL)
    merge(keys(R), data.table(.cell = R$.cell[a], status = v[a])[, .N, by = .(.cell, status)], by = ".cell")[, `:=`(study = st, perm = sub("^status_", "", cc))] }), fill = TRUE) }), fill = TRUE)
  setnames(o, ".cell", "cell"); setcolorder(o, c("study", "cell", "perm", "status", "N")); stopifnot(!any(grepl("\\.(x|y)$", names(o)))); wr(o[order(study, cell, perm, -N)], "post_status_long.csv") })

safe("post_rates_long.csv", { o <- rbindlist(lapply(names(DAT), function(st) { R <- DAT[[st]]
  cols <- grep("^p_(glob|maxe)_|^any_edge_|^all5_", names(R), value = TRUE); if (!length(cols)) return(NULL)
  rbindlist(lapply(cols, function(cc) { isp <- grepl("^p_", cc); tag <- sub("^(p_(glob|maxe)|any_edge|all5)_", "", cc); v <- suppressWarnings(as.numeric(R[[cc]])); s <- stcol(R, tag)
    att <- if (is.null(s)) !is.na(v) else !is.na(s) & nzchar(s); ok <- if (is.null(s)) att else att & s == "ok" & !is.na(v); if (!any(att)) return(NULL)
    rej <- ok & (if (isp) v < .05 else v == 1)
    x <- data.table(.cell = R$.cell, att, ok, rej)[att == TRUE, .(runs = .N, n_ok = sum(ok), n_rej = sum(rej)), by = .cell]
    x[, c("lo95", "hi95") := ci(n_rej, n_ok)][, `:=`(rate = round(n_rej / n_ok, 4), study = st, measure = cc, perm = tag,
      what = if (isp) sub("^p_(glob|maxe)_.*$", "\\1", cc) else sub("_.*$", "", sub("^any_edge", "anyedge", cc)))]
    merge(keys(R), x, by = ".cell") }), fill = TRUE) }), fill = TRUE)
  setnames(o, ".cell", "cell"); setcolorder(o, c("study", "cell", "measure", "what", "perm", "runs", "n_ok", "n_rej", "rate", "lo95", "hi95")); stopifnot(!any(grepl("\\.(x|y)$", names(o)))); wr(o[order(study, cell, measure)], "post_rates_long.csv") })

safe("post_means_long.csv", { o <- rbindlist(lapply(names(DAT), function(st) { R <- DAT[[st]]
  cols <- grep("^n_edge|^share_|^realized_delta$|^marg_change_|^n_blocks$|^cov_ratio_|^covratio$|^cov[12]$|^shrink_c$|^n_nodes$", names(R), value = TRUE); if (!length(cols)) return(NULL)
  rbindlist(lapply(cols, function(cc) { v <- suppressWarnings(as.numeric(R[[cc]])); a <- !is.na(v); if (!any(a)) return(NULL)
    x <- data.table(.cell = R$.cell[a], v = v[a])[, .(runs = .N, mean = round(mean(v), 4), median = round(median(v), 4), min = round(min(v), 4), max = round(max(v), 4)), by = .cell]
    merge(keys(R), x, by = ".cell")[, `:=`(study = st, measure = cc)] }), fill = TRUE) }), fill = TRUE)
  setnames(o, ".cell", "cell"); setcolorder(o, c("study", "cell", "measure", "runs", "mean", "median", "min", "max")); stopifnot(!any(grepl("\\.(x|y)$", names(o)))); wr(o[order(study, cell, measure)], "post_means_long.csv") })

safe("post_common_completed.csv", { o <- rbindlist(lapply(names(DAT), function(st) { R <- DAT[[st]]
  rbindlist(lapply(list(c("naive", "strat"), c("naive_hh", "strat_hh"), c("naive_ind", "strat_ind")), function(pr) { sc <- paste0("status_", pr); if (!all(sc %in% names(R))) return(NULL)
    s1 <- as.character(R[[sc[1]]]); s2 <- as.character(R[[sc[2]]]); att <- !is.na(s1) & nzchar(s1) & !is.na(s2) & nzchar(s2); if (!any(att)) return(NULL)
    sfx <- sub("^naive", "", pr[1]); o1 <- s1 == "ok"; o2 <- s2 == "ok"
    x <- data.table(.cell = R$.cell, att, o1, o2); for (w in c("glob", "maxe")) { x[[paste0(w, "_n")]] <- suppressWarnings(as.numeric(R[[paste0("p_", w, "_naive", sfx)]])) < .05
      x[[paste0(w, "_s")]] <- suppressWarnings(as.numeric(R[[paste0("p_", w, "_strat", sfx)]])) < .05 }
    y <- x[att == TRUE, .(runs = .N, ok_naive = sum(o1), ok_strat = sum(o2), ok_both = sum(o1 & o2), ok_naive_only = sum(o1 & !o2), ok_strat_only = sum(!o1 & o2), ok_none = sum(!o1 & !o2),
      glob_naive_own = round(mean(glob_n[o1]), 4), glob_strat_own = round(mean(glob_s[o2]), 4), glob_naive_both = round(mean(glob_n[o1 & o2]), 4), glob_strat_both = round(mean(glob_s[o1 & o2]), 4),
      maxe_naive_own = round(mean(maxe_n[o1]), 4), maxe_strat_own = round(mean(maxe_s[o2]), 4), maxe_naive_both = round(mean(maxe_n[o1 & o2]), 4), maxe_strat_both = round(mean(maxe_s[o1 & o2]), 4)), by = .cell]
    merge(keys(R), y, by = ".cell")[, `:=`(study = st, level = if (nzchar(sfx)) sub("^_", "", sfx) else "")] }), fill = TRUE) }), fill = TRUE)
  setnames(o, ".cell", "cell"); setcolorder(o, c("study", "cell", "level")); wr(o[order(study, level, cell)], "post_common_completed.csv") })

pairup <- function(A, B, key, tags) { M <- merge(A, B, by = key, suffixes = c(".def", ".fiml")); if (!nrow(M)) return(NULL)
  byc <- intersect(c("cond", "k", "method"), key)
  rbindlist(lapply(tags, function(tg) { g <- function(nm, sf) { cc <- paste0(nm, "_", tg, sf); if (cc %in% names(M)) M[[cc]] else rep(NA, nrow(M)) }
    sd <- as.character(g("status", ".def")); sf <- as.character(g("status", ".fiml")); att <- !is.na(sd) & nzchar(sd) & !is.na(sf) & nzchar(sf); if (!any(att)) return(NULL)
    x <- M[, byc, with = FALSE]; x[, `:=`(att = att, od = sd == "ok", of = sf == "ok")]
    for (w in c("glob", "maxe")) { x[[paste0(w, "_d")]] <- suppressWarnings(as.numeric(g(paste0("p_", w), ".def"))) < .05; x[[paste0(w, "_f")]] <- suppressWarnings(as.numeric(g(paste0("p_", w), ".fiml"))) < .05 }
    x[att == TRUE, .(test = tg, tasks = .N, ok_default = sum(od), ok_fiml = sum(of), ok_both = sum(od & of),
      glob_default = round(mean(glob_d[od]), 4), glob_fiml = round(mean(glob_f[of]), 4), glob_default_both = round(mean(glob_d[od & of]), 4), glob_fiml_both = round(mean(glob_f[od & of]), 4),
      maxe_default = round(mean(maxe_d[od]), 4), maxe_fiml = round(mean(maxe_f[of]), 4), maxe_default_both = round(mean(maxe_d[od & of]), 4), maxe_fiml_both = round(mean(maxe_f[od & of]), 4)), by = byc] }), fill = TRUE) }
safe("post_S1_default_vs_fiml.csv", { if (all(c("S1", "S1fiml") %in% names(DAT))) { o <- pairup(DAT$S1, DAT$S1fiml, c("unit", "cond", "k", "rep"), c("naive", "strat")); if (!is.null(o)) wr(o[order(cond, -k, test)], "post_S1_default_vs_fiml.csv") } })
safe("post_D2_default_vs_fiml.csv", { if (all(c("D2", "D2f") %in% names(DAT))) { o <- pairup(DAT$D2[k == 0.1], DAT$D2f, c("unit", "cond", "k", "method", "rep"), c("naive", "strat")); if (!is.null(o)) wr(o[order(cond, method)], "post_D2_default_vs_fiml.csv") } })

safe("post_study5", { S5 <- list(R3hh = list(sfx = c("_hh", "_ind"), cov = "covratio", by = character(0)), R3p18 = list(sfx = "", cov = "cov_ratio_max", by = character(0)),
                                 R10 = list(sfx = "", cov = "cov_ratio_max", by = "round"), R12 = list(sfx = "", cov = "cov_ratio_max", by = "type"))
  P <- rbindlist(lapply(intersect(names(S5), names(DAT)), function(st) { R <- DAT[[st]]; sp <- S5[[st]]; if (st == "R12") R <- R[type != "N"]; if (!nrow(R)) return(NULL)
    rbindlist(lapply(sp$sfx, function(sf) { ok <- as.character(R[[paste0("status_naive", sf)]]) == "ok" & as.character(R[[paste0("status_strat", sf)]]) == "ok"
      x <- data.table(study = st, group = if (length(sp$by)) as.character(R[[sp$by]]) else "", level = sub("^_", "", sf), unit = as.character(R$unit), both_ok = ok, cov_ratio = as.numeric(R[[sp$cov]]))
      for (w in c("glob", "maxe")) { a <- as.numeric(R[[paste0("p_", w, "_naive", sf)]]); b <- as.numeric(R[[paste0("p_", w, "_strat", sf)]])
        x[[paste0("p_", w, "_naive")]] <- a; x[[paste0("p_", w, "_strat")]] <- b; x[[paste0(w, "_naive_sig")]] <- a < .05; x[[paste0(w, "_strat_sig")]] <- b < .05
        x[[paste0(w, "_naive_only")]] <- a < .05 & !(b < .05); x[[paste0(w, "_strat_only")]] <- b < .05 & !(a < .05) }
      x })) }), fill = TRUE)
  wr(P, "post_study5_pairs.csv")
  summ <- function(g, lab) g[both_ok == TRUE, .(part = lab, pairs = .N, cov_ratio_median = round(median(cov_ratio), 2), cov_ratio_max = round(max(cov_ratio), 2),
    glob_naive_sig = sum(glob_naive_sig), glob_strat_sig = sum(glob_strat_sig), glob_naive_only = sum(glob_naive_only), glob_strat_only = sum(glob_strat_only),
    maxe_naive_sig = sum(maxe_naive_sig), maxe_strat_sig = sum(maxe_strat_sig), maxe_naive_only = sum(maxe_naive_only), maxe_strat_only = sum(maxe_strat_only))]
  S <- P[, { g <- .SD[both_ok == TRUE]; if (nrow(g) >= 3) g[, bin := cut(rank(cov_ratio, ties.method = "first"), 3, labels = c("low", "mid", "high"))] else g[, bin := NA_character_]
    rbind(summ(g, "all"), if (nrow(g) >= 3) rbindlist(lapply(c("low", "mid", "high"), function(b) summ(g[bin == b], paste0("tertile_", b))))) }, by = .(study, group, level)]
  for (cc in c("glob_naive_only", "maxe_naive_only", "glob_naive_sig", "glob_strat_sig", "maxe_naive_sig", "maxe_strat_sig")) S[[paste0(cc, "_share")]] <- round(S[[cc]] / S$pairs, 4)
  wr(S, "post_study5_summary.csv") })

COMPLETE <- FALSE
safe("post_overview.csv", { Sys.setenv(STUDIES_DEFS_ONLY = "1", STUDIES_STUDIES = ""); env <- new.env(); source("03_studies.R", local = env, encoding = "UTF-8")
  exp15 <- vapply(env$ALL_STUDIES, function(st) length(env$build_jobs(st)), numeric(1))
  o <- rbind(data.table(round = 14, study = "S1", expected = 4000, dir = "res_study1/S1"), data.table(round = 15, study = names(exp15), expected = unname(exp15), dir = file.path("res_studies", names(exp15))),
             data.table(round = 16, study = "S1fiml", expected = 2400, dir = "res_study1_ml/S1fiml"))
  o[, present := vapply(dir, function(d) length(list.files(d, "\\.csv$")), numeric(1))][, missing := expected - present]
  o[, error_lines := vapply(study, function(st) { f <- file.path("res_studies", paste0("_errors_", st, ".txt")); if (file.exists(f)) length(readLines(f, warn = FALSE)) else 0L }, numeric(1))]
  wr(o, "post_overview.csv"); lg("overview: expected ", sum(o$expected), ", present ", sum(o$present), ", missing ", sum(o$missing)); COMPLETE <<- sum(o$missing) == 0 && sum(o$error_lines) == 0 })
MARK <- "_SUMMARIES_DONE.txt"; if (file.exists(MARK)) invisible(file.remove(MARK))
if (COMPLETE) { writeLines(c(format(Sys.time()), list.files(OUT)), MARK); lg("all runs present, wrote ", MARK) } else lg("runs incomplete, interim summary, not writing ", MARK)
lg("summaries done")
