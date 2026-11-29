# Wrapper around NCT(): two estimateNetwork objects with the bootnet defaults are compared under the unrestricted or the within-pattern permutation.
# A failed estimate is recorded as a status and the error message, not replaced. Requires the extended NetworkComparisonTest (see README).
FORK_LIB <- Sys.getenv("NCT_FORK_LIB", .libPaths()[1])
suppressMessages({library(bootnet); library(NetworkComparisonTest, lib.loc = FORK_LIB)})
stopifnot(as.character(packageVersion("NetworkComparisonTest", lib.loc = FORK_LIB)) == "2.2.4.9001",
          all(c("permute.within", "strata", "clusters") %in% names(formals(NetworkComparisonTest::NCT))))

est_default <- function(X, missing = "pairwise") {
  X <- as.data.frame(X); if (is.null(colnames(X)) || any(!nzchar(colnames(X)))) colnames(X) <- paste0("V", seq_len(ncol(X)))
  if (identical(missing, "pairwise")) estimateNetwork(X, default = "EBICglasso", verbose = FALSE)
  else estimateNetwork(X, default = "EBICglasso", corMethod = "cor_auto", corArgs = list(detectOrdinal = FALSE), missing = missing, verbose = FALSE)
}

.classify <- function(msg) if (grepl("not positive definite", msg, fixed = TRUE)) "nonPD" else
  if (grepl("infinite or missing values", msg, fixed = TRUE)) "NAcor" else
  if (grepl("No stratum contains", msg, fixed = TRUE)) "no_exchange" else "other"

NCT_OUT <- c("p_glob", "p_maxe", "stat_glob", "stat_maxe", "share_exch")
EDGE_OUT <- c("any_edge", "n_edge", "n_edge_cross", "n_edge_within")

nct_test <- function(X1, X2, mode = c("naive", "strat"), B = 200, strata = NULL, clusters = NULL, missing = "pairwise", block = NULL) {
  mode <- match.arg(mode)
  out <- setNames(rep(NA_real_, length(NCT_OUT)), NCT_OUT); if (!is.null(block)) out <- c(out, setNames(rep(NA_real_, 4), EDGE_OUT))
  e <- tryCatch(suppressWarnings(suppressMessages(list(est_default(X1, missing), est_default(X2, missing)))), error = function(e) conditionMessage(e))
  if (is.character(e)) return(list(out = out, status = paste0("est_", .classify(e)), msg = e))
  r <- tryCatch(suppressWarnings(suppressMessages(NetworkComparisonTest::NCT(e[[1]], e[[2]], it = B, progressbar = FALSE, verbose = FALSE,
         permute.within = if (mode == "strat") "missingness" else "none", strata = strata, clusters = clusters))), error = function(e) conditionMessage(e))
  if (is.character(r)) return(list(out = out, status = paste0("perm_", .classify(r)), msg = r))
  out[NCT_OUT] <- c(r$glstrinv.pval, r$nwinv.pval, r$glstrinv.real, r$nwinv.real,
                    if (is.null(r$info$permutation)) 1 else r$info$permutation$share.exchangeable)
  if (!is.null(block)) {
    g1 <- e[[1]]$graph; g2 <- e[[2]]$graph; ut <- upper.tri(g1); d0 <- abs(g1 - g2)[ut]
    stopifnot(isTRUE(all.equal(max(d0), unname(r$nwinv.real), tolerance = 1e-8)))
    padj <- vapply(d0, function(d) (sum(r$nwinv.perm >= d) + 1) / (B + 1), numeric(1)); sig <- padj < .05
    cross <- (outer(block, !block) | outer(!block, block))[ut]
    out[EDGE_OUT] <- c(as.numeric(any(sig)), sum(sig), sum(sig & cross), sum(sig & !cross))
  }
  list(out = out, status = "ok", msg = "")
}

nct_many <- function(X1, X2, specs, B = 200, block = NULL, missing = "pairwise") {
  res <- list(); msgs <- character(0)
  for (tag in names(specs)) { s <- specs[[tag]]
    a <- nct_test(X1, X2, s$mode, B, strata = s$strata, clusters = s$clusters, missing = missing, block = block)
    res[[paste0("status_", tag)]] <- a$status
    for (nm in names(a$out)) res[[paste0(nm, "_", tag)]] <- unname(a$out[nm])
    if (nzchar(a$msg)) msgs <- c(msgs, paste0(tag, ": ", a$msg)) }
  res$msg <- paste(gsub("[\r\n]+", " ", msgs), collapse = " | "); res
}
