# Realized partial-correlation ranges of the simulation with a new true network in every replication (Table S8), from the network seeds.
suppressMessages(library(data.table))
gen_pm <- function(p, dens, lo, hi, seed) { set.seed(seed)
  Pm <- matrix(0, p, p); e <- which(upper.tri(Pm)); on <- e[runif(length(e)) < dens]
  Pm[on] <- sample(c(-1, 1), length(on), TRUE) * runif(length(on), lo, hi); Pm <- Pm + t(Pm); diag(Pm) <- 1; Pm }
need_c <- function(Pm) max(0, -min(eigen(Pm, symmetric = TRUE, only.values = TRUE)$values)) + 0.05
realized <- function(Pm, c0) { K <- Pm; diag(K) <- diag(K) + c0; pc <- -K / outer(sqrt(diag(K)), sqrt(diag(K))); v <- abs(pc[upper.tri(pc)]); v[v > 1e-9] }
rows <- list()
for (p in c(10, 20)) for (dn in c(0.15, 0.40)) for (n in c(300, 1000)) for (k in c(0.5, 0.2, 0.1)) {
  vals <- c(); empty <- 0
  for (r in 1:20) { seed <- (sum(utf8ToInt(paste("S2bv2", p, dn, n, k))) * 100 + r) %% 2147480000; Pm <- gen_pm(p, dn, 0.15, 0.35, seed)
    v <- realized(Pm, need_c(Pm)); if (!length(v)) empty <- empty + 1; vals <- c(vals, v) }
  rows[[length(rows) + 1]] <- data.table(p = p, dens = dn, n = n, k = k, partial_corr_min = if (length(vals)) round(min(vals), 3) else NA_real_,
                                         partial_corr_max = if (length(vals)) round(max(vals), 3) else NA_real_, reps_without_edges = empty) }
fwrite(rbindlist(rows), "s2bv2_realized_ranges.csv"); cat("written s2bv2_realized_ranges.csv\n")
