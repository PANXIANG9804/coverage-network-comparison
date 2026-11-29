# sim_networks.R: the six true networks of the controlled simulation (Study 2, Table S6).
# Each network is regenerated from its seed with the generator of the simulation driver; the table gives the number of edges
# and the range of the absolute nonzero partial correlations after the rescaling that makes the matrix positive definite.
suppressMessages(library(data.table))
Sys.setenv(STUDIES_DEFS_ONLY = "1", STUDIES_STUDIES = "S2v2")
source("03_studies.R", encoding = "UTF-8")
set.seed(1)   # the generator saves and restores the random state, which has to exist
G <- CJ(p = c(10L, 20L, 30L), dens = c(0.15, 0.40))
out <- G[, { s <- gen_sigma_pc(p, dens, 0.15, 0.35, 7000 + p * 10 + round(dens * 100)); v <- abs(s$realized[upper.tri(s$realized)]); v <- v[v > 0]
  .(n_edges = length(v), realized_min = min(v), realized_max = max(v), realized_mean = mean(v), shrink_c = s$c) }, by = .(p, dens)]
fwrite(out, "sim_networks.csv"); print(out)
