suppressMessages({library(haven); library(data.table); library(jsonlite)})
IN <- "<folder with the unpacked IFLS5 Stata files>"; OUT <- "multidb"
set.seed(20261003)
A <- paste0("cesd_", LETTERS[1:10]); B <- c("sw00", "sw01", "sw02", "sw03", "sw04", "sw05", "sw06", "sw12")
pools <- list()
for (w in c(IFLS5 = "IFLS5/hh14_all_dta")) {
  k <- as.data.table(zap_labels(read_dta(file.path(IN, w, "b3b_kp.dta"))))
  k[kp02 > 4 | kp02 < 1, kp02 := NA]
  kw <- dcast(k, pidlink ~ kptype, value.var = "kp02"); setnames(kw, LETTERS[1:10], A)
  s <- as.data.table(zap_labels(read_dta(file.path(IN, w, "b3a_sw.dta"))))[, c("pidlink", B), with = FALSE]
  for (v in B) { x <- as.numeric(s[[v]]); x[x >= 8 | x < 1] <- NA; s[[v]] <- x }
  d <- na.omit(merge(kw, s, by = "pidlink")[, c(A, B), with = FALSE])
  d <- d[, Filter(function(v) TRUE, names(d)), with = FALSE]
  pools[[basename(dirname(w))]] <- d
  cat(w, "complete", nrow(d), "\n")
}
keep <- names(Filter(function(v) TRUE, pools))
rows <- list()
for (nm in names(pools)) { d <- pools[[nm]][sample(.N)]; nb <- min(12, nrow(d) %/% 4000)
  for (i in seq_len(nb)) rows[[length(rows) + 1]] <- cbind(unit = sprintf("%s_%02d", nm, i), d[((i - 1) * 4000 + 1):(i * 4000)]) }
D <- rbindlist(rows)
sds <- D[, lapply(.SD, sd), by = unit, .SDcols = c(A, B)]
stopifnot(all(as.matrix(sds[, -1]) > 0))
fwrite(D, file.path(OUT, "IFLS.csv"))
units <- unique(D$unit)
write_json(list(db = "IFLS", A = A, B = B, units = units, n_by_unit = as.list(setNames(as.integer(table(D$unit)[units]), units)),
                source = "Indonesia Family Life Survey wave 5: CES-D 10 items and subjective well-being ladder items",
                note = "unit = disjoint random chunk of IFLS5"), file.path(OUT, "spec_IFLS.json"), auto_unbox = TRUE, pretty = TRUE)
cat("[OK] IFLS units", length(units), "rows", nrow(D), "\n")

