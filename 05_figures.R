# Figures 1-5 from the summary tables and the per-run results.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(scales); library(ragg); library(systemfonts) })
SRC <- "."; setwd(SRC); P <- "summaries"; OUT <- "figures"; PAN <- file.path(OUT, "panels"); dir.create(PAN, showWarnings = FALSE, recursive = TRUE)
FAM <- "Times New Roman"; stopifnot(grepl("times", tolower(match_fonts(FAM)$path)))          # no fallback font
need <- function(f) { stopifnot(file.exists(f)); f }
BLUE <- "#1F4E9C"; PURPLE <- "#7A3FA8"; GREEN <- "#1E7A4C"; SLATE <- "#33475B"; GREY <- "#8C8C8C"
th <- theme_bw(base_size = 8, base_family = FAM) + theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "grey90", linewidth = 0.25),
  strip.background = element_rect(fill = "grey95", colour = NA), strip.text = element_text(size = 7), legend.position = "bottom", legend.key.width = unit(1.3, "lines"),
  legend.text = element_text(size = 7), legend.title = element_text(size = 7), plot.tag = element_text(face = "bold", size = 9), axis.title = element_text(size = 7.5))
save_panel <- function(p, name, w, h) ggsave(file.path(PAN, paste0(name, ".png")), p, width = w, height = h, units = "in", dpi = 300, device = agg_png, bg = "white")
save_fig <- function(p, name, w, h) {
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, units = "in", dpi = 300, device = agg_png, bg = "white")
  ggsave(file.path(OUT, paste0(name, ".tiff")), p, width = w, height = h, units = "in", dpi = 300, device = agg_tiff, bg = "white", compression = "lzw"); cat("saved", name, "\n") }
pctlab <- percent_format(accuracy = 1)
R <- fread(need(file.path(P, "post_rates_long.csv"))); R[, rate := ifelse(n_ok > 0, n_rej / n_ok, NA_real_)]
STAT <- c(maxe = "Network structure invariance", glob = "Global strength invariance")
R[, stat := factor(what, names(STAT), STAT)]
CONDL <- c(Diff = "Unequal coverage", Ctrl = "Matched control")

# ================= Figure 1: schematic of the two permutation schemes
set.seed(7); n1 <- 12; n2 <- 12
grid1 <- CJ(row = 1:n1, col = 1:8)[, grp := "Group 1"]; grid2 <- CJ(row = 1:n2, col = 1:8)[, grp := "Group 2"]
obs_rows_B <- sample(n1, 3)
grid1[, obs := col <= 4 | row %in% obs_rows_B]; grid2[, obs := TRUE]
G <- rbind(grid1, grid2)
p1a <- ggplot(G, aes(col, row, fill = obs)) + geom_tile(colour = "white", linewidth = 0.4) + facet_wrap(~grp) +
  scale_fill_manual(values = c(`TRUE` = BLUE, `FALSE` = "grey88"), labels = c(`TRUE` = "Observed", `FALSE` = "Not administered"), name = NULL) +
  scale_x_continuous(breaks = c(2.5, 6.5), labels = c("Block A", "Block B"), expand = c(0, 0)) + scale_y_reverse(expand = c(0, 0)) +
  labs(x = NULL, y = "Respondents") + th + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid = element_blank())
PP <- rbind(data.table(id = 1:n1, grp0 = 1, pattern = fifelse(1:n1 %in% obs_rows_B, "complete", "A only")), data.table(id = n1 + 1:n2, grp0 = 2, pattern = "complete"))
PP[, unrestricted := sample(grp0)]; PP[, within := grp0]; PP[pattern == "complete", within := sample(grp0)]
PP <- PP[order(pattern != "complete", grp0, id)]; PP[, pos := seq_len(.N), by = pattern]      # rows contiguous within each pattern
PL <- melt(PP, id.vars = c("id", "pos", "pattern"), measure.vars = c("grp0", "unrestricted", "within"), variable.name = "scheme", value.name = "label")
PL[, scheme := factor(scheme, c("grp0", "unrestricted", "within"), c("Observed labels", "Unrestricted permutation", "Within-pattern permutation"))]
PL[, pattern := factor(pattern, c("complete", "A only"), c("Complete pattern", "Block A only"))]
p1b <- ggplot(PL, aes(scheme, pos, fill = factor(label))) + geom_tile(colour = "white", linewidth = 0.4) + facet_grid(pattern ~ ., scales = "free_y", space = "free_y") +
  scale_fill_manual(values = c(`1` = PURPLE, `2` = GREEN), labels = c(`1` = "Label 1", `2` = "Label 2"), name = NULL) + scale_y_reverse(expand = c(0, 0)) +
  labs(x = NULL, y = "Respondents") + th + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid = element_blank(), axis.text.x = element_text(size = 6))
save_panel(p1a, "fig1_coverage", 4, 3); save_panel(p1b, "fig1_permutation", 3.6, 3)
fig1 <- (p1a | p1b) + plot_layout(widths = c(1.1, 1)) + plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(family = FAM, face = "bold", size = 9)); save_fig(fig1, "Figure1", 7.2, 3.2)

# ================= Figure 2: coverage ratio by group size (a, b) and number of masked variables (c, d)
D1 <- R[study == "D1"]; D1[, `:=`(ratio = round(1 / as.numeric(k), 1), n = as.integer(n))]; stopifnot(nrow(D1) == 80)
D1[, n_lab := factor(n, c(250, 500, 1000, 2000), c("250 per half", "500", "1,000", "2,000"))]; D1[, cond_lab := factor(CONDL[cond], CONDL)]
NCOL <- c(`250 per half` = BLUE, `500` = PURPLE, `1,000` = GREEN, `2,000` = SLATE); NSHP <- c(`250 per half` = 16, `500` = 15, `1,000` = 18, `2,000` = 17)
f2 <- function(st) ggplot(D1[what == st & !is.na(rate)], aes(ratio, rate, colour = n_lab, shape = n_lab, linetype = cond_lab, group = interaction(n_lab, cond_lab))) +
  geom_hline(yintercept = 0.05, colour = GREY, linetype = "dotted", linewidth = 0.35) + geom_line(linewidth = 0.45) + geom_point(size = 1.4) +
  scale_colour_manual(values = NCOL, name = NULL) + scale_shape_manual(values = NSHP, name = NULL) + scale_linetype_manual(values = c(`Unequal coverage` = "solid", `Matched control` = "dashed"), name = NULL) +
  scale_x_continuous(breaks = sort(unique(D1$ratio))) + scale_y_continuous(labels = pctlab, limits = c(0, 0.6)) +
  labs(x = "Coverage ratio between groups", y = paste0("Runs with p < .05, ", tolower(STAT[[st]]))) + th + guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))
p2a <- f2("maxe"); p2b <- f2("glob")
R13 <- R[study == "R13" & as.integer(n) == 1000]; R13[, `:=`(m = as.integer(m), k_lab = factor(as.numeric(k), c(0.33, 0.2, 0.1), c("Coverage 0.33", "0.20", "0.10")), cond_lab = factor(CONDL[cond], CONDL))]; stopifnot(nrow(R13) == 48)
KCOL <- c(`Coverage 0.33` = GREEN, `0.20` = PURPLE, `0.10` = BLUE); KSHP <- c(`Coverage 0.33` = 18, `0.20` = 15, `0.10` = 16)
f2m <- function(st) ggplot(R13[what == st & !is.na(rate)], aes(factor(m), rate, colour = k_lab, shape = k_lab, linetype = cond_lab, group = interaction(k_lab, cond_lab))) +
  geom_hline(yintercept = 0.05, colour = GREY, linetype = "dotted", linewidth = 0.35) + geom_line(linewidth = 0.45) + geom_point(size = 1.4) +
  scale_colour_manual(values = KCOL, name = NULL) + scale_shape_manual(values = KSHP, name = NULL) + scale_linetype_manual(values = c(`Unequal coverage` = "solid", `Matched control` = "dashed"), name = NULL) +
  scale_y_continuous(labels = pctlab, limits = c(0, 1)) + labs(x = "Number of masked variables (of 16)", y = paste0("Runs with p < .05, ", tolower(STAT[[st]]))) + th + guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))
p2c <- f2m("maxe"); p2d <- f2m("glob")
save_panel(p2a, "fig2_ratio_structure", 3.5, 3); save_panel(p2b, "fig2_ratio_strength", 3.5, 3); save_panel(p2c, "fig2_masked_structure", 3.5, 3); save_panel(p2d, "fig2_masked_strength", 3.5, 3)
fig2 <- ((p2a | p2b) / (p2c | p2d)) + plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(family = FAM, face = "bold", size = 9)); save_fig(fig2, "Figure2", 7.2, 6.6)

# ================= Figure 3: controlled simulation (144 cells of 40 runs); cells with fewer than 10 completed runs are left blank
S2 <- R[study == "S2v2"]; stopifnot(nrow(S2) == 288); MINRUN <- 10
S2[, `:=`(k_lab = factor(as.numeric(k), c(0.5, 0.2, 0.1), c("0.50", "0.20", "0.10")), n = as.integer(n), p = as.integer(p), dens = as.numeric(dens))]
S2[, yl := factor(paste0(ifelse(dens == 0.15, "Sparse", "Dense"), ", ", ifelse(type == "cont", "continuous", "ordinal")), rev(c("Sparse, continuous", "Sparse, ordinal", "Dense, continuous", "Dense, ordinal")))]
S2[, col_lab := factor(paste0(CONDL[cond], ", n = ", formatC(n, big.mark = ",", format = "d")), c("Unequal coverage, n = 300", "Unequal coverage, n = 1,000", "Matched control, n = 300", "Matched control, n = 1,000"))]
S2[, p_lab := factor(p, c(10, 20, 30), c("10 nodes", "20 nodes", "30 nodes"))]; S2[, shown := ifelse(n_ok >= MINRUN, rate, NA_real_)]
f3 <- function(st) ggplot(S2[what == st], aes(k_lab, yl, fill = shown)) + geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(is.na(shown), "", pctlab(shown)), colour = !is.na(shown) & shown > 0.55), size = 2, family = FAM, show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) + facet_grid(p_lab ~ col_lab) +
  scale_fill_gradient(low = "#EEF2F9", high = BLUE, limits = c(0, 1), labels = pctlab, na.value = "grey93", name = paste0("Runs with p < .05, ", tolower(STAT[[st]]))) +
  labs(x = "Coverage of the second half of the nodes in one sample", y = NULL) + th + theme(axis.text.y = element_text(size = 6), legend.key.width = unit(2.2, "lines"), panel.grid = element_blank())
p3a <- f3("maxe"); p3b <- f3("glob"); save_panel(p3a, "fig3_structure", 7.2, 4.4); save_panel(p3b, "fig3_strength", 7.2, 4.4)
fig3 <- (p3a / p3b) + plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(family = FAM, face = "bold", size = 9)); save_fig(fig3, "Figure3", 7.2, 8.8)
fwrite(S2[, .(what, cond, k, p, dens, n, type, runs, n_ok, n_rej, rate = round(rate, 4), shown = !is.na(shown))], file.path(OUT, "fig3_values.csv"))

# ================= Figure 4: edge and centrality tests (a, b) and power (c, d)
fs <- list.files(need("res_studies/D2c"), "\\.csv$", full.names = TRUE); X <- rbindlist(lapply(fs, fread), fill = TRUE); stopifnot(nrow(X) == 400)
grab <- function(v, tag) X[get(paste0("status_", tag)) == "ok", .(share = mean(get(paste0(v, "_", tag))), n = .N), by = cond]
ED <- rbindlist(lapply(c("naive", "strat"), function(tg) rbindlist(lapply(c(cross = "share_edge_unc_cross", inblk = "share_edge_unc_inblk", out = "share_edge_unc_out"), function(v) grab(v, tg)), idcol = "grp")[, perm := tg]))
CE <- rbindlist(lapply(c("naive", "strat"), function(tg) rbindlist(lapply(c(str_blk = "share_cen_unc_str_blk", str_oth = "share_cen_unc_str_oth", ei_blk = "share_cen_unc_ei_blk", ei_oth = "share_cen_unc_ei_oth"), function(v) grab(v, tg)), idcol = "grp")[, perm := tg]))
PERM <- c(naive = "Unrestricted permutation", strat = "Within-pattern permutation"); PCOL <- setNames(c(PURPLE, GREEN), PERM); PSHP <- c(`Unequal coverage` = 16, `Matched control` = 1)
lab_e <- c(cross = "Edges spanning\nthe two blocks", inblk = "Edges inside the\nmasked block", out = "Edges among the\nother variables")
lab_c <- c(str_blk = "Strength,\nmasked block", str_oth = "Strength,\nother nodes", ei_blk = "Expected influence,\nmasked block", ei_oth = "Expected influence,\nother nodes")
f4 <- function(D, lab, yl) { D <- copy(D); D[, `:=`(grp = factor(lab[grp], lab), perm = factor(PERM[perm], PERM), cond_lab = factor(CONDL[cond], CONDL))]
  ggplot(D, aes(grp, share, colour = perm, shape = cond_lab, group = interaction(perm, cond_lab))) + geom_hline(yintercept = 0.05, colour = GREY, linetype = "dotted", linewidth = 0.35) +
    geom_point(size = 1.8, position = position_dodge(width = 0.5)) + scale_colour_manual(values = PCOL, name = NULL) + scale_shape_manual(values = PSHP, name = NULL) +
    scale_y_continuous(labels = pctlab, limits = c(0, 0.2)) + labs(x = NULL, y = yl) + th + theme(axis.text.x = element_text(size = 6)) + guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)) }
p4a <- f4(ED, lab_e, "Edge tests with uncorrected p < .05"); p4b <- f4(CE, lab_c, "Centrality tests with uncorrected p < .05")
S3 <- R[study == "S3v2"]; RD <- fread(file.path(P, "post_means_long.csv"))[study == "S3v2" & measure == "realized_delta", .(delta = as.numeric(delta), method, realized = mean)]
S3 <- merge(S3[, .(method, delta = as.numeric(delta), what, rate, n_ok)], unique(RD), by = c("method", "delta")); stopifnot(nrow(S3) == 24)
MLAB <- c(naive_complete = "Complete data, unrestricted permutation", strat = "Coverage 0.20, within-pattern permutation", pooled_nct = "Coverage 0.20, pooled imputation before the test")
S3[, m_lab := factor(MLAB[method], MLAB)]
f4p <- function(st) ggplot(S3[what == st], aes(realized, rate, colour = m_lab, shape = m_lab, linetype = m_lab)) + geom_line(linewidth = 0.5) + geom_point(size = 1.6) +
  scale_colour_manual(values = setNames(c(SLATE, GREEN, BLUE), MLAB), name = NULL) + scale_shape_manual(values = setNames(c(17, 16, 15), MLAB), name = NULL) + scale_linetype_manual(values = setNames(c("dotted", "solid", "dashed"), MLAB), name = NULL) +
  scale_y_continuous(labels = pctlab, limits = c(0, 1)) + labs(x = "Difference in one partial correlation between the two networks", y = paste0("Runs with p < .05, ", tolower(STAT[[st]]))) + th + guides(colour = guide_legend(nrow = 3))
p4c <- f4p("maxe"); p4d <- f4p("glob")
save_panel(p4a, "fig4_edges", 3.5, 3.1); save_panel(p4b, "fig4_centrality", 3.5, 3.1); save_panel(p4c, "fig4_power_structure", 3.5, 3.1); save_panel(p4d, "fig4_power_strength", 3.5, 3.1)
fig4 <- ((p4a | p4b) / (p4c | p4d)) + plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(family = FAM, face = "bold", size = 9)); save_fig(fig4, "Figure4", 7.2, 6.8)
fwrite(rbind(ED[, kind := "edge"], CE[, kind := "centrality"]), file.path(OUT, "fig4ab_values.csv"))

# ================= Figure 5: real comparisons
PR <- fread(need(file.path(P, "post_study5_pairs.csv")))
DEC <- c("Significant under both", "Only under unrestricted permutation", "Only under within-pattern permutation", "Significant under neither")
PR[, dec := factor(fifelse(glob_naive_sig & glob_strat_sig, DEC[1], fifelse(glob_naive_only, DEC[2], fifelse(glob_strat_only, DEC[3], DEC[4]))), DEC)]
DCOL <- setNames(c(BLUE, PURPLE, GREEN, "grey70"), DEC); DSHP <- setNames(c(16, 17, 15, 1), DEC)
f5 <- function(d, xl, br) ggplot(d[order(dec == DEC[2] | dec == DEC[3])], aes(cov_ratio, p_glob_naive, colour = dec, shape = dec)) + geom_hline(yintercept = 0.05, colour = GREY, linetype = "dotted", linewidth = 0.35) +
  geom_point(size = 1.3, alpha = 0.85) + scale_colour_manual(values = DCOL, name = NULL, drop = FALSE) + scale_shape_manual(values = DSHP, name = NULL, drop = FALSE) + scale_x_log10(breaks = br) +
  labs(x = xl, y = "Unrestricted permutation p value, global strength") + th + theme(axis.title.x = element_text(size = 7)) + guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))
DH <- PR[study == "R3hh" & level == "hh"]; P22 <- PR[study == "R10" & group == "P22"]; stopifnot(nrow(DH) == 200, nrow(P22) == 300)
p5a <- f5(DH, "Ratio of joint coverage of body mass index and hemoglobin (log scale)", c(1, 1.5, 2, 3)); p5b <- f5(P22, "Largest pairwise coverage ratio between countries (log scale)", c(1, 1.5, 2, 2.5))
SRCL <- c("DHS (200 pairs)", "PISA 2015 (300)", "PISA 2018 (300)", "PISA 2022 (300)", "PISA 2012 vs. 2022,\nsame country (50)", "Within PISA 2012 (150)", "Within PISA 2022 (150)")
PR[, src := fcase(study == "R3hh" & level == "hh", SRCL[1], study == "R10" & group == "P15", SRCL[2], study == "R3p18", SRCL[3], study == "R10" & group == "P22", SRCL[4],
                  study == "R12" & group == "T", SRCL[5], study == "R12" & group == "C12", SRCL[6], study == "R12" & group == "C22", SRCL[7])]
CT <- PR[!is.na(src), .(`Only under unrestricted permutation` = sum(glob_naive_only), `Only under within-pattern permutation` = sum(glob_strat_only), pairs = .N), by = src]
stopifnot(nrow(CT) == 7, CT[src == SRCL[5], `Only under unrestricted permutation`] == 7, CT[src == SRCL[1], pairs] == 200)
CTL <- melt(CT, id.vars = c("src", "pairs"), variable.name = "dir", value.name = "count"); CTL[, src := factor(src, rev(SRCL))]
p5c <- ggplot(CTL, aes(src, count, fill = dir)) + geom_col(position = position_dodge(width = 0.75), width = 0.7) + scale_fill_manual(values = c(PURPLE, GREEN), name = NULL) +
  coord_flip() + labs(x = NULL, y = "Comparisons, global strength test") + th + theme(axis.text.y = element_text(size = 6.2), legend.key.size = unit(0.7, "lines")) + guides(fill = guide_legend(nrow = 2, reverse = TRUE))
CV <- fread(need("dhs_real_coverage.csv")); allD <- CJ(i = seq_len(nrow(CV)), j = seq_len(nrow(CV)))[i < j]; allD[, ratio := pmax(CV$cov_both[i], CV$cov_both[j]) / pmax(pmin(CV$cov_both[i], CV$cov_both[j]), 1e-6)]
P18 <- fread(need("prep_p18.csv")); V <- setdiff(names(P18), "CNT")
cm <- P18[, { M <- (!is.na(as.matrix(.SD))) * 1; C <- crossprod(M) / .N; .(pair = which(upper.tri(C)), cov = C[upper.tri(C)]) }, by = CNT, .SDcols = V]
CW <- dcast(cm, pair ~ CNT, value.var = "cov"); cn <- setdiff(names(CW), "pair"); allP <- CJ(a = cn, b = cn)[a < b]
allP[, ratio := { x <- CW[[a]]; y <- CW[[b]]; max(pmax(x, y) / pmax(pmin(x, y), 1e-6)) }, by = .(a, b)]
stopifnot(nrow(allD) == 6555, nrow(allP) == 2211)
AR <- rbind(data.table(src = "DHS, all 6,555 pairs of 115 surveys", ratio = allD$ratio), data.table(src = "PISA 2018, all 2,211 pairs of 67 countries", ratio = allP$ratio))
p5d <- ggplot(AR, aes(ratio, fill = src)) + geom_histogram(bins = 40, colour = "white", linewidth = 0.15, position = "identity", alpha = 0.7) + scale_x_log10(breaks = c(1, 1.5, 2, 3, 5, 10)) +
  scale_fill_manual(values = c(BLUE, GREEN), name = NULL) + labs(x = "Coverage ratio (log scale)", y = "Pairs") + th + theme(legend.key.size = unit(0.7, "lines")) + guides(fill = guide_legend(nrow = 2))
save_panel(p5a, "fig5_dhs", 3.5, 3.2); save_panel(p5b, "fig5_pisa2022", 3.5, 3.2); save_panel(p5c, "fig5_counts", 3.5, 3.2); save_panel(p5d, "fig5_allpairs", 3.5, 3.2)
fig5 <- (((p5a | p5b) + plot_layout(guides = "collect") & theme(legend.position = "bottom")) / (p5c | p5d)) + plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(family = FAM, face = "bold", size = 9)); save_fig(fig5, "Figure5", 7.2, 7)
fwrite(CT, file.path(OUT, "fig5c_counts.csv"))
cat("all figures written to", OUT, "\n")
