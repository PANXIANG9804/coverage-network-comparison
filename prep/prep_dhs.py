# -*- coding: utf-8 -*-
"""Derive the Demographic and Health Survey tables used in Studies 1, 3 and 5 from the per-survey node tables.
Step 1 (not repeated here): build_nodes_dhs.py reads each women's recode file (IR, Stata format inside the DHS zip) and writes
        <SURVEY>_nodes.parquet with the eleven variables (AGE v012, EDU v133, WLTH v191, URB v102, MEDIA mean of v157-v159,
        PAR v201, HH v136, WORK v714, ATT count of v744a-e == 1, BMI v445/100 excluding pregnant women, HB v456/10) and the
        design fields cluster (v001) and household (v002). The DHS files require registration with the DHS Program.
Step 2 (this script): from the node tables,
        dhs_nodes11.csv       every record complete on all eleven variables, in the 42 surveys of the inventory below that have at
                              least 2,000 such records (31 with the biomarkers measured in all eligible women, 11 with a household
                              subsample of about one third); hhid = cluster_household. The 40 largest form the design-based null.
        dhs_real.csv          records complete on the nine non-biomarker variables, in the surveys with at least 2,000 such
                              records and with both biomarkers observed in at least 20% of them; each survey capped at
                              6,000 records drawn at random (seed below). Biomarker missingness is the real subsample design.
        dhs_real_coverage.csv per-survey share of records with body mass index, hemoglobin, and both observed, in dhs_real.csv."""
import pandas as pd, numpy as np, glob, os, sys
NODES = sys.argv[1] if len(sys.argv) > 1 else "nodes"   # folder with <SURVEY>_nodes.parquet from build_nodes_dhs.py (first argument overrides)
V9 = ["AGE", "EDU", "WLTH", "URB", "MEDIA", "PAR", "HH", "WORK", "ATT"]; V11 = V9 + ["BMI", "HB"]
rng = np.random.default_rng(20261001)
# Inventory used for the design-based null (surveys with the biomarker module processed in the preceding inventory).
SVY42 = ["ALIR51DT", "ALIR71DT", "AMIR54DT", "AMIR72DT", "AZIR52DT", "BDIR61DT", "BFIR43DT", "BJIR61DT", "BOIR41DT", "BOIR51DT", "EGIR51DT", "EGIR61DT",
         "ETIR61DT", "GHIR4BDT", "GHIR5ADT", "GYIR5IDT", "HNIR52DT", "HNIR62DT", "IAIR52DT", "IAIR74DT", "KYIR61DT", "MBIR53DT", "MDIR42DT", "MLIR53DT",
         "MMIR71DT", "MWIR4EDT", "MZIR62DT", "NPIR51DT", "PEIR5IDT", "PEIR61DT", "PEIR6ADT", "PEIR6IDT", "SZIR51DT", "TJIR72DT", "TJIR81DT", "TLIR61DT",
         "TZIR4IDT", "TZIR63DT", "TZIR7BDT", "ZWIR52DT", "ZWIR62DT", "ZWIR72DT"]
full, real, cov = [], [], []
for f in sorted(glob.glob(os.path.join(NODES, "*_nodes.parquet"))):
    s = os.path.basename(f).replace("_nodes.parquet", "")
    d = pd.read_parquet(f, columns=["cluster", "hh"] + V11)
    d.insert(0, "svy", s); d.insert(1, "hhid", d.cluster.astype(int).astype(str) + "_" + d.hh.astype(int).astype(str)); d = d.drop(columns=["cluster", "hh"])
    c11 = d.dropna(subset=V11)
    if s in SVY42 and len(c11) >= 2000: full.append(c11)
    c9 = d.dropna(subset=V9)
    if len(c9) >= 2000 and (c9.BMI.notna() & c9.HB.notna()).mean() >= 0.20:
        if len(c9) > 6000: c9 = c9.iloc[np.sort(rng.choice(len(c9), 6000, replace=False))]
        real.append(c9); cov.append(dict(svy=s, n=len(c9), cov_BMI=round(c9.BMI.notna().mean(), 3), cov_HB=round(c9.HB.notna().mean(), 3), cov_both=round((c9.BMI.notna() & c9.HB.notna()).mean(), 3)))
F = pd.concat(full, ignore_index=True); R = pd.concat(real, ignore_index=True)
F.to_csv("dhs_nodes11.csv", index=False); R.to_csv("dhs_real.csv", index=False); pd.DataFrame(cov).to_csv("dhs_real_coverage.csv", index=False)
sub = F.groupby("svy").size().sort_values(ascending=False)
print("dhs_nodes11.csv rows", len(F), "surveys", F.svy.nunique(), "| 40 largest:", list(sub.index[:40]))
print("dhs_real.csv rows", len(R), "surveys", R.svy.nunique())

