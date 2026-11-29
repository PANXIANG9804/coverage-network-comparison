# -*- coding: utf-8 -*-
"""Coverage inventory of the PISA 2018 student questionnaire reported in the Introduction (80 countries, 17 indices, 136 pairs):
for every pair of indices, the share of students observed on both within each country; a country "has" the pair when that share
exceeds 5%; the pair's coverage ratio is the largest over the smallest share among the countries that have it.
Also writes dhs_real_coverage_summary.csv (quartiles of the biomarker coverage of the 115 surveys in dhs_real_coverage.csv).
Input: the OECD PISA 2018 student questionnaire file (CY07_MSU_STU_QQQ.sav, or the zip SPSS_STU_QQQ.zip); dhs_real_coverage.csv."""
import itertools, os, sys, tempfile, zipfile
import numpy as np, pandas as pd, pyreadstat
RAW = sys.argv[1] if len(sys.argv) > 1 else "raw/SPSS_STU_QQQ.zip"
V = ["BELONG", "BEINGBULLIED", "EMOSUPS", "COMPETE", "WORKMAST", "GFOFAIL", "EUDMO", "SWBP", "RESILIENCE",
     "MASTGOAL", "PERFEED", "ATTLNACT", "SCREADCOMP", "BODYIMA", "SOCONPA", "ST016Q01NA", "ESCS"]
sav = RAW
if RAW.lower().endswith(".zip"):
    z = zipfile.ZipFile(RAW); name = [n for n in z.namelist() if n.lower().endswith(".sav")][0]; tmp = tempfile.mkdtemp(); z.extract(name, tmp); sav = os.path.join(tmp, name)
_, meta = pyreadstat.read_sav(sav, metadataonly=True); have = [c for c in V if c in meta.column_names]
df, _ = pyreadstat.read_sav(sav, usecols=have + ["CNT"]); obs = df[have].notna(); g = df["CNT"]
rows = []
for a, b in itertools.combinations(have, 2):
    both = (obs[a] & obs[b]).groupby(g).mean(); present = both[both > 0.05]
    rows.append({"var1": a, "var2": b, "countries_with_pair": len(present), "ratio": present.max() / present.min() if len(present) >= 2 else np.nan})
pr = pd.DataFrame(rows); ok = pr[pr.countries_with_pair >= 2]
out = pd.DataFrame([{"source": "PISA2018", "groups": g.nunique(), "pairs": len(pr), "pairs_ge1.5": int((ok.ratio >= 1.5).sum()), "pairs_ge3": int((ok.ratio >= 3).sum()), "median_ratio": round(ok.ratio.median(), 2)}])
out.to_csv("intro_coverage_facts.csv", index=False); print(out.to_string(index=False))
cv = pd.read_csv("dhs_real_coverage.csv")
s = pd.DataFrame([{"measure": m, "n_surveys": len(cv), "q1": round(cv[m].quantile(.25), 2), "median": round(cv[m].median(), 2), "q3": round(cv[m].quantile(.75), 2), "min": round(cv[m].min(), 2), "max": round(cv[m].max(), 2)} for m in ("cov_BMI", "cov_HB", "cov_both")])
s.to_csv("dhs_real_coverage_summary.csv", index=False); print(s.to_string(index=False))

