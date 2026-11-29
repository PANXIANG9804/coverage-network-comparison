# -*- coding: utf-8 -*-
"""Data tables for Study 5 extensions (PISA 2015 and 2022 real pairs; PISA 2012 against PISA 2022 within country).
Stage 1 (needs the OECD files): derived indices with their real missingness -> pisa2015_idx.parquet, pisa2022_idx.parquet;
          PISA 2012 indices are read from PISA2012_student_parsed.parquet written by prep_pisa2012.py.
Stage 2: multidb/real_p15.csv, multidb/real_p22.csv (11 indices per cycle; countries with every index observed for more than 5% of
          students; rows with at least two observed indices; at most 8,000 students per country) and multidb/trend_p12p22.csv
          (7 indices common to 2012 and 2022, same rules).
Usage: python prep_pisa_real.py [stage1 RAW_DIR] | [stage2]"""
import sys, os, zipfile
import pandas as pd, numpy as np

V15 = ["ESCS", "BELONG", "ANXTEST", "MOTIVAT", "EMOSUPS", "TEACHSUP", "PERFEED", "DISCLISCI", "INTBRSCI", "SCIEACT", "ADINST"]
V22 = ["ESCS", "BELONG", "BULLIED", "FEELSAFE", "TEACHSUP", "FAMSUP", "MATHEFF", "ANXMAT", "CURIOAGR", "INFOSEEK", "CREATEFF"]
ALL15 = ["ESCS", "DISCLISCI", "TEACHSUP", "PERFEED", "EMOSUPS", "BELONG", "ANXTEST", "MOTIVAT", "JOYSCIE", "INTBRSCI", "INSTSCIE", "SCIEEFF",
         "EPIST", "SCIEACT", "ENVAWARE", "ENVOPT", "COOPERATE", "CPSVALUE", "ADINST", "IBTEACH", "TDTEACH"]
ALL22 = ["ESCS", "BELONG", "BULLIED", "FEELSAFE", "TEACHSUP", "DISCLIM", "FAMSUP", "RELATST", "MATHEFF", "ANXMAT", "MATHPERS", "CURIOAGR",
         "PERSEVAGR", "STRESAGR", "EMOCOAGR", "COOPAGR", "EMPATAGR", "ASSERAGR", "GROSAGR", "LIFESAT", "PSYCHSYM", "SOCCON", "INFOSEEK", "CREATEFF"]
T12 = ["ESCS", "MATHEFF", "ANXMAT", "BELONG", "STUDREL", "TEACHSUP", "DISCLIMA"]
T22 = ["ESCS", "MATHEFF", "ANXMAT", "BELONG", "RELATST", "TEACHSUP", "DISCLIM"]
TN = ["ESCS", "MATHEFF", "ANXMAT", "BELONG", "STUREL", "TEACHSUP", "DISCLIM"]


def stage1(raw):
    import pyreadstat
    for y, z, f, cols in (("2015", "PISA/2015/PUF_SPSS_COMBINED_CMB_STU_QQQ.zip", "CY6_MS_CMB_STU_QQQ.sav", ALL15),
                          ("2022", "PISA/2022/STU_QQQ_SPSS.zip", "CY08MSP_STU_QQQ.SAV", ALL22)):
        d, _ = pyreadstat.read_sav(zipfile.ZipFile(os.path.join(raw, z)).open(f), usecols=["CNT"] + cols)
        d.to_parquet(f"pisa{y}_idx.parquet"); print(y, d.shape)


def keep(d, v, seed=20261003):
    o = d.groupby("CNT")[v].apply(lambda g: g.notna().mean()); ok = o.index[(o > 0.05).all(axis=1)]
    d = d[d.CNT.isin(ok)]; d = d[d[v].notna().sum(axis=1) >= 2]
    return pd.concat([g.sample(min(len(g), 8000), random_state=seed) for _, g in d.groupby("CNT")])


def stage2():
    os.makedirs("../multidb", exist_ok=True)
    for y, v in (("2015", V15), ("2022", V22)):
        d = keep(pd.read_parquet(f"pisa{y}_idx.parquet")[["CNT"] + v], v)
        d.to_csv(f"../multidb/real_p{y[2:]}.csv", index=False); print(y, "countries", d.CNT.nunique(), "rows", len(d))
    d12 = pd.read_parquet("p12/PISA2012_student_parsed.parquet", columns=["CNT"] + T12)
    for c in T12:
        d12.loc[d12[c] >= 9990, c] = None
    d12.columns = ["CNT"] + TN
    d22 = pd.read_parquet("pisa2022_idx.parquet", columns=["CNT"] + T22); d22.columns = ["CNT"] + TN
    out = []
    for y, d in (("2012", d12), ("2022", d22)):
        d = keep(d, TN, seed=20261005); d.insert(1, "YEAR", y); out.append(d)
    D = pd.concat(out); D.to_csv("../multidb/trend_p12p22.csv", index=False)
    print("trend: countries in both", len(set(out[0].CNT) & set(out[1].CNT)), "rows", len(D))


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "stage1":
        stage1(sys.argv[2])
    else:
        stage2()

