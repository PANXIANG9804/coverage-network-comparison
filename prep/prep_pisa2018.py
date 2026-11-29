# -*- coding: utf-8 -*-
"""Derive pisa2018_idx.csv (Study 5 and Table 1) from the OECD PISA 2018 student questionnaire SPSS file.
Input : CY07_MSU_STU_QQQ.sav from the OECD zip SPSS_STU_QQQ.zip (set RAW to the .sav or the .zip).
Output: pisa2018_idx.csv  all students, CNT + ST016Q01NA + 14 derived indices with their real (rotated) missingness."""
import pandas as pd, pyreadstat, sys, zipfile, os, tempfile
RAW = sys.argv[1] if len(sys.argv) > 1 else "raw/SPSS_STU_QQQ.zip"   # path to your copy of the OECD zip or .sav (first argument overrides)
COLS = ["CNT", "ST016Q01NA", "ESCS", "PERFEED", "EMOSUPS", "SCREADCOMP", "ATTLNACT", "COMPETE", "WORKMAST", "GFOFAIL", "EUDMO", "SWBP", "RESILIENCE", "MASTGOAL", "BELONG", "BEINGBULLIED"]
sav = RAW
if RAW.lower().endswith(".zip"):
    z = zipfile.ZipFile(RAW); name = [n for n in z.namelist() if n.lower().endswith(".sav")][0]
    tmp = tempfile.mkdtemp(); z.extract(name, tmp); sav = os.path.join(tmp, name)
d, _ = pyreadstat.read_sav(sav, usecols=COLS)
d = d[COLS]; d.to_csv("pisa2018_idx.csv", index=False)
print("pisa2018_idx.csv rows", len(d), "countries", d.CNT.nunique())

