# -*- coding: utf-8 -*-
"""Derive the PISA 2012 tables used in Studies 1-4 and 6 from the OECD student questionnaire file.
Input : the OECD PISA 2012 student file INT_STU12_DEC03 (fixed-width text in the OECD zip; here read from a parquet
        conversion of that file made with the OECD SPSS syntax). Set RAW to your copy.
Output: pisa2012_16nodes.csv  all students who received one of the three rotated booklets (QuestID 1-3), 16 indices + CNT + QuestID
        pisa_f2_20cnt.csv     booklet-2 students complete on all 16 indices, in the 20 countries drawn for the PISA studies
The 20 countries were drawn at random (one draw, fixed before the studies) from the 62 countries with at least 1,000 such students; the draw is
fixed here as a constant so that the table is reproducible without the original random state."""
import pandas as pd, sys
RAW = sys.argv[1] if len(sys.argv) > 1 else "raw/PISA2012_student_parsed.parquet"   # path to your copy of the OECD file (first argument overrides)
A = ["MATHEFF", "INSTMOT", "INTMAT", "PERSEV", "OPENPS", "FAILMAT", "SUBNORM", "MATINTFC", "MATBEH"]   # block in booklets 1 and 2
B = ["ANXMAT", "SCMAT", "BELONG", "ATSCHL", "ATTLNACT", "STUDREL"]                                      # block in booklets 2 and 3
V = A + B + ["ESCS", "CNT", "QuestID"]
CNT20 = ["CAN", "CZE", "DEU", "ESP", "EST", "HUN", "IRL", "JOR", "JPN", "KOR", "LTU", "MAC", "MEX", "PER", "QAT", "RUS", "SGP", "SVK", "THA", "TUN"]
d = pd.read_parquet(RAW, columns=V) if RAW.lower().endswith(".parquet") else pd.read_csv(RAW, usecols=V)
d = d[d.QuestID.isin([1, 2, 3])].reset_index(drop=True)
d.to_csv("pisa2012_16nodes.csv", index=False)
f2 = d[(d.QuestID == 2)].dropna(subset=A + B + ["ESCS"])
elig = f2.groupby("CNT").size(); elig = elig[elig >= 1000]
assert set(CNT20) <= set(elig.index), "a drawn country no longer meets the 1,000-student criterion"
f2[f2.CNT.isin(CNT20)].reset_index(drop=True).to_csv("pisa_f2_20cnt.csv", index=False)
print("pisa2012_16nodes.csv rows", len(d), "| eligible countries", len(elig), "| pisa_f2_20cnt.csv rows", int(f2.CNT.isin(CNT20).sum()))

