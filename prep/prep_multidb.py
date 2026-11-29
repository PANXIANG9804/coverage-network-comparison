# -*- coding: utf-8 -*-
"""( 1 )
 multidb/<DB>.csv:unit + ;; NMAX ; UMAX
 A/B ,B "" multidb/spec_<DB>.json: python prep_multidb.py DB1 DB2 ...
(zip/tar ,)"""
import sys, io, os, re, json, zipfile, tarfile
import numpy as np, pandas as pd, pyreadstat

RAW = "<path to your copy of the raw files>"
OUT = "<path to your copy of the raw files>"
NMAX, UMAX, NMIN = 4000, 12, 2000
rng = np.random.default_rng(20261003)


def valid(d, cols, lo, hi):
    for c in cols:
        d[c] = pd.to_numeric(d[c], errors="coerce")
        d.loc[(d[c] < lo) | (d[c] > hi), c] = np.nan
    return d


def finish(db, frames, A, B, source, note=""):
    """frames: dict unit -> DataFrame with node cols. Keeps complete cases, picks units, caps rows."""
    nodes = A + B
    cand = {}
    for u, d in frames.items():
        d = d[nodes].apply(pd.to_numeric, errors="coerce").dropna()
        if len(d) >= NMIN and (d.std() > 0).all():
            cand[u] = d
    units = sorted(cand)
    if len(units) > UMAX:
        units = sorted(rng.choice(units, UMAX, replace=False).tolist())
    rows = []
    for u in units:
        d = cand[u]
        d = d.sample(min(NMAX, len(d)), random_state=int(rng.integers(1e9)))
        d.insert(0, "unit", u)
        rows.append(d)
    if not rows:
        raise SystemExit(f"{db}: no unit with >= {NMIN} complete cases")
    D = pd.concat(rows)
    D.to_csv(OUT + f"{db}.csv", index=False)
    spec = dict(db=db, A=A, B=B, units=units, n_by_unit={u: int((D.unit == u).sum()) for u in units},
                n_candidates=len(cand), source=source, note=note)
    json.dump(spec, open(OUT + f"spec_{db}.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print(f"[OK] {db}: {len(units)} units of {len(cand)} eligible, rows {len(D)}, p={len(nodes)} (A{len(A)}/B{len(B)})", flush=True)


def chunks(d, prefix, k=UMAX):
    """split one big pool into disjoint random chunks of NMAX rows"""
    d = d.sample(frac=1, random_state=int(rng.integers(1e9)))
    n = min(k, len(d) // NMAX) or 1
    return {f"{prefix}_{i + 1:02d}": d.iloc[i * NMAX:(i + 1) * NMAX] for i in range(n)}


def sav_zip(z, member, cols):
    d, _ = pyreadstat.read_sav(zipfile.ZipFile(RAW + z).open(member), usecols=cols)
    return d


# ---------------- OECD ----------------
def PISA2015():
    A = ["ESCS", "DISCLISCI", "TEACHSUP", "PERFEED", "EMOSUPS", "BELONG", "ANXTEST", "MOTIVAT"]
    B = ["JOYSCIE", "INTBRSCI", "INSTSCIE", "SCIEEFF", "EPIST", "SCIEACT", "ENVAWARE", "ENVOPT"]
    d = sav_zip("PISA/2015/PUF_SPSS_COMBINED_CMB_STU_QQQ.zip", "CY6_MS_CMB_STU_QQQ.sav", ["CNT"] + A + B)
    finish("PISA2015", {u: g for u, g in d.groupby("CNT")}, A, B, "OECD PISA 2015 student questionnaire, derived indices")


def PISA2018():
    d = pd.read_csv("<path to your copy of the raw files>")
    A = ["ESCS", "PERFEED", "EMOSUPS", "BELONG", "BEINGBULLIED", "ATTLNACT", "COMPETE"]
    B = ["WORKMAST", "GFOFAIL", "EUDMO", "SWBP", "RESILIENCE", "MASTGOAL", "SCREADCOMP"]
    finish("PISA2018", {u: g for u, g in d.groupby("CNT")}, A, B, "OECD PISA 2018 student questionnaire, derived indices")


def PISA2022():
    A = ["ESCS", "BELONG", "BULLIED", "FEELSAFE", "TEACHSUP", "DISCLIM", "FAMSUP", "RELATST"]
    B = ["MATHEFF", "ANXMAT", "MATHPERS", "CURIOAGR", "PERSEVAGR", "STRESAGR", "EMOCOAGR", "COOPAGR"]
    d = sav_zip("PISA/2022/STU_QQQ_SPSS.zip", "CY08MSP_STU_QQQ.SAV", ["CNT"] + A + B)
    finish("PISA2022", {u: g for u, g in d.groupby("CNT")}, A, B, "OECD PISA 2022 student questionnaire, derived indices")


def TALIS2018():
    A = ["T3SEINS", "T3SEENG", "T3SECLS", "T3JSENV", "T3JSPRO", "T3WELS", "T3WLOAD", "T3STUD"]
    B = ["T3DISC", "T3PERUT", "T3SOCUT", "T3VALP", "T3COLES", "T3EXCH", "T3TPRA"]   # T3COOP is a composite of T3EXCH and T3COLES and is left out
    d = sav_zip("TALIS/2018/SPSS_2018_international.zip", "BTGINTT3.sav", ["CNTRY"] + A + B)
    finish("TALIS2018", {u: g for u, g in d.groupby("CNTRY")}, A, B, "OECD TALIS 2018 lower-secondary teacher questionnaire, scale scores")


# ---------------- IEA ----------------
def iea(db, z, pat, A, B, src):
    Z = zipfile.ZipFile(RAW + z)
    files = [i.filename for i in Z.infolist() if re.search(pat, i.filename, re.I)]
    fr = {}
    for f in files:
        _, m = pyreadstat.read_sav(Z.open(f), metadataonly=True)
        if not set(A + B) <= set(m.column_names):
            continue
        d, _ = pyreadstat.read_sav(Z.open(f), usecols=["IDCNTRY"] + A + B)
        fr[re.search(pat, f, re.I).group(1).upper()] = d
    finish(db, fr, A, B, src, note=f"{len(files)} country files scanned, {len(fr)} with all scales")


def TIMSS2023G8():
    iea("TIMSS2023G8", "TIMSS/2023/T23_Data_SPSS_G8.zip", r"bsg(\w\w\w)m8\.sav$",
        ["BSBGHER", "BSBGSSB", "BSBGSB", "BSBGSLM", "BSBGICM", "BSBGDML", "BSBGSCM", "BSBGSVM"],
        ["BSBGSLS", "BSBGICS", "BSBGSCS", "BSBGSVS", "BSBGSEC", "BSBGDSL", "BSBGVEP"],
        "IEA TIMSS 2023 grade 8 student questionnaire scales")


def TIMSS2023G4():
    iea("TIMSS2023G4", "TIMSS/2023/T23_Data_SPSS_G4.zip", r"asg(\w\w\w)m8\.sav$",
        ["ASBGHRL", "ASBGSSB", "ASBGSB", "ASBGSLM", "ASBGSCM", "ASBGICM", "ASBGDML"],
        ["ASBGSLS", "ASBGSCS", "ASBGICS", "ASBGDSL", "ASBGSEC", "ASBGVEP"],
        "IEA TIMSS 2023 grade 4 student questionnaire scales")


def PIRLS2021():
    iea("PIRLS2021", "PIRLS/2021/P21_Data_SPSS.zip", r"ASG(\w\w\w)R5\.sav$",
        ["ASBGHRL", "ASBGSSB", "ASBGSB", "ASBGSEC"], ["ASBGERL", "ASBGDRL", "ASBGSLR", "ASBGSCR"],
        "IEA PIRLS 2021 student questionnaire scales")


# ---------------- Europe ----------------
def ESS():
    A = ["ppltrst", "pplfair", "pplhlp", "trstprl", "trstlgl", "trstplc", "trstplt", "happy"]
    B = ["stflife", "stfeco", "stfgov", "stfdem", "stfedu", "stfhlth", "health", "sclmeet"]
    fr = {}
    for r in range(1, 12):
        z = [f for f in os.listdir(RAW + "ESS") if f.startswith(f"ESS{r}e")][0]
        Z = zipfile.ZipFile(RAW + "ESS/" + z)
        m = [n for n in Z.namelist() if n.endswith(".dta")][0]
        d = pd.read_stata(io.BytesIO(Z.read(m)), convert_categoricals=False, columns=["cntry"] + A + B)
        d = valid(d, A + B[:6], 0, 10)
        d = valid(d, ["health"], 1, 5)
        d = valid(d, ["sclmeet"], 1, 7)
        for c, g in d.groupby("cntry"):
            fr[f"{c}_R{r}"] = g
    finish("ESS", fr, A, B, "European Social Survey rounds 1-11, trust and satisfaction items", note="unit = country x round")


def HBSC():
    A = ["headache", "stomachache", "backache", "feellow", "irritable", "nervous", "sleepdificulty", "dizzy"]
    B = ["health", "lifesat", "famhelp", "famsup", "friendhelp", "friendcounton", "likeschool", "schoolpressure"]
    Z = zipfile.ZipFile(RAW + "HBSC/Allrounds_CSV.zip")
    fr = {}
    for f, yr in [("HBSC2014OAed1.1_F1.csv", 2014), ("HBSC2018OAed1.1.csv", 2018), ("HBSC2010OAed1.0_F4.csv", 2010)]:
        d = pd.read_csv(Z.open(f), sep=None, engine="python", encoding="utf-8-sig")
        d.columns = [c.lower() for c in d.columns]
        d = d.rename(columns={"sleepdifficulty": "sleepdificulty"})
        if not set(A + B) <= set(d.columns):
            print("  HBSC", yr, "missing", sorted(set(A + B) - set(d.columns)))
            continue
        d = valid(d, A, 1, 5)
        d = valid(d, ["health", "likeschool", "schoolpressure"], 1, 4)
        d = valid(d, ["lifesat"], 0, 10)
        d = valid(d, ["famhelp", "famsup", "friendhelp", "friendcounton"], 1, 7)
        cc = "countryno" if "countryno" in d.columns else "country"
        for c, g in d.groupby(cc):
            fr[f"{c}_{yr}"] = g
    finish("HBSC", fr, A, B, "HBSC open-access data 2010, 2014, 2018: symptom checklist, life satisfaction, support, school",
           note="unit = country x round")


# ---------------- United States ----------------
def NHIS():
    A = [f"PHQ8{i}_A" for i in range(1, 9)]
    B = [f"GAD7{i}_A" for i in range(1, 8)]
    fr = {}
    for y in ["2019", "2020", "2021", "2022", "2023", "2024"]:
        Z = zipfile.ZipFile(RAW + f"NHIS/{y}/adult{y[2:]}csv.zip")
        n = [i for i in Z.namelist() if i.endswith(".csv")][0]
        head = pd.read_csv(Z.open(n), nrows=1).columns
        if not set(A + B) <= set(head):
            continue
        d = pd.read_csv(Z.open(n), usecols=A + B)
        d = valid(d, A + B, 1, 4)
        fr.update(chunks(d.dropna(), y, 6))
    finish("NHIS", fr, A, B, "NHIS adult sample, PHQ-8 and GAD-7 items", note="unit = survey year x disjoint random chunk")


def xpt(path, cols):
    d = pd.read_sas(path, format="xport")
    return d[[c for c in cols if c in d.columns]]


def NHANES():
    A = [f"DPQ0{i}0" for i in range(1, 10)]
    B = ["HUQ010", "BMXBMI", "BMXWAIST", "LBXGH"]
    fr = {}
    suf = {"2011": "_G", "2013": "_H", "2015": "_I", "2017": "P_", "2021": "_L"}
    for y, s in suf.items():
        def f(stem):
            return RAW + f"NHANES/{y}/" + (f"P_{stem}.xpt" if s == "P_" else f"{stem}{s}.xpt")
        d = xpt(f("DPQ"), ["SEQN"] + A)
        for stem, cols in [("HUQ", ["HUQ010"]), ("BMX", ["BMXBMI", "BMXWAIST"]), ("GHB", ["LBXGH"])]:
            d = d.merge(xpt(f(stem), ["SEQN"] + cols), on="SEQN", how="left")
        d = valid(d, A, 0, 3)
        d = valid(d, ["HUQ010"], 1, 5)
        fr[y] = d
    finish("NHANES", fr, A, B, "NHANES 2011-2023: PHQ-9 items, self-rated health, BMI, waist, HbA1c",
           note="unit = survey cycle")


def MEPS():
    tp = "<path to your copy of the raw files>"
    T = tarfile.open(tp)
    mem = [m for m in T.getmembers() if re.search(r"/h\d+dta\.zip$", m.name)]
    sf = ["ADGENH", "ADDAYA", "ADCLIM", "ADPALS", "ADPWLM", "ADMALS", "ADMWLM", "ADPAIN", "ADCAPE", "ADNRGY", "ADDOWN", "ADSOCA"]
    k6 = ["ADNERV", "ADHOPE", "ADREST", "ADSAD", "ADEFRT", "ADWRTH", "ADINTR", "ADDPRS"]
    fr = {}
    used = []
    for m in mem:
        Z = zipfile.ZipFile(io.BytesIO(T.extractfile(m).read()))
        n = [x for x in Z.namelist() if x.lower().endswith(".dta")][0]
        raw = Z.read(n)
        cols = list(pd.read_stata(io.BytesIO(raw), iterator=True).variable_labels())
        pick = {}
        alias = {"ADPALS": "ADACLS", "ADPWLM": "ADWKLM", "ADMALS": "ADEMLS", "ADMWLM": "ADMWCF",
                 "ADCAPE": "ADPCFL", "ADNRGY": "ADENGY", "ADDOWN": "ADPRST"}   # SF-12 v2 item renames in later panels
        for v in sf + k6:
            hit = sorted(c for c in cols if re.fullmatch(v + r"\d+", c, re.I))
            if not hit and v in alias:
                hit = sorted(c for c in cols if re.fullmatch(alias[v] + r"\d+", c, re.I))
            if hit:
                pick[v] = hit[0]
        if len(pick) < len(sf + k6):
            print("  MEPS skip", m.name.split("/")[-2], "found", len(pick))
            continue
        d = pd.read_stata(io.BytesIO(raw), convert_categoricals=False, columns=list(pick.values()))
        d = d.rename(columns={v: k for k, v in pick.items()})
        d = d.mask(d < 0)
        fr.update(chunks(d.dropna(), m.name.split("/")[-2], 2))
        used.append(m.name.split("/")[-2])
    finish("MEPS", fr, sf, k6, "MEPS longitudinal panel files, SF-12 and K6/PHQ-2 items", note="panels " + ",".join(used))


# ---------------- Open psychometric item pools ----------------
def opz(z, member, sep="\t"):
    return pd.read_csv(zipfile.ZipFile(RAW + "OpenPsychometrics/" + z).open(member), sep=sep, low_memory=False)


def IPIP():
    d = opz("IPIP-FFM-data-8Nov2018.zip", "IPIP-FFM-data-8Nov2018/data-final.csv")
    A = [f"{f}{i}" for f in ["EXT", "EST"] for i in (1, 2, 3, 4)]
    B = [f"{f}{i}" for f in ["AGR", "CSN"] for i in (1, 2, 3, 4)]
    d = valid(d, A + B, 1, 5)
    finish("IPIP_FFM", chunks(d[A + B].dropna(), "IPIP"), A, B, "Open-Source Psychometrics IPIP Big-Five Factor Markers")


def DASS():
    d = opz("DASS_data_21.02.19.zip", "DASS_data_21.02.19/data.csv")
    dep, anx, st = [3, 5, 10, 13, 16, 17, 21, 24], [2, 4, 7, 9, 15, 19, 20, 23], [1, 6, 8, 11, 12, 14, 18, 22]
    A = [f"Q{i}A" for i in dep[:4] + anx[:4]]
    B = [f"Q{i}A" for i in st[:4] + dep[4:6] + anx[4:6]]
    d = valid(d, A + B, 1, 4)
    finish("DASS", chunks(d[A + B].dropna(), "DASS"), A, B, "Open-Source Psychometrics DASS-42")


def HEXACO():
    d = opz("HEXACO.zip", "HEXACO/data.csv")
    # one item (number 1) from each of the 24 facets; facet = domain letter + 4-letter code, e.g. HSinc1
    fac = [c for c in d.columns if re.fullmatch(r"[HEXACO][A-Z][a-z]{3}1", c)]
    pick = {dom: [c for c in fac if c[0] == dom][:3] for dom in "HEXACO"}
    A = pick["H"][:3] + pick["E"][:3] + pick["X"][:2]
    B = pick["A"][:3] + pick["C"][:3] + pick["O"][:2]
    d = valid(d, A + B, 1, 7)
    finish("HEXACO", chunks(d[A + B].dropna(), "HEXACO"), A, B, "Open-Source Psychometrics HEXACO-PI-R items")


def PF16():
    d = opz("16PF.zip", "16PF/data.csv")
    fac = sorted({re.match(r"([A-P])\d+$", c).group(1) for c in d.columns if re.match(r"[A-P]\d+$", c)})
    items = [f + "1" for f in fac][:16]
    A, B = items[:8], items[8:16]
    d = valid(d, A + B, 1, 5)
    finish("PF16", chunks(d[A + B].dropna(), "PF16"), A, B, "Open-Source Psychometrics 16PF items, first item per factor")


def BIG5():
    d = opz("BIG5.zip", "BIG5/data.csv")
    A = [f"{f}{i}" for f in ["E", "N"] for i in (1, 2, 3, 4)]
    B = [f"{f}{i}" for f in ["A", "C"] for i in (1, 2, 3, 4)]
    d = valid(d, A + B, 1, 5)
    finish("BIG5", chunks(d[A + B].dropna(), "BIG5"), A, B, "Open-Source Psychometrics Big Five (IPIP 50), separate sample")


def MHAS():
    p = "<path to your copy of the raw files>"
    cols = list(pd.read_stata(p, iterator=True).variable_labels())
    fr = {}
    base = None
    for w in range(1, 8):
        dep = [c for c in cols if re.fullmatch(rf"r{w}(depres|effort|sleepr|whappy|flone|fsad|going|enlife|energy|ftired)", c)]
        adl = [c for c in cols if re.fullmatch(rf"r{w}(walkra|dressa|batha|eata|beda|toilta)", c)]
        if len(dep) < 7 or len(adl) < 5:
            continue
        dd = pd.read_stata(p, convert_categoricals=False, columns=dep + adl)
        dd = dd.rename(columns={c: re.sub(rf"^r{w}", "", c) for c in dep + adl})
        A = sorted(re.sub(rf"^r{w}", "", c) for c in dep)
        B = sorted(re.sub(rf"^r{w}", "", c) for c in adl)
        if base is None:
            base = (A, B)
        if (A, B) == base:
            fr.update(chunks(dd[A + B].dropna(), f"W{w}", 2))
    finish("MHAS", fr, base[0], base[1], "Harmonized MHAS: CES-D items and ADL difficulties", note="unit = wave x disjoint chunk")


def YRBS():
    import pyodbc
    S = "<path to your copy of the raw files>"
    pools = {}
    for y in ["2023", "2025"]:
        c = pyodbc.connect(r"DRIVER={Microsoft Access Driver (*.mdb, *.accdb)};DBQ=" + os.path.abspath(S + f"XXH{y}_YRBS_Data.mdb"))
        d = pd.read_sql("SELECT * FROM XXHq", c)
        q = [x for x in d.columns if re.fullmatch(r"q\d+", x) and x not in ("q1", "q2", "q3", "q4", "q5", "q6", "q7")]   # drop demographics
        d[q] = d[q].apply(pd.to_numeric, errors="coerce")
        pools[y] = (d, q)
    common = sorted(set(pools["2023"][1]) & set(pools["2025"][1]), key=lambda x: int(x[1:]))
    d0 = pools["2023"][0]
    ok = [x for x in common if d0[x].nunique() >= 3 and d0[x].isna().mean() < 0.10]
    ok = sorted(ok, key=lambda x: d0[x].isna().mean())[:16]
    ok = sorted(ok, key=lambda x: int(x[1:]))
    A, B = ok[:8], ok[8:]
    fr = {}
    for y, (d, _) in pools.items():
        fr.update(chunks(d[A + B].dropna(), y, 6))
    finish("YRBS", fr, A, B, "YRBS national 2023 and 2025: 16 ordinal questionnaire items with least item nonresponse in 2023",
           note="items chosen by data (>=3 categories, <10% missing in 2023, present in 2025); unit = year x disjoint chunk")


def BRFSS():
    A = ["GENHLTH", "PHYSHLTH", "MENTHLTH", "PERSDOC3", "EXERANY2", "ADDEPEV3", "DIABETE4", "SMOKE100"]
    B = ["_BMI5", "CHECKUP1", "MEDCOST1", "_AGEG5YR", "EDUCA", "INCOME3", "CVDINFR4", "ASTHMA3"]
    fr = {}
    for y in ["2022", "2023", "2024"]:
        Z = zipfile.ZipFile(RAW + f"BRFSS/{y}/LLCP{y}XPT.zip")
        n = [x for x in Z.namelist() if x.upper().endswith("XPT") or x.upper().endswith("XPT ")][0]
        buf = Z.open(n)
        parts = []
        for ch in pd.read_sas(buf, format="xport", chunksize=50000):
            ch.columns = [c.strip() for c in ch.columns]
            parts.append(ch[["_STATE"] + A + B].copy())
        d = pd.concat(parts); del buf, parts
        for c in ["PHYSHLTH", "MENTHLTH"]:
            d.loc[d[c] == 88, c] = 0
        d = valid(d, ["PHYSHLTH", "MENTHLTH"], 0, 30); d = valid(d, ["GENHLTH"], 1, 5); d = valid(d, ["PERSDOC3"], 1, 3)
        d = valid(d, ["EXERANY2", "ADDEPEV3", "SMOKE100", "MEDCOST1", "CVDINFR4", "ASTHMA3"], 1, 2); d = valid(d, ["DIABETE4", "CHECKUP1"], 1, 4)
        d = valid(d, ["_AGEG5YR"], 1, 13); d = valid(d, ["EDUCA"], 1, 6); d = valid(d, ["INCOME3"], 1, 11); d = valid(d, ["_BMI5"], 1000, 9999)
        for c, g in d.groupby("_STATE"):
            fr[f"{int(c)}_{y}"] = g
    finish("BRFSS", fr, A, B, "BRFSS 2022-2024 core: health days, usual doctor, exercise, chronic conditions, access, demographics", note="unit = state x year")


def NSCH():
    A = ["K7Q84_R", "K7Q85_R", "K7Q82_R", "K7Q83_R", "K7Q70_R", "K2Q01", "K2Q01_D", "K8Q21"]
    B = ["K8Q31", "K8Q32", "K8Q34", "K8Q30", "K8Q11", "ACE1", "K7Q02R_R", "K7Q04R_R"]
    fr = {}
    for y, member in [("2022", "nsch_2022e_topical.sas7bdat"), ("2023", None)]:
        Z = zipfile.ZipFile(RAW + f"NSCH/{y}/" + [f for f in os.listdir(RAW + f"NSCH/{y}") if f.endswith(".zip")][0])
        member = [x for x in Z.namelist() if x.endswith(".sas7bdat")][0]
        buf = io.BytesIO(Z.read(member))
        _, m = pyreadstat.read_sas7bdat(buf, metadataonly=True)
        if not set(A + B) <= set(m.column_names):
            print("  NSCH", y, "missing", sorted(set(A + B) - set(m.column_names))); continue
        buf.seek(0)
        d, _ = pyreadstat.read_sas7bdat(buf, usecols=A + B); del buf
        for c in A + B:
            d.loc[(d[c] <= 0) | (d[c] >= 90), c] = np.nan
        fr.update(chunks(d.dropna(), y, 6))
    finish("NSCH", fr, A, B, "NSCH 2022-2023 parent report: flourishing and school engagement, health, family and parenting items",
           note="unit = survey year x disjoint chunk")


def GSHS():
    base = RAW + "GSHS_WHO/"
    files = {}
    for d in sorted(os.listdir(base)):
        if not os.path.isdir(base + d):
            continue
        for f in os.listdir(base + d):
            if f.lower().endswith(".csv"):
                try:
                    x = pd.read_csv(base + d + "/" + f, low_memory=False)
                except Exception:
                    x = pd.read_csv(base + d + "/" + f, low_memory=False, encoding="latin-1")
                x.columns = [c.upper() for c in x.columns]
                if len(x) >= 2500:
                    files[f"{d}|{f[:-4]}"] = x
    cand = [f"Q{i}" for i in range(6, 70)]
    good = {c: sum(1 for x in files.values() if c in x and x[c].nunique() >= 3 and x[c].isna().mean() < 0.10) for c in cand}
    nodes = sorted(sorted(good, key=lambda c: -good[c])[:16], key=lambda c: int(c[1:]))
    A, B = nodes[:8], nodes[8:]
    fr = {k: x for k, x in files.items() if set(nodes) <= set(x.columns)}
    finish("GSHS", fr, A, B, "WHO Global School-based Student Health Survey public-use files: 16 questionnaire items with least nonresponse across country files",
           note=f"items chosen by data across {len(files)} files with n>=2500; unit = country-year file")


def CHNS():
    f = "<path to your copy of the raw files>"
    A = ["glucose", "HbA1c", "tc", "tg", "HDL_C", "LDL_C", "APO_A", "APO_B"]
    B = ["ua", "cre", "urea", "HS_CRP", "hgb", "wbc", "rbc", "plt"]
    d = pd.read_stata(f, convert_categoricals=False, columns=["wave"] + A + B)
    for c in A + B:
        d.loc[d[c] <= 0, c] = np.nan
    print("  CHNS waves:", d.wave.value_counts().to_dict())
    fr = {}
    for w, g in d.groupby("wave"):
        g = g[A + B].dropna().sample(frac=1, random_state=20261003)
        h = len(g) // 2   # one biomarker wave only: split the complete cases into two disjoint halves
        fr.update({f"W{int(w)}_01": g.iloc[:h], f"W{int(w)}_02": g.iloc[h:2 * h]})
    finish("CHNS", fr, A, B, "China Health and Nutrition Survey blood biomarkers (glycemia, lipids, renal function, blood count)",
           note="unit = survey year x disjoint chunk")


if __name__ == "__main__":
    for db in sys.argv[1:]:
        try:
            globals()[db]()
        except Exception as e:
            print(f"[FAIL] {db}: {type(e).__name__}: {e}", flush=True)
