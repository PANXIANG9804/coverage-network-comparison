"""DHS IR ->  5  zip D
: python build_nodes_dhs.py PEIR6IDT TZIR7BDT ...
(13): AGE v012 | EDU v133 | WLTH v191 | URB v102 | MEDIA mean(v157,v158,v159) | PAR v201 | HH v136 | WORK v714
          ATT sum(v744a-e==1) | BMI v445/100( v213=1) | HB v456/10 | PEDU v701() | DV any(d105a-d==1)( v044=1 )
: v001 cluster, v002 household, v005 weight, v021 psu, v022 strata, v042 , v044 , v502
"""
from __future__ import annotations

import shutil
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import pyreadstat

DRV = Path("<path to your copy of the raw files>")
ROOT = Path(__file__).resolve().parents[1]
TMP = ROOT / "_tmp_extract"
OUT = ROOT / "01_"
OUT.mkdir(parents=True, exist_ok=True)
TMP.mkdir(parents=True, exist_ok=True)

WANT = ["caseid", "v001", "v002", "v005", "v021", "v022", "v012", "v133", "v191", "v190", "v102",
        "v157", "v158", "v159", "v201", "v136", "v714", "v744a", "v744b", "v744c", "v744d", "v744e",
        "v445", "v213", "v456", "v453", "v701", "v502", "v042", "v044", "d105a", "d105b", "d105c", "d105d"]


def special_na(s: pd.Series, codes: set[float]) -> pd.Series:
    return s.mask(s.isin(codes))


def build(tag: str) -> dict:
    hits = list(DRV.rglob(f"{tag}.ZIP")) + list(DRV.rglob(f"{tag}.zip"))
    if not hits:
        return {"file": tag, "error": "zip not found"}
    z = zipfile.ZipFile(hits[0])
    dta = [n for n in z.namelist() if n.lower().endswith(".dta")][0]
    tdir = TMP / tag
    tdir.mkdir(exist_ok=True)
    try:
        z.extract(dta, tdir)
        f = str(tdir / dta)
        _, meta = pyreadstat.read_dta(f, metadataonly=True)
        have = {c.lower(): c for c in meta.column_names}
        use = [have[c] for c in WANT if c in have]
        df, _ = pyreadstat.read_dta(f, usecols=use)
        df.columns = [c.lower() for c in df.columns]
    finally:
        shutil.rmtree(tdir, ignore_errors=True)

    g = lambda c: df[c] if c in df else pd.Series(np.nan, index=df.index)  # noqa: E731
    out = pd.DataFrame({
        "caseid": g("caseid"), "cluster": g("v001"), "hh": g("v002"), "wt": g("v005"), "psu": g("v021"), "strata": g("v022"),
        "sel_bio": g("v042"), "sel_dv": g("v044"), "union": g("v502"), "pregnant": g("v213"),
        "AGE": g("v012"),
        "EDU": special_na(g("v133"), {97, 98, 99}),
        "WLTH": g("v191") if "v191" in df else g("v190"),
        "URB": (g("v102") == 1).astype(float).where(g("v102").notna()),
        "MEDIA": pd.concat([special_na(g(c), {9}) for c in ("v157", "v158", "v159")], axis=1).mean(axis=1),
        "PAR": g("v201"),
        "HH": g("v136"),
        "WORK": (g("v714") == 1).astype(float).where(g("v714").notna()),
        "ATT": pd.concat([(special_na(g(c), {8, 9}) == 1).astype(float).where(special_na(g(c), {8, 9}).notna()) for c in ("v744a", "v744b", "v744c", "v744d", "v744e")], axis=1).sum(axis=1, min_count=5),
        "BMI": special_na(g("v445"), {9998, 9999}).where(g("v213") != 1) / 100.0,
        "HB": special_na(g("v456"), {999, 9999}) / 10.0,
        "PEDU": special_na(g("v701"), {8, 9}),
    })
    dv = pd.concat([special_na(g(c), {8, 9}) for c in ("d105a", "d105b", "d105c", "d105d")], axis=1)
    out["DV"] = (dv == 1).any(axis=1).astype(float).where(dv.notna().any(axis=1))
    out.to_parquet(OUT / f"{tag}_nodes.parquet", index=False)
    nodes = ["AGE", "EDU", "WLTH", "URB", "MEDIA", "PAR", "HH", "WORK", "ATT", "BMI", "HB", "PEDU", "DV"]
    rep = {"file": tag, "n": len(out), "n_15_19": int(out.AGE.between(15, 19).sum()),
           "sel_bio_share": round(float((out.sel_bio == 1).mean()), 3) if out.sel_bio.notna().any() else None,
           "sel_dv_share": round(float((out.sel_dv == 1).mean()), 3) if out.sel_dv.notna().any() else None,
           "ever_union_share": round(float(out.union.isin([1, 2]).mean()), 3)}
    rep.update({f"obs_{c}": round(float(out[c].notna().mean()), 3) for c in nodes})
    rep["complete_all13"] = int(out[nodes].notna().all(axis=1).sum())
    rep["missing_vars"] = ",".join(c for c in WANT if c not in df.columns)
    return rep


def main() -> None:
    tags = sys.argv[1:]
    reps = [build(t) for t in tags]
    r = pd.DataFrame(reps)
    r.to_csv(OUT / "__.csv", index=False, encoding="utf-8-sig")
    pd.set_option("display.width", 250)
    print(r.T.to_string())


if __name__ == "__main__":
    main()

