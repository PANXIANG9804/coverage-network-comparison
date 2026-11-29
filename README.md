# Unequal pairwise coverage and the Network Comparison Test: reproduction scripts

Scripts for the manuscript "Unequal Pairwise Coverage Makes Permutation Tests of Network Differences Reject True Nulls" (Xiang Pan and Yanfeng Zhang). They derive the analysis tables from the public data files, run every analysis, and produce the tables and figures.

## Software

R 4.4.2 with bootnet 1.9.1, data.table, MASS, norm, jsonlite, ggplot2, patchwork, scales, ragg, systemfonts, haven, and the extended NetworkComparisonTest package:

```r
remotes::install_github("PANXIANG9804/NetworkComparisonTest", ref = "v2.2.4.9001")
```

The scripts in `prep/` use Python 3 with pandas, numpy, pyreadstat, and pyodbc.

## Data

No data are included. The student questionnaire files of PISA 2012, 2015, 2018, and 2022 are public at the OECD. The Demographic and Health Surveys women's recode files are available to registered users of the DHS Program. The 24 further databases are listed with their sources in `multidb_descriptions.csv`, and `multidb/spec_*.json` gives the variables and the two blocks used in each.

The scripts in `prep/` read these files and write the analysis tables into the working directory (`multidb/` for the 24 databases and for the PISA 2015 and 2022 comparisons). Paths to the raw files are set at the top of each script. `prep/prep_samples.R` runs after `prep/prep_dhs.py` and `prep/prep_pisa2018.py`.

## Analyses

Run from the directory that holds the analysis tables.

| Script | Content |
|---|---|
| `01_study1_pisa.R` | Study 1, PISA 2012, five coverages, both permutation schemes |
| `02_study1_pisa_ml_correlations.R` | Study 1, PISA 2012, maximum likelihood correlations |
| `03_studies.R` | All other analyses of Studies 1 to 5; `STUDIES_STUDIES=DHS,D2` runs a subset |
| `04_summaries.R` | Rejection rates, completed runs, and the counts of Study 5 |
| `sim_networks.R`, `s2bv2_ranges.R` | True networks of the simulations |
| `05_figures.R` | Figures 1 to 5 |
| `06_supplementary_tables.R` | Supplementary tables |
| `example_trend.R` | Worked example |

Each run writes one result file, and runs that exist are skipped, so a script can be stopped and restarted. The number of worker processes is set with `STUDY1_CORES`, `STUDIES_CORES`, and `STUDY1ML_CORES_FULL`. Seeds are fixed in the task tables; a rerun gives the same result files. `pairs/` holds the pairs of surveys and countries compared in Study 5.

`nct_wrapper.R` is the only place where the Network Comparison Test is called: two `estimateNetwork` objects with the bootnet defaults are passed to `NCT()`, with `permute.within = "missingness"` for within-pattern permutation.
