# Pulsar vs blazar classification in the Fermi-LAT 4FGL-DR4 catalog

Final course project for DSAI 5103-001 Intelligent Data Analytics (Fall 2026), Tanay Ayiliath.

The project trains classifiers to separate pulsars (320) from blazars (3,933) using spectral and variability features from the Fermi-LAT 4FGL-DR4 catalog, then scores the 2,423 unassociated sources to rank pulsar candidates for follow-up.

## Results
- Six models compared with nested cross-validation (outer 5-fold x 3 repeats, inner 3-fold tuning by PR-AUC).
- Random forest is best with PR-AUC 0.930 against a random baseline of 0.075. All six models land within 0.01 of each other.
- Curvature and variability features matter most. Missed pulsars are mostly faint, weakly curved millisecond pulsars at higher latitude.

Full numbers are in `out_final/RESULTS_SUMMARY.md` and the report.

## Contents
| Path | What it holds |
|---|---|
| `final_analysis.R` | Full analysis script (seed 5103) |
| `final_report/` | Report LaTeX source and figures |
| `final_presentation/` | Presentation slides and illustrations |
| `out_final/` | Tables, figures and run log produced by the script |

## Reproduce
1. Download `gll_psc_v35.fit` (4FGL-DR4) from the [Fermi LAT 14-year Source Catalog page](https://fermi.gsfc.nasa.gov/ssc/data/access/lat/14yr_catalog/).
2. Put it in the same folder as `final_analysis.R` and set that folder as the R working directory.
3. Run `source("final_analysis.R")`. Missing packages install automatically. Outputs go to `out_final/`. Run time is roughly 30 to 90 minutes.

Packages: FITSio, ggplot2, glmnet, earth, ranger, xgboost, e1071.
