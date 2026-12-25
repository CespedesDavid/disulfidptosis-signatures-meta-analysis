# R code

Meta-analysis, exploratory analysis in hepatocellular carcinoma, and figures. Analysis codes and a glossary of the Spanish names are in the [main README](../README.md).

To run it, open `codigo_R.Rproj`, then `source("00_ejecutar_todo.R", encoding = "UTF-8")`.
Packages: metafor, meta, clubSandwich, survival. Without meta or clubSandwich the code still runs, and it reports what was not calculated.

| File | Purpose |
|---|---|
| `00_ejecutar_todo.R` | Runs all the scripts in order and saves the package versions |
| `01_meta_analisis.R` | Pooled HRs (REML, Hartung-Knapp; three-level models where studies or cohorts contribute several HRs), sensitivity analyses, Egger tests |
| `02_modulo_LIHC.R` | Disulfidptosis score and overall survival in TCGA-LIHC, GSE14520 and GSE76427; downloads the public data on first run |
| `03_comprobaciones.R` | Checks the results against the reference values |
| `04_figura_LIHC.R` | Kaplan-Meier curves and HRs in the three hepatocellular carcinoma cohorts |
| `05_figuras_meta_analisis.R` | Forest plots, sensitivity analyses and funnel plots |
| `06_figuras_PROBAST.R` | PROBAST figures: summary and study-level ratings |
| `07_figura_PRISMA.R` | PRISMA 2020 flow diagram |
| `08_ajustados.R` | Adjusted versus unadjusted HRs (analyses C0 and D0) |
| `dispositivo.R` | Helper: writes every figure as PNG (400 dpi) and vector PDF |
| `datos/listas_congeladas.csv` | HRs in each analysis, fixed before pooling |
| `datos/listas_posteriores.csv` | HRs in the five sensitivity analyses added after the pooled results were known (D4, D5, D6, F5, F6) |
| `datos/ajuste.csv` | Whether each HR in C0 and D0 is adjusted (1) or not (0) |
| `datos/etiquetas_forest.csv` | Labels of the forest plots |
| `datos/hr_continuos.csv` | HRs per unit of the score, shown but not pooled |
| `datos/probast.csv` | PROBAST ratings of the 56 studies (D1 to D4, risk of bias; A1 to A3, applicability) |
| `referencia/` | Reference values: the same meta-analysis in Python, and the hepatocellular carcinoma results |

Data sources: cBioPortal (TCGA PanCancer Atlas, LIHC) and NCBI GEO (GSE14520, GSE76427).
