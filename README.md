# Disulfidptosis-related gene signatures and overall survival in cancer

Code and input data for the systematic review and meta-analysis *Disulfidptosis-Related Gene Signatures and Overall Survival in Cancer: A Systematic Review and Meta-Analysis* (PROSPERO CRD420261385390).

## Contents

| Folder | What it does | Needs internet |
|---|---|---|
| [`codigo_R`](codigo_R) | Pooled hazard ratios (HRs), sensitivity analyses, Egger tests, the exploratory analysis in hepatocellular carcinoma and every figure | Only for hepatocellular carcinoma (about 120 MB) |
| [`codigo_Python`](codigo_Python) | Recalculates 102 HRs per 1 standard deviation (SD) of the published scores from public data, and repeats the meta-analysis with separate code | Yes (about 2 GB); not for the meta-analysis |
| [`keys`](keys) | Links the study and row numbers used in the code to the Supplementary Material | No |

The two folders are independent. Each one checks its own results against stored reference values and stops or warns if anything differs.

## How to run it

Main results only (no download, under a minute), from the repository folder:

```
cd codigo_R
Rscript 01_meta_analisis.R
```

Everything in R:

```r
install.packages(c("metafor", "meta", "clubSandwich", "survival"))   # first time only
# open codigo_R/codigo_R.Rproj, then:
source("00_ejecutar_todo.R", encoding = "UTF-8")
```

Everything in Python (3.10 or later):

```
cd codigo_Python
pip install -r requirements.txt
python 00_ejecutar_todo.py
```

Both should end with `Todo coincide con la referencia` ("everything matches the reference"). Results are written to a `resultados` folder inside each code folder.

## Where each result comes from

Files are in `codigo_R/resultados` after running the code.

| Article | Script (`codigo_R`) | Output |
|---|---|---|
| Sections 3.4 to 3.6 and 3.8, Table 2, Supplementary Table S1 | `01_meta_analisis.R` | `meta_analisis.csv` |
| Section 3.10, Supplementary Note | `02_modulo_LIHC.R` | `modulo_LIHC.csv` |
| Supplementary Methods, point 13 (adjusted versus unadjusted HRs) | `08_ajustados.R` | `ajustados.csv` |
| Figure 1 | `07_figura_PRISMA.R` | `fig_PRISMA` |
| Figure 2, Supplementary Figure S1 | `06_figuras_PROBAST.R` | `fig_PROBAST`, `fig_S_PROBAST_estudios` |
| Figures 3, 4 and 5 | `05_figuras_meta_analisis.R` | `fig_forest_C_dicotomicos`, `fig_forest_D_validacion`, `fig_forest_F_por_DE` |
| Supplementary Figures S2, S3, S4 and S5 | `05_figuras_meta_analisis.R` | `fig_sensibilidades`, `fig_forest_G_TCGA`, `fig_forest_E_continuos`, `fig_funnel_D_F_G` |
| Supplementary Figure S6 | `04_figura_LIHC.R` | `fig_S_LIHC` |
| Proportional hazards tests (Section 3.6; Supplementary Material S2) | `codigo_Python/05_riesgos_proporcionales.py` | `codigo_Python/resultados/riesgos_proporcionales.csv` |
| HRs per 1 SD (Section 2.7; Supplementary Material S2) | `codigo_Python/02_hr_por_de.py` | `codigo_Python/resultados/hr_por_de.csv` |

## Analysis codes

| Code here | Code in the article | Analysis |
|---|---|---|
| C0 | 1 | High versus low score, training cohorts, one HR per cohort (main) |
| C1 | 1a | All dichotomous HRs, three-level model |
| C2 | 1b | Without optimized cut-offs |
| C3 | 1c | Without the HR that we calculated from patient-level data (Yi Y 2026) |
| C4 | 1d | Adding Han L 2024 |
| D0 | 2 | High versus low score, independent external cohorts (main) |
| D1 | 2a | Without optimized cut-offs |
| D2 | 2b | Adding the Ewing sarcoma cohort |
| D3 | 2c | Without the 24-patient cohort |
| D4* | 2d | Cohorts of 100 patients or more |
| D5* | 2e | Adding Zhou Y 2023, tested in gliomas of all grades (CGGA_325 and CGGA_693), instead of the CGGA_693 glioblastomas of Zhou Y 2024 |
| D6* | 2f | Without optimized cut-offs and without the 24-patient cohort |
| F0 | 3 | Per 1 SD of the score, independent external cohorts (main) |
| F1 | 3a | Without the pan-cancer study (Xu S 2025) |
| F2 | 3b | Wei Q 2023 instead of Xu X 2024 |
| F3 | 3c | Adding approximate or incomplete signatures |
| F4 | 3d | Lung adenocarcinoma only |
| F5* | 3e | Lowest HR in each shared cohort |
| F6* | 3f | Without GSE26712 |
| G0 | 4 | Per 1 SD of the score, TCGA (main) |

\* Added on 24 December 2026, when the pooled results were already known. These HRs are in a separate file, `listas_posteriores.csv`. The HRs of all other analyses are in `listas_congeladas.csv`, which was fixed before pooling.

## Column and file names

Comments, file names and column names are in Spanish.

| Spanish | English |
|---|---|
| `analisis`, `nombre`, `modelo` | analysis code, name, model (`simple`: random effects; `multinivel`: three-level) |
| `fila_id`, `fila` | row identifier; see `keys/hr_rows.csv` |
| `estudio`, `autor`, `cohorte`, `tumor` | study (Study ID in Supplementary Material S2), first author, cohort, cancer |
| `N`, `n`; `eventos`, `muertes` | patients; events, deaths |
| `yi`, `lnHR`; `sei`, `EE` | ln(HR); its standard error |
| `grupo` | study or cohort that shares several HRs (third level of the model) |
| `IC_inf`, `IC_sup`; `inf`, `sup` | lower and upper 95% confidence limits |
| `PI_inf`, `PI_sup` | lower and upper 95% prediction limits |
| `CR2_*`; `simple_*`; `meta_*` | robust interval; simple model; repetition with the package `meta` |
| `egger_p`; `egger_clasica_p` | Egger test in the same model as the pooled HR; classical version |
| `ajustado`; `edad`, `sexo`, `avanzado` | adjusted; age, sex, advanced stage |
| `firmas`, `gen`, `coeficiente`, `origen` | signatures, gene, coefficient, origin |
| `publicado`, `aproximado`, `recuperado` | published, approximated from a figure, recovered by regression |
| `DE`, `HR_DE`; `alto`, `bajo` | standard deviation, HR per 1 SD; high, low |
| `datos`, `referencia`, `resultados` | data, reference values, results |

## Data

- `keys/studies.csv`: the 56 studies in the review, with Study ID, PMID, cancer, eligibility and the pooled analyses they enter.
- `keys/hr_rows.csv`: for each HR in the code, its sheet and row in Supplementary Material S2.
- The full data extraction and the definition of every variable are in Supplementary Material S2 of the article.
- Expression and survival data are public (cBioPortal, NCBI GEO, ArrayExpress, ICGC, CGGA and UCSC Xena). They are not redistributed here: the scripts download them, except for a few files that must be downloaded by hand ([list](codigo_Python/README.md#files-to-download-by-hand)). Their own terms of use apply.

## Software tested

| Software | Run | Result |
|---|---|---|
| R 4.6.2, metafor 5.0.1, meta 8.5.0, survival 3.8-12 | Scripts 01, 02, 03 and 08 | All values match the reference; robust CR2 intervals not calculated, because clubSandwich was not installed |
| R 4.3.3, metafor 4.4-0, clubSandwich 0.5.10, survival 3.5-8 | All R scripts, figures included | All values match, CR2 intervals included |
| Python 3.13.18, numpy 2.5.3, pandas 3.0.5, scipy 1.18.1, openpyxl 3.1.5, xlrd 2.0.2 | Meta-analysis | All values match those of R |
| Same Python versions | HRs per 1 SD, from a new download | The 87 HRs that could be recalculated match. The other 15 were skipped: 8 need files downloaded by hand and 7 need ICGC data, whose server did not respond that day |

Runs of 24 December 2026. In the figures, the font depends on the fonts installed on the computer.

## License

Code: MIT (see `LICENSE`). Data tables compiled by the authors: CC BY 4.0. `codigo_Python/datos/supervivencia_GSE52903.csv` is taken from Medina-Martinez et al. 2014 (CC BY, doi [10.1371/journal.pone.0097842](https://doi.org/10.1371/journal.pone.0097842)).

## Changes

See `CHANGELOG.md`.
