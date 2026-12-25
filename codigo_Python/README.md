# Python code

Analysis codes and a glossary of the Spanish names are in the [main README](../README.md).

Recomputes the hazard ratio (HR) per 1 standard deviation (SD) of each published disulfidptosis score from public data, and repeats the meta-analysis independently of the R code.

To run it: `pip install -r requirements.txt`, then `python 00_ejecutar_todo.py` (Python 3.10 or later).

| File | Purpose |
|---|---|
| `01_descargar_datos.py` | Downloads the public data; can be re-run, only missing files are fetched |
| `02_hr_por_de.py` | HR per 1 SD of each score: 102 HRs in external cohorts and TCGA |
| `03_meta_analisis.py` | Same meta-analysis as `codigo_R/01_meta_analisis.R`, programmed separately |
| `04_comprobar.py` | Checks the results against the values used in the review and against R |
| `05_riesgos_proporcionales.py` | Proportional hazards test of each HR per 1 SD: scaled Schoenfeld residuals against ranked event times |
| `cohortes.py` | One function per cohort: expression, survival and patient selection |
| `funciones.py` | File readers, score, Cox regression |
| `datos/firmas.csv` | Coefficients of each signature and their origin (`publicado` = published, `aproximado` = approximated from a figure, `recuperado` = recovered by regression) |
| `datos/filas.csv` | Cohort, patients and expression scale of each HR (row numbers: `../keys/hr_rows.csv`) |
| `datos/listas_congeladas.csv` | HRs in each analysis, fixed before pooling (same file as in the R code) |
| `datos/listas_posteriores.csv` | HRs in the five sensitivity analyses added after the pooled results were known (same file as in the R code) |
| `datos/supervivencia_GSE52903.csv` | Follow-up from Table 2 of Medina-Martinez et al. 2014 (CC BY), doi 10.1371/journal.pone.0097842 |

The score is the sum of coefficient x log2 expression, with the published coefficients and no refitting. One value per gene (the probe with the highest mean, preferring gene-specific probes) and per patient; follow-up longer than 0. Univariable Cox model, Efron ties.

## Files to download by hand

Save them in `datos/manuales/`. Rows that need a missing file are skipped and reported, and the rest of the code runs.

| Save as | Source | Studies |
|---|---|---|
| `CGGA.mRNAseq_693.RSEM-genes.20200506.txt`, `CGGA.mRNAseq_693_clinical.20200506.txt` | Chinese Glioma Genome Atlas, dataset mRNAseq_693 | 19, 33, 38, 39 |
| `Lindgren_2012_Tabla_S2.xls` | Table S2 of doi 10.1371/journal.pone.0038863 | 5 |
| `estudio_02_mmc3.xlsx` | Supplementary Table S1 (mmc3) of study 2 | 2 |
| `estudio_34_Table2.RiskResult.xlsx` | `Table2.RiskResult.xlsx`, supplement of study 34 | 34 |
| `TCGA-ESCA_xena_6_lncRNA.tsv` | UCSC Xena, GDC TCGA-ESCA, STAR FPKM: the six lncRNAs of study 68 and `sample_type.samples` | 68 |

Study numbers are the Study IDs of Supplementary Material S2.

Data sources: NCBI GEO, cBioPortal (TCGA PanCancer Atlas, METABRIC), ArrayExpress (E-MTAB-1980), ICGC release 28 (LIRI-JP, BOCA-FR), CGGA and UCSC Xena. The study numbered 52 (Wei Q 2023) is not in the review and enters only one sensitivity analysis (F2).
