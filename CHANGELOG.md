# Changelog

## 2.0 (December 2026)

- All the code was rewritten. The scripts of version 1 have been withdrawn and should not be used.
- Meta-analysis: dichotomous and continuous HRs are no longer pooled together. HRs per 1 SD of the score, recalculated from public data, were added.
- Hepatocellular carcinoma: version 1 used a gene panel with four wrong genes and four missing ones, and it did not restrict GSE14520 to tumor samples. Both errors were corrected. The first panel is still run, labeled `manuscrito enviado` ("submitted manuscript"), only to show the effect of the correction.
- Differential expression, pathway enrichment, immune deconvolution and immune checkpoint analyses were removed.
- The meta-analysis is programmed twice, in R and in Python, and the results are compared automatically.

## 1.0

- First version.
