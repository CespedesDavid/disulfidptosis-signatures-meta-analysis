# Score de disulfidptosis y supervivencia en hepatocarcinoma (nota suplementaria).
# Usa TCGA-LIHC (cBioPortal), GSE14520 y GSE76427 (GEO). Los descarga en datos/LIHC la primera vez (120 MB).
# Guarda resultados/modulo_LIHC.csv y resultados/modulo_LIHC_pacientes.csv (para la figura).
#
# El score es la media de los z-score de los 10 genes de Liu et al. 2023, solo en tumores.
# TCGA: RSEM, log2(x + 1). GSE14520: matriz de GEO, ya en log2, con sus dos plataformas juntas.
# GSE76427: cuantiles y log2, porque la matriz de GEO está en intensidades crudas.
# Cox por 1 DE del score y alto frente a bajo por la mediana; ajuste por estadio, edad y sexo.
# Los pacientes sin estadio no entran en el modelo ajustado.
# El panel del manuscrito enviado se repite para ver qué cambia al corregirlo.

suppressPackageStartupMessages(library(survival))
CARPETA <- "datos/LIHC"

PANELES <- list(
  "Liu 2023" = c("SLC7A11", "SLC3A2", "RPN1", "NCKAP1", "GYS1",
                 "NDUFS1", "NDUFA11", "NUBPL", "LRPPRC", "OXSM"),
  "manuscrito enviado" = c("SLC7A11", "SLC3A2", "SLC2A1", "LRPPRC", "RNF213",
                           "NUBPL", "OXSM", "SHMT2", "GYS1", "FLII"))
GENES <- unique(unlist(PANELES))

# Descarga
GEO <- "https://ftp.ncbi.nlm.nih.gov/geo/"
CBIO <- "https://media.githubusercontent.com/media/cBioPortal/datahub/master/public/lihc_tcga_pan_can_atlas_2018/"
DIRECCIONES <- c(
  paste0(CBIO, c("data_mrna_seq_v2_rsem.txt", "data_clinical_patient.txt")),
  paste0(GEO, "series/GSE14nnn/GSE14520/", c("matrix/GSE14520-GPL3921_series_matrix.txt.gz",
                                             "matrix/GSE14520-GPL571_series_matrix.txt.gz",
                                             "suppl/GSE14520_Extra_Supplement.txt.gz")),
  paste0(GEO, "series/GSE76nnn/GSE76427/matrix/GSE76427_series_matrix.txt.gz"),
  paste0(GEO, "platforms/", c("GPL3nnn/GPL3921/annot/GPL3921.annot.gz",
                              "GPLnnn/GPL571/annot/GPL571.annot.gz",
                              "GPL10nnn/GPL10558/annot/GPL10558.annot.gz")))

descargar <- function(url) {
  destino <- file.path(CARPETA, basename(url))
  if (file.exists(destino)) return(invisible())
  message("Descargando ", basename(url))
  parcial <- paste0(destino, ".parcial")  # así un corte no deja un archivo a medias
  download.file(url, parcial, mode = "wb", quiet = TRUE)
  file.rename(parcial, destino)
}
dir.create(CARPETA, recursive = TRUE, showWarnings = FALSE)
espera <- options(timeout = 1800)
for (u in DIRECCIONES) descargar(u)
options(espera)

# Funciones de lectura
numero <- function(x) suppressWarnings(as.numeric(x))

lineas <- function(archivo) {
  con <- gzfile(file.path(CARPETA, archivo)); on.exit(close(con))
  readLines(con, warn = FALSE)
}

# Tabla que va entre dos marcas de un archivo de GEO
tabla_geo <- function(texto, marca, ...) {
  desde <- grep(paste0("^!", marca, "_table_begin"), texto)[1]
  hasta <- grep(paste0("^!", marca, "_table_end"), texto)[1]
  read.delim(text = texto[(desde + 1):(hasta - 1)], check.names = FALSE, ...)
}
matriz_geo <- function(texto) as.matrix(tabla_geo(texto, "series_matrix", row.names = 1))

# Sondas -> genes del panel (media de las sondas de cada gen)
a_genes <- function(m, plataforma) {
  a <- tabla_geo(lineas(paste0(plataforma, ".annot.gz")), "platform",
                 quote = "", comment.char = "", colClasses = "character")
  gen <- toupper(trimws(a[["Gene symbol"]][match(rownames(m), a$ID)]))
  usar <- !is.na(gen) & gen %in% GENES
  rowsum(m[usar, ], gen[usar]) / as.vector(table(gen[usar]))
}

normalizar_cuantiles <- function(m) {
  media <- rowMeans(apply(m, 2, sort))
  q <- apply(apply(m, 2, rank), 2, function(r) (media[floor(r)] + media[ceiling(r)]) / 2)
  dimnames(q) <- dimnames(m)
  q
}

# Cohortes
# Cada una devuelve $expr (genes x tumores) y $clin (t en meses, e, edad, sexo, avanzado)

leer_tcga <- function() {
  x <- read.delim(file.path(CARPETA, "data_mrna_seq_v2_rsem.txt"), check.names = FALSE, quote = "")
  x <- x[x$Hugo_Symbol %in% GENES & !duplicated(x$Hugo_Symbol), ]
  expr <- log2(as.matrix(x[, -(1:2)]) + 1)
  rownames(expr) <- x$Hugo_Symbol
  cl <- read.delim(file.path(CARPETA, "data_clinical_patient.txt"), comment.char = "#", quote = "")
  cl <- cl[match(substr(colnames(expr), 1, 12), cl$PATIENT_ID), ]
  estadio <- toupper(cl$AJCC_PATHOLOGIC_TUMOR_STAGE)
  list(expr = expr, clin = data.frame(
    t = numero(cl$OS_MONTHS), e = numero(substr(cl$OS_STATUS, 1, 1)), edad = numero(cl$AGE), sexo = cl$SEX,
    avanzado = ifelse(is.na(estadio) | estadio == "", NA, grepl("III|IV", estadio))))
}

leer_gse14520 <- function() {
  por_plataforma <- lapply(c("GPL3921", "GPL571"), function(g)
    a_genes(matriz_geo(lineas(sprintf("GSE14520-%s_series_matrix.txt.gz", g))), g))
  expr <- cbind(por_plataforma[[1]], por_plataforma[[2]][rownames(por_plataforma[[1]]), ])
  con <- gzfile(file.path(CARPETA, "GSE14520_Extra_Supplement.txt.gz"))
  cl <- read.delim(con, check.names = FALSE)
  cl <- cl[match(colnames(expr), cl$Affy_GSM), ]
  tumor <- cl[["Tissue Type"]] %in% "Tumor"  # la serie incluye tejido no tumoral
  cl <- cl[tumor, ]
  estadio <- cl[["TNM staging"]]
  list(expr = expr[, tumor], clin = data.frame(
    t = numero(cl[["Survival months"]]), e = numero(cl[["Survival status"]]), edad = numero(cl$Age), sexo = cl$Gender,
    avanzado = ifelse(grepl("^I", estadio), grepl("^III|^IV", estadio), NA)))
}

leer_gse76427 <- function() {
  texto <- lineas("GSE76427_series_matrix.txt.gz")
  campos <- function(inicio) lapply(strsplit(grep(inicio, texto, value = TRUE), "\t"),
                                    function(v) gsub('"', "", v[-1]))
  tumor <- grepl("carcinoma", campos("^!Sample_source_name_ch1")[[1]])
  caracteristicas <- campos("^!Sample_characteristics_ch1")
  valor <- function(campo) {
    v <- rep(NA_character_, length(tumor))
    for (fila in caracteristicas) {
      es <- startsWith(fila, paste0(campo, ": "))
      v[es] <- sub(".*: ", "", fila[es])
    }
    numero(v)
  }
  expr <- a_genes(log2(pmax(normalizar_cuantiles(matriz_geo(texto)), 1)), "GPL10558")
  # Sin modelo ajustado: 23 muertes son pocas para cuatro variables
  list(expr = expr[, tumor], clin = data.frame(
    t = valor("duryears_os") * 12, e = valor("event_os"), edad = NA, sexo = NA, avanzado = NA)[tumor, ])
}

calcular_score <- function(expr, panel) {
  z <- t(scale(t(expr[intersect(panel, rownames(expr)), ])))
  colMeans(z)
}

# HR, IC 95 %, p, n y muertes de la primera variable del modelo
cox <- function(formula, d) {
  s <- summary(coxph(formula, data = d))
  c(s$conf.int[1, c(1, 3, 4)], s$coefficients[1, 5], s$n, s$nevent)
}

# Pacientes con supervivencia: score (s), score en DE (z) y grupo por la mediana (alto)
preparar <- function(cohorte, nombre_panel) {
  d <- cohorte$clin
  d$s <- calcular_score(cohorte$expr, PANELES[[nombre_panel]])
  d <- d[!is.na(d$t) & !is.na(d$e) & d$t > 0, ]
  d$z <- as.vector(scale(d$s))
  d$alto <- d$s >= median(d$s)
  d
}

analizar <- function(nombre, cohorte, nombre_panel) {
  panel <- PANELES[[nombre_panel]]
  d <- preparar(cohorte, nombre_panel)
  completos <- d[!is.na(d$avanzado) & !is.na(d$edad), ]

  por_de <- cox(Surv(t, e) ~ z, d)
  mediana <- cox(Surv(t, e) ~ alto, d)
  ajustado <- if (nrow(completos)) cox(Surv(t, e) ~ z + avanzado + I(edad >= 60) + sexo, completos) else rep(NA, 6)
  logrank <- survdiff(Surv(t, e) ~ alto, data = d)$chisq

  data.frame(
    cohorte = nombre, panel = nombre_panel, genes = sum(panel %in% rownames(cohorte$expr)),
    n = por_de[5], muertes = por_de[6],
    HR_DE = por_de[1], inf = por_de[2], sup = por_de[3], p = por_de[4],
    HR_alto_bajo = mediana[1], inf_ab = mediana[2], sup_ab = mediana[3],
    p_logrank = pchisq(logrank, 1, lower.tail = FALSE),
    C = concordance(Surv(t, e) ~ z, data = d, reverse = TRUE)$concordance,
    HR_DE_ajustado = ajustado[1], inf_aj = ajustado[2], sup_aj = ajustado[3], p_aj = ajustado[4],
    n_aj = ajustado[5], muertes_aj = ajustado[6], row.names = NULL)
}

cohortes <- list("TCGA-LIHC" = leer_tcga(), GSE14520 = leer_gse14520(), GSE76427 = leer_gse76427())
resultado <- do.call(rbind, lapply(names(cohortes), function(n)
  do.call(rbind, lapply(names(PANELES), function(p) analizar(n, cohortes[[n]], p)))))

dir.create("resultados", showWarnings = FALSE)
write.csv(resultado, "resultados/modulo_LIHC.csv", row.names = FALSE, fileEncoding = "UTF-8")

# Datos por paciente (sin identificadores) para la figura
pacientes <- do.call(rbind, lapply(names(cohortes), function(n)
  cbind(cohorte = n, preparar(cohortes[[n]], "Liu 2023")[c("t", "e", "z", "alto")])))
write.csv(pacientes, "resultados/modulo_LIHC_pacientes.csv", row.names = FALSE)

ic <- function(h, i, s) ifelse(is.na(h), "-", sprintf("%.2f (%.2f-%.2f)", h, i, s))
print(with(resultado, data.frame(cohorte, panel, genes, n, muertes, HR_por_DE = ic(HR_DE, inf, sup),
  alto_bajo = ic(HR_alto_bajo, inf_ab, sup_ab), ajustado = ic(HR_DE_ajustado, inf_aj, sup_aj))), row.names = FALSE)
