# Diagrama de flujo PRISMA 2020 (183 mm de ancho).

# Recuentos
n <- list(pubmed = 346, scholar = 20, duplicados = 20, titulo = 226, no_recuperados = 0,
          sin_validar = 59, gen_unico = 3, otro_tema = 1, sin_score = 1,
          no_elegibles = 9, sin_HR = 6, dicotomicos = 14, continuos = 27,
          principales = 22, solo_sensibilidad = 6, sin_combinar = 13)
identificados <- n$pubmed + n$scholar
cribados <- identificados - n$duplicados
buscados <- cribados - n$titulo
evaluados <- buscados - n$no_recuperados
excluidos <- n$sin_validar + n$gen_unico + n$otro_tema + n$sin_score
revision <- evaluados - excluidos
sintesis <- revision - n$no_elegibles - n$sin_HR
stopifnot(sintesis == n$dicotomicos + n$continuos,
          sintesis == n$principales + n$solo_sensibilidad + n$sin_combinar)

# Funciones de dibujo
source("dispositivo.R", encoding = "UTF-8", local = TRUE)
ANCHO <- 7.2; ALTO <- 8.35; SUBE <- 1.05  # SUBE: hueco para la última fila
BORDE <- "#3A4A5A"; CLARO <- "#DCE8F3"
IZQ <- 0.75; ANCHO_IZQ <- 2.75; DER <- 4.1; ANCHO_DER <- 2.95; EJE <- IZQ + ANCHO_IZQ / 2

caja <- function(x, y, w, h, lineas, fondo = "white") {
  rect(x, y, x + w, y + h, col = fondo, border = BORDE, lwd = 1)
  k <- length(lineas)
  text(x + w / 2, y + h / 2 + 0.155 * ((k - 1) / 2 - (seq_len(k) - 1)), lineas, cex = 8 / 9)
}
flecha <- function(x0, y0, x1, y1) {
  segments(x0, y0, x1, y1, col = BORDE, lwd = 1)
  if (x0 == x1) polygon(x1 + c(-0.04, 0.04, 0), y1 + c(0.09, 0.09, 0), col = BORDE, border = NA)
  else          polygon(x1 - c(0.09, 0.09, 0), y1 + c(-0.04, 0.04, 0), col = BORDE, border = NA)
}
fase <- function(y0, y1, nombre) {
  rect(0.15, y0, 0.47, y1, col = CLARO, border = NA)
  text(0.31, (y0 + y1) / 2, nombre, srt = 90, font = 2)
}
con_n <- function(texto, valor) sprintf("%s (n = %d)", texto, as.integer(valor))
solo_n <- function(valor) sprintf("(n = %d)", as.integer(valor))

diagrama <- function() {
  abrir_archivo("fig_PRISMA", ANCHO, ALTO, formato)
  par(mar = c(0, 0, 0, 0), family = "sans", xaxs = "i", yaxs = "i", lend = "butt")
  plot.new(); plot.window(c(0, ANCHO), c(0.05, 0.05 + ALTO))
  fase(5.75 + SUBE, 7.2 + SUBE, "Identification"); fase(2.5 + SUBE, 5.6 + SUBE, "Screening"); fase(0.15, 2.35 + SUBE, "Included")

  caja(IZQ, 6.3 + SUBE, ANCHO_IZQ, 0.8, c(con_n("Records identified", identificados),
       con_n("PubMed", n$pubmed), con_n("Google Scholar", n$scholar)))
  caja(DER, 6.3 + SUBE, ANCHO_DER, 0.8, c("Records removed before screening", con_n("Duplicates", n$duplicados)))
  caja(IZQ, 4.95 + SUBE, ANCHO_IZQ, 0.6, c("Records screened", solo_n(cribados)))
  caja(DER, 4.95 + SUBE, ANCHO_DER, 0.6, c("Records excluded on title and abstract", solo_n(n$titulo)))
  caja(IZQ, 3.95 + SUBE, ANCHO_IZQ, 0.6, c("Reports sought for retrieval", solo_n(buscados)))
  caja(DER, 3.95 + SUBE, ANCHO_DER, 0.6, c("Reports not retrieved", solo_n(n$no_recuperados)))
  caja(IZQ, 2.8 + SUBE, ANCHO_IZQ, 0.6, c("Reports assessed for eligibility", solo_n(evaluados)))
  caja(DER, 2.5 + SUBE, ANCHO_DER, 1.2, c(con_n("Reports excluded", excluidos), "Signature not applied outside the",
       con_n("training database", n$sin_validar), con_n("Single gene, no signature", n$gen_unico),
       con_n("Disulfidptosis not the central topic", n$otro_tema), con_n("No prognostic risk score", n$sin_score)))
  caja(IZQ, 1.5 + SUBE, ANCHO_IZQ, 0.65, c("Studies included in the review", solo_n(revision)), CLARO)
  caja(DER, 1.425 + SUBE, ANCHO_DER, 0.8, c(con_n("Not eligible or no usable HR", revision - sintesis),
       con_n("No eligible external validation", n$no_elegibles), con_n("Eligible, no usable HR", n$sin_HR)))
  caja(IZQ, 1.4, ANCHO_IZQ, 0.65, c("Eligible for the meta-analysis,", con_n("with a usable HR", sintesis)), CLARO)
  caja(DER, 1.325, ANCHO_DER, 0.8, c(con_n("Not in a main pooled analysis", sintesis - n$principales),
       con_n("Only in sensitivity analyses", n$solo_sensibilidad), con_n("Not pooled", n$sin_combinar)))
  caja(IZQ, 0.25, ANCHO_IZQ, 0.65, c("Studies in the main pooled analyses", solo_n(n$principales)), CLARO)

  flecha(EJE, 6.3 + SUBE, EJE, 5.55 + SUBE); flecha(EJE, 4.95 + SUBE, EJE, 4.55 + SUBE)
  flecha(EJE, 3.95 + SUBE, EJE, 3.4 + SUBE); flecha(EJE, 2.8 + SUBE, EJE, 2.15 + SUBE)
  flecha(EJE, 1.5 + SUBE, EJE, 2.05); flecha(EJE, 1.4, EJE, 0.9)
  for (y in c(c(6.7, 5.25, 4.25, 3.1, 1.825) + SUBE, 1.725)) flecha(IZQ + ANCHO_IZQ, y, DER, y)
  invisible(dev.off())
}
for (formato in FORMATOS) diagrama()
cat("PRISMA: ", identificados, " identificados, ", evaluados, " a texto completo, ", revision,
    " en la revisión, ", sintesis, " elegibles con HR utilizable, ",
    n$principales, " en los análisis principales.\n", sep = "")
