# Figuras de riesgo de sesgo (PROBAST), 183 mm de ancho: resumen y juicio por estudio.
# datos/probast.csv tiene los juicios de la hoja PROBAST del Supplementary Material S2.

dir.create("resultados", showWarnings = FALSE)
p <- read.csv("datos/probast.csv", encoding = "UTF-8")
juicios <- c("low", "unclear", "high")
cols <- c("D1", "D2", "D3", "D4", "global", "A1", "A2", "A3", "A_global")
stopifnot(!anyDuplicated(p$id), all(unlist(p[cols]) %in% juicios))

# Comprobación de la regla global de PROBAST
# Alto si algún dominio es alto; bajo si todos son bajos; si no, poco claro
regla_global <- function(d) apply(d, 1, function(x)
  if (any(x == "high")) "high" else if (all(x == "low")) "low" else "unclear")
stopifnot(regla_global(p[c("D1", "D2", "D3", "D4")]) == p$global,
          regla_global(p[c("A1", "A2", "A3")]) == p$A_global)

# Funciones de dibujo
ANCHO <- 7.2
COLOR <- c(low = "#2B6CA3", unclear = "#C9D0D6", high = "#B5482A")
TINTA <- c(low = "#2B6CA3", unclear = "#5A636B", high = "#B5482A")
SIGNO <- c(low = "+", unclear = "?", high = "\u2212")
LINEA <- "#9AA5AF"; TXT <- 8 / 9; PEQ <- 7.5 / 9

source("dispositivo.R", encoding = "UTF-8", local = TRUE)
abrir <- function(nombre, alto) {
  abrir_archivo(nombre, ANCHO, alto, formato)
  par(mar = c(0, 0, 0, 0), family = "sans", xaxs = "i", yaxs = "i", lend = "butt")
  plot.new(); plot.window(c(0, ANCHO), c(0, alto))
}
cerrar <- function() invisible(dev.off())

# Resumen por dominio
resumen <- function(d) sapply(cols, function(k) table(factor(d[[k]], juicios)))
grupos <- list(a = p, b = p[p$en_metaanalisis == 1, ])
titulos <- sprintf(c("Studies in the review (n = %d)", "Eligible, with a usable HR (n = %d)"),
                   vapply(grupos, nrow, 1L))
nombres <- c("Participants", "Predictors", "Outcome", "Analysis", "Overall",
             "Participants", "Predictors", "Outcome", "Overall")

figura_resumen <- function() {
  alto <- 3.35
  abrir("fig_PROBAST", alto)
  y <- alto - c(0.88 + 0.21 * 0:4, 2.27 + 0.21 * 0:3)
  text(0.08, alto - 0.66, "Risk of bias", adj = c(0, 0.5), font = 2, cex = TXT)
  text(0.08, alto - 2.05, "Concern about applicability", adj = c(0, 0.5), font = 2, cex = TXT)
  text(0.16, y, nombres, adj = c(0, 0.35), cex = TXT, font = ifelse(nombres == "Overall", 2, 1))
  for (g in 1:2) {
    x0 <- c(1.25, 4.35)[g]; largo <- 1.55
    n <- nrow(grupos[[g]]); r <- resumen(grupos[[g]])
    xc <- x0 + largo + c(0.22, 0.62, 1.02)
    text(x0 - 0.12, alto - 0.17, names(grupos)[g], font = 2, cex = 10.5 / 9, adj = c(1, 0.5))
    text(x0, alto - 0.17, titulos[g], adj = c(0, 0.5))
    points(xc, rep(alto - 0.43, 3), pch = 22, bg = COLOR, col = NA, cex = 1.3)
    text(xc, alto - 0.60, c("Low", "Unclear", "High"), cex = PEQ)
    for (i in seq_along(cols)) {
      fin <- x0 + largo * cumsum(r[, i]) / n
      rect(c(x0, fin[1:2]), y[i] - 0.065, fin, y[i] + 0.065, col = COLOR, border = NA)
      text(xc, y[i], r[, i], adj = c(0.5, 0.35), cex = TXT, col = TINTA)
    }
    marcas <- x0 + largo * c(0, 0.5, 1); base <- min(y) - 0.14
    segments(x0, base, x0 + largo, base); segments(marcas, base, marcas, base - 0.04)
    text(marcas, base - 0.11, c("0", "50", "100"), cex = PEQ)
    text(x0 + largo / 2, base - 0.26, "Studies (%)", cex = TXT)
  }
  cerrar()
}

# Juicio por estudio
figura_estudios <- function() {
  bloques <- list(p[p$en_metaanalisis == 1, ], p[p$en_metaanalisis == 0, ])
  cabeza <- c("Eligible, with a usable HR", "Other studies in the review")
  filas <- max(vapply(bloques, nrow, 1L)); FILA <- 0.19
  alto <- 0.86 + FILA * filas + 0.42
  abrir("fig_S_PROBAST_estudios", alto)
  for (b in 1:2) {
    d <- bloques[[b]]; x0 <- c(0.08, 3.78)[b]
    xs <- x0 + 1.17 + c(0:4 * 0.235, 1.36 + 0:3 * 0.235) - c(rep(0, 5), rep(0.05, 4))
    text(x0, alto - 0.13, sprintf("%s (n = %d)", cabeza[b], nrow(d)), adj = c(0, 0.5), font = 2)
    text(mean(xs[1:5]), alto - 0.38, "Risk of bias", cex = TXT)
    text(mean(xs[6:9]), alto - 0.38, "Applicability", cex = TXT)
    segments(xs[c(1, 6)] - 0.09, alto - 0.47, xs[c(5, 9)] + 0.09, alto - 0.47, col = LINEA)
    text(xs, alto - 0.58, c("D1", "D2", "D3", "D4", "All", "D1", "D2", "D3", "All"), cex = PEQ)
    yy <- alto - 0.78 - FILA * (seq_len(nrow(d)) - 1)
    text(x0, yy, d$estudio, adj = c(0, 0.35), cex = TXT)
    for (k in seq_along(cols)) {
      v <- d[[cols[k]]]
      symbols(rep(xs[k], nrow(d)), yy, circles = rep(0.074, nrow(d)), inches = FALSE, add = TRUE,
              bg = COLOR[v], fg = NA)
      text(xs[k], yy, SIGNO[v], cex = PEQ, font = 2, col = ifelse(v == "unclear", "black", "white"))
    }
  }
  # Leyenda
  yl <- 0.14; xl <- c(0.16, 0.78, 1.60)
  symbols(xl, rep(yl, 3), circles = rep(0.074, 3), inches = FALSE, add = TRUE, bg = COLOR, fg = NA)
  text(xl, yl, SIGNO, cex = PEQ, font = 2, col = c("white", "black", "white"))
  text(xl + 0.13, yl, c("Low", "Unclear", "High"), adj = c(0, 0.35), cex = PEQ)
  text(2.35, yl, "D1, participants; D2, predictors; D3, outcome; D4, analysis; All, overall judgment",
       adj = c(0, 0.35), cex = PEQ)
  cerrar()
}

for (formato in FORMATOS) {
  figura_resumen()
  figura_estudios()
}

cat("\nPROBAST, estudios por juicio\n")
for (g in 1:2) { cat("\n", titulos[g], "\n", sep = ""); print(resumen(grupos[[g]])) }
