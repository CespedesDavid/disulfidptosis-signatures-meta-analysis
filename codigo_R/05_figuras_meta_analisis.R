# Forest plots, análisis de sensibilidad y funnel plots (183 mm de ancho).
# Hay que ejecutar antes 01_meta_analisis.R.
#
# Marcas: † punto de corte óptimo (en Chen R 2024 y Zhang X 2025 lo deducimos nosotros, porque el
# artículo no dice qué corte usó); ‡ HR calculado con datos por paciente; § IC publicado con muy
# pocos decimales. 2024a es el estudio 3 y 2024b, el 53.

leer <- function(archivo) read.csv(archivo, encoding = "UTF-8", colClasses = c(fila_id = "character"))
resultado <- read.csv("resultados/meta_analisis.csv", encoding = "UTF-8")
rownames(resultado) <- resultado$analisis
listas <- leer("datos/listas_congeladas.csv")
etiquetas <- leer("datos/etiquetas_forest.csv")
pesos <- leer("resultados/pesos.csv")
continuos <- leer("datos/hr_continuos.csv")

clave <- function(d) paste(d$analisis, d$fila_id)
etiquetas$yi <- listas$yi[match(clave(etiquetas), clave(listas))]
etiquetas$N <- listas$N[match(clave(etiquetas), clave(listas))]
etiquetas$orden <- listas$estudio[match(clave(etiquetas), clave(listas))]
etiquetas$peso <- pesos$peso[match(clave(etiquetas), clave(pesos))]
stopifnot(!anyNA(etiquetas$peso), max(abs(log(etiquetas$HR) - etiquetas$yi)) < 1e-6)

# Funciones de dibujo
# Todo se coloca en pulgadas: x de 0 a 7.2; las filas miden 0.2
ANCHO <- 7.2; FILA <- 0.2
AZUL <- "#2B6CA3"; ROJO <- "#B5482A"; GRIS <- "#6B6B6B"; LINEA <- "#9AA5AF"; BARRA <- "#3A4A5A"
TXT <- 8 / 9; PEQ <- 7.5 / 9

source("dispositivo.R", encoding = "UTF-8", local = TRUE)
abrir <- function(nombre, alto) {
  abrir_archivo(nombre, ANCHO, alto, formato)
  par(mar = c(0, 0, 0, 0), family = "sans", xaxs = "i", yaxs = "i", lend = "butt")
  plot.new(); plot.window(c(0, ANCHO), c(0, alto))
}
cerrar <- function() invisible(dev.off())
escribir <- function(x, y, s, a_la_derecha = FALSE, ...)
  text(x, y, s, adj = c(if (a_la_derecha) 1 else 0, 0.35), cex = TXT, ...)
regla <- function(y) segments(0.08, y, ANCHO - 0.1, y, col = LINEA, lwd = 0.8)
E9 <- 1e-9  # los valores publicados que acaban en 5 (p. ej., 1.555) se redondean hacia arriba
ic <- function(h, i, s, dec = 2) sprintf("%.*f (%.*f\u2013%.*f)", dec, h + E9, dec, i + E9, dec, s + E9)
rango <- function(i, s) sprintf("%.2f\u2013%.2f", i, s)

# Convierte un HR en su posición horizontal (escala logarítmica)
escala <- function(limites, x0, x1) function(hr) x0 + (log(hr) - log(limites[1])) / diff(log(limites)) * (x1 - x0)

eje <- function(px, limites, marcas, y, titulo) {
  segments(px(limites[1]), y, px(limites[2]), y)
  segments(px(marcas), y, px(marcas), y - 0.05)
  text(px(marcas), y - 0.13, format(marcas, drop0trailing = TRUE, trim = TRUE), cex = PEQ)
  text(mean(px(limites)), y - 0.32, titulo)
}

# Forest plot con HR combinado
forest <- function(codigo, nombre, titulo, limites, marcas) {
  r <- resultado[codigo, ]
  d <- etiquetas[etiquetas$analisis == codigo, ]
  multi <- grepl("^multinivel", r$modelo)
  d <- if (multi) d[order(d$orden, d$yi), ] else d[order(d$yi), ]
  n <- nrow(d); alto <- FILA * (n + 4.6) + 0.62
  abrir(nombre, alto)
  px <- escala(limites, 3.95, 5.4)
  y <- alto - 0.42 - FILA * (seq_len(n) - 1)
  fin <- y[n] - 0.14  # línea que cierra los estudios
  yc <- fin - 0.18

  cab <- alto - 0.14
  escribir(c(0.08, 1.45, 2.12, 5.5), cab, c("Study", "Cancer", "Cohort", "HR (95% CI)"), font = 2)
  escribir(c(3.75, 7.1), cab, c("N", "Weight, %"), TRUE, font = 2)
  regla(cab - 0.13); regla(fin)

  segments(px(1), y[1] + 0.12, px(1), yc - 0.32, col = GRIS)
  segments(px(r$HR), y[1] + 0.12, px(r$HR), yc, col = ROJO, lty = 2, lwd = 0.8)
  segments(px(d$IC_inf), y, px(d$IC_sup), y, col = BARRA, lwd = 1.3)
  points(px(d$HR), y, pch = 22, bg = AZUL, col = "white", lwd = 0.5, cex = 0.6 + 0.27 * sqrt(d$peso))

  escribir(0.08, y, ifelse(duplicated(d$orden), "", d$estudio))
  escribir(1.45, y, d$tumor); escribir(2.12, y, d$cohorte)
  escribir(3.75, y, format(d$N, big.mark = ",", trim = TRUE), TRUE); escribir(5.5, y, ic(d$HR, d$IC_inf, d$IC_sup))
  escribir(7.1, y, sprintf("%.1f", d$peso), TRUE)

  # Resultado combinado e intervalo de predicción
  polygon(px(c(r$IC_inf, r$HR, r$IC_sup, r$HR)), yc + c(0, 0.07, 0, -0.07), col = ROJO, border = NA)
  segments(px(r$PI_inf), yc - FILA, px(r$PI_sup), yc - FILA, col = ROJO, lwd = 3)
  escribir(0.08, yc, paste0("Pooled HR (REML, ", if (multi) "three-level" else "Hartung\u2013Knapp", ")"), font = 2)
  escribir(5.5, yc, ic(r$HR, r$IC_inf, r$IC_sup), font = 2); escribir(7.1, yc, "100", TRUE)
  escribir(0.08, yc - FILA, "95% prediction interval"); escribir(5.5, yc - FILA, rango(r$PI_inf, r$PI_sup))
  escribir(0.08, yc - 2 * FILA, sprintf("\u03c4\u00b2 = %.3f; I\u00b2 = %.0f%%; %d HRs from %d studies", r$tau2, r$I2, r$k, r$estudios))
  eje(px, limites, marcas, 0.46, titulo)
  cerrar()
}

# HR continuos, sin combinar
forest_continuos <- function(nombre) {
  titulos <- c(principal = "Only continuous HRs reported", secundario = "Secondary (dichotomous HR also reported)")
  n <- nrow(continuos); alto <- FILA * (n + 2.6) + 0.72
  abrir(nombre, alto)
  limites <- c(0.75, 200); px <- escala(limites, 3.95, 5.5)
  cab <- alto - 0.14
  escribir(c(0.08, 1.45, 2.22, 5.65), cab, c("Study", "Cancer", "Cohort", "HR (95% CI)"), font = 2)
  escribir(3.8, cab, "N", TRUE, font = 2); regla(cab - 0.13)
  # Cada grupo lleva una fila de título
  fila <- seq_len(n) + ifelse(continuos$grupo == "principal", 1, 2)
  y <- alto - 0.42 - FILA * (fila - 1)
  for (g in names(titulos)) escribir(0.08, max(y[continuos$grupo == g]) + FILA, titulos[[g]], font = 3)
  segments(px(1), cab - 0.16, px(1), min(y) - 0.12, col = GRIS)
  segments(px(continuos$IC_inf), y, px(continuos$IC_sup), y, col = BARRA, lwd = 1.3)
  dudoso <- grepl("\u00a7", continuos$estudio)
  points(px(continuos$HR), y, pch = 22, bg = ifelse(dudoso, "white", AZUL), col = AZUL, cex = 0.95)
  escribir(0.08, y, continuos$estudio); escribir(1.45, y, continuos$tumor); escribir(2.22, y, continuos$cohorte)
  escribir(3.8, y, ifelse(is.na(continuos$N), "NR", continuos$N), TRUE)
  escribir(5.65, y, ic(continuos$HR, continuos$IC_inf, continuos$IC_sup, ifelse(continuos$HR < 1.05, 3, 2)))
  eje(px, limites, c(1, 2, 5, 10, 30, 100), 0.46, "HR per 1 unit of each score (log scale; units differ)")
  cerrar()
}

# Análisis principales y de sensibilidad
GRUPOS <- list(
  "High vs low, one HR per cohort" = c(
    C0 = "Main analysis", C1 = "All dichotomous HRs (three-level)", C2 = "No optimized cut-offs",
    C3 = "Without the calculated HR (Yi Y 2026)", C4 = "Adding Han L 2024"),
  "High vs low, external cohorts" = c(
    D0 = "Main analysis", D1 = "No optimized cut-offs", D2 = "Adding the Ewing sarcoma cohort",
    D3 = "Without the 24-patient cohort", D4 = "Cohorts of 100 patients or more*",
    D5 = "Adding gliomas of all grades (Zhou Y 2023)*", D6 = "No optimized cut-offs, no 24-patient cohort*"),
  "Per 1 SD, external cohorts" = c(
    F0 = "Main analysis", F1 = "Without Xu S 2025", F2 = "Wei Q 2023 instead of Xu X 2024",
    F3 = "Adding approximate or incomplete signatures", F4 = "Lung adenocarcinoma only",
    F5 = "Lowest HR in each shared cohort*", F6 = "Without GSE26712*"),
  "Per 1 SD, TCGA" = c(G0 = "Main analysis"))

figura_sensibilidades <- function(nombre) {
  filas <- sum(lengths(GRUPOS)) + length(GRUPOS); alto <- FILA * filas + 0.98
  abrir(nombre, alto)
  limites <- c(0.7, 6.6); px <- escala(limites, 3.3, 5.05)
  cab <- alto - 0.14
  escribir(c(0.08, 5.2), cab, c("Analysis", "HR (95% CI)"), font = 2)
  escribir(c(3.15, 7.1), cab, c("HRs", "95% prediction"), TRUE, font = 2); regla(cab - 0.13)
  segments(px(1), cab - 0.16, px(1), 0.52, col = GRIS)
  y <- alto - 0.42
  for (g in names(GRUPOS)) {
    escribir(0.08, y, g, font = 2); y <- y - FILA
    for (a in names(GRUPOS[[g]])) {
      r <- resultado[a, ]; principal <- grepl("0$", a); color <- if (principal) ROJO else AZUL
      segments(px(r$PI_inf), y, px(r$PI_sup), y, col = "#A9B4BE", lwd = 1.5)
      segments(px(r$IC_inf), y, px(r$IC_sup), y, col = color, lwd = 3.2)
      points(px(r$HR), y, pch = if (principal) 23 else 21, bg = color, col = "white", lwd = 0.7, cex = 1.15)
      escribir(0.2, y, GRUPOS[[g]][[a]]); escribir(3.15, y, r$k, TRUE)
      escribir(5.2, y, ic(r$HR, r$IC_inf, r$IC_sup)); escribir(7.1, y, rango(r$PI_inf, r$PI_sup), TRUE)
      y <- y - FILA
    }
  }
  eje(px, limites, c(1, 2, 4, 6), 0.46, "Pooled HR (log scale)")
  cerrar()
}

# Funnel plots
figura_funnel <- function(nombre) {
  abrir_archivo(nombre, ANCHO, 2.9, formato)
  par(mfrow = c(1, 3), cex = 1, mar = c(3, 3.4, 2.7, 0.6), mgp = c(1.7, 0.4, 0), tcl = -0.25, las = 1, family = "sans", bty = "l")
  paneles <- data.frame(a = c("D0", "F0", "G0"), t = c("High vs low, external", "Per 1 SD, external", "Per 1 SD, TCGA"))
  marcas <- list(c(0.5, 1, 2, 4, 8), c(0.7, 1, 1.5, 2), c(1, 1.5, 2, 3))
  for (i in 1:3) {
    d <- listas[listas$analisis == paneles$a[i], ]; r <- resultado[paneles$a[i], ]
    alto <- max(d$sei) * 1.08; lim <- range(log(r$HR) + c(-1.96, 1.96) * alto, d$yi); lim <- lim + c(-0.04, 0.04) * diff(lim)
    plot(NA, xlim = lim, ylim = c(alto, 0), xaxs = "i", yaxs = "i", axes = FALSE, xlab = "", ylab = "")
    box(); axis(2, cex.axis = PEQ); axis(1, log(marcas[[i]]), marcas[[i]], cex.axis = PEQ)
    title(xlab = "HR (log scale)", line = 1.6); if (i == 1) title(ylab = "Standard error of ln(HR)", line = 2.4)
    segments(log(r$HR), 0, log(r$HR) + c(-1.96, 1.96) * alto, alto, lty = 2, col = GRIS)
    segments(log(r$HR), 0, log(r$HR), alto, col = ROJO)
    points(d$yi, d$sei, pch = 21, bg = adjustcolor(AZUL, 0.65), col = AZUL, lwd = 0.6, cex = 1.05, xpd = NA)
    mtext(paneles$t[i], 3, line = 1.2, adj = 0)
    mtext(sprintf("Egger p = %.*f", if (r$egger_p < 0.1) 3 else 2, r$egger_p), 3, line = 0.25, adj = 0, cex = TXT)
    mtext(letters[i], 3, line = 1.2, at = lim[1] - 0.24 * diff(lim), font = 2, cex = 10 / 9)
  }
  cerrar()
}

for (formato in FORMATOS) {
  forest("C0", "fig_forest_C_dicotomicos", "HR, high vs low score (log scale)", c(0.5, 9), c(0.5, 1, 2, 4, 8))
  forest("D0", "fig_forest_D_validacion", "HR, high vs low score (log scale)", c(0.5, 30), c(0.5, 1, 2, 4, 8, 16))
  forest("F0", "fig_forest_F_por_DE", "HR per 1 SD of the score (log scale)", c(0.55, 3.6), c(0.6, 1, 2, 3))
  forest("G0", "fig_forest_G_TCGA", "HR per 1 SD of the score (log scale)", c(0.5, 4.6), c(0.5, 1, 2, 4))
  forest_continuos("fig_forest_E_continuos")
  figura_sensibilidades("fig_sensibilidades")
  figura_funnel("fig_funnel_D_F_G")
}
cat("Siete figuras guardadas en la carpeta 'resultados' (.png y .pdf).\n")
