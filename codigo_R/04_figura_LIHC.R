# Figura suplementaria de hepatocarcinoma (183 mm de ancho). Hay que ejecutar antes 02_modulo_LIHC.R.
# a-c: Kaplan-Meier por la mediana del score, con IC del 95 % y pacientes en riesgo.
# d: HR por 1 DE del score, sin ajustar y ajustado por estadio, edad y sexo.

suppressPackageStartupMessages(library(survival))

resumen <- read.csv("resultados/modulo_LIHC.csv", encoding = "UTF-8")
resumen <- resumen[resumen$panel == "Liu 2023", ]
pacientes <- read.csv("resultados/modulo_LIHC_pacientes.csv")
COHORTES <- c("TCGA-LIHC", "GSE14520", "GSE76427")
FIN <- c(72, 60, 60)  # meses dibujados; los HR usan todo el seguimiento
COLOR <- c(alto = "#08519C", bajo = "#C2510A")
TRAZO <- c(alto = 1, bajo = 2)
TXT <- 8 / 9; PEQ <- 7 / 9  # 9 pt de base; 8 y 7 pt para lo demás
ic <- function(h, i, s) sprintf("%.2f (%.2f\u2013%.2f)", h, i, s)
pval <- function(p) if (p < 0.001) "p < 0.001" else sprintf("p = %.*f", if (p < 0.1) 3 else 2, p)

banda <- function(f, color) {  # IC del 95 % en escalones
  ok <- !is.na(f$lower) & !is.na(f$upper)
  t <- f$time[ok]; n <- length(t)
  x <- c(0, rep(t, each = 2))
  bordes <- function(v) c(1, 1, rep(v[ok], each = 2))[seq_along(x)]
  polygon(c(x, rev(x)), c(bordes(f$upper), rev(bordes(f$lower))), col = adjustcolor(color, 0.15), border = NA)
}

panel_km <- function(i) {
  d <- pacientes[pacientes$cohorte == COHORTES[i], ]
  r <- resumen[resumen$cohorte == COHORTES[i], ]
  marcas <- seq(0, FIN[i], by = if (FIN[i] > 60) 24 else 12)
  plot(NA, xlim = c(0, FIN[i]), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
  curvas <- list(alto = survfit(Surv(t, e) ~ 1, data = d[d$alto, ]), bajo = survfit(Surv(t, e) ~ 1, data = d[!d$alto, ]))
  par(xpd = FALSE)
  for (g in names(curvas)) banda(curvas[[g]], COLOR[g])
  for (g in names(curvas)) {
    lines(curvas[[g]], conf.int = FALSE, col = COLOR[g], lty = TRAZO[g], lwd = 1.6)
    cen <- summary(curvas[[g]], censored = TRUE); k <- cen$n.censor > 0
    segments(cen$time[k], cen$surv[k] - 0.015, cen$time[k], cen$surv[k] + 0.015, col = COLOR[g], lwd = 0.5)
  }
  par(xpd = NA)
  axis(1, at = marcas, cex.axis = PEQ, lwd = 0.7, tcl = -0.25, mgp = c(1.6, 0.35, 0))
  axis(2, at = seq(0, 1, 0.25), labels = c("0", "0.25", "0.50", "0.75", "1"), las = 1, cex.axis = PEQ, lwd = 0.7, tcl = -0.25, mgp = c(2, 0.45, 0))
  mtext("Months", 1, line = 1.35, cex = TXT * par("cex"))
  if (i == 1) mtext("Overall survival", 2, line = 2.3, cex = par("cex"))
  mtext(COHORTES[i], 3, line = 1.15, adj = 0, cex = par("cex"))
  mtext(sprintf("n = %d, %d deaths", r$n, r$muertes), 3, line = 0.2, adj = 0, cex = TXT * par("cex"))
  mtext(letters[i], 3, line = 1.15, at = -0.2 * FIN[i], font = 2, cex = 10 / 9 * par("cex"))
  text(0.04 * FIN[i], c(0.23, 0.145, 0.06), adj = c(0, 0.35), cex = TXT,
       c("High vs low score", paste("HR", ic(r$HR_alto_bajo, r$inf_ab, r$sup_ab)), paste("Log-rank", pval(r$p_logrank))))
  # Pacientes en riesgo
  mtext(if (i == 1) "At risk" else "", 1, line = 2.6, at = -0.2 * FIN[i], adj = 0, cex = PEQ * par("cex"))
  for (g in names(curvas)) {
    linea <- c(alto = 3.5, bajo = 4.4)[g]
    n <- vapply(marcas, function(m) sum(d$t >= m & d$alto == (g == "alto")), numeric(1))
    mtext(n, 1, line = linea, at = marcas, cex = PEQ * par("cex"), col = COLOR[g])
    mtext(c(alto = "High", bajo = "Low")[g], 1, line = linea, at = -0.2 * FIN[i], adj = 0, cex = PEQ * par("cex"), col = COLOR[g])
  }
}

panel_hr <- function() {
  filas <- do.call(rbind, lapply(COHORTES, function(n) {
    r <- resumen[resumen$cohorte == n, ]
    rbind(data.frame(cohorte = n, modelo = "Unadjusted", n = r$n, m = r$muertes, h = r$HR_DE, i = r$inf, s = r$sup),
          if (!is.na(r$HR_DE_ajustado)) data.frame(cohorte = n, modelo = "Adjusted", n = r$n_aj, m = r$muertes_aj,
                                                   h = r$HR_DE_ajustado, i = r$inf_aj, s = r$sup_aj))
  }))
  y <- rev(seq_len(nrow(filas)))
  plot(NA, xlim = log(c(0.13, 6.2)), ylim = c(0.4, nrow(filas) + 1.2), axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
  segments(0, 0.4, 0, nrow(filas) + 0.5, lty = 3, col = "grey40")
  segments(log(filas$i), y, log(filas$s), y, lwd = 1.4)
  points(log(filas$h), y, pch = ifelse(filas$modelo == "Adjusted", 21, 22), bg = ifelse(filas$modelo == "Adjusted", "white", "black"), cex = 1.2)
  marcas <- c(0.7, 1, 1.5, 2)
  axis(1, at = log(marcas), labels = marcas, cex.axis = PEQ, lwd = 0.7, tcl = -0.25, mgp = c(1.6, 0.35, 0))
  mtext("HR per 1 SD of the score", 1, line = 1.45, at = log(1.2), cex = TXT * par("cex"))
  col <- log(c(0.135, 0.245, 0.43, 2.75)); cab <- nrow(filas) + 0.95
  text(col, cab, c("Cohort", "Model", "n (deaths)", "HR (95% CI)"), adj = c(0, 0.35), cex = TXT, font = 2)
  text(col[1], y, ifelse(duplicated(filas$cohorte), "", filas$cohorte), adj = c(0, 0.35), cex = TXT)
  text(col[2], y, filas$modelo, adj = c(0, 0.35), cex = TXT)
  text(col[3], y, sprintf("%d (%d)", filas$n, filas$m), adj = c(0, 0.35), cex = TXT)
  text(col[4], y, ic(filas$h, filas$i, filas$s), adj = c(0, 0.35), cex = TXT)
  mtext("d", 3, line = 0.1, at = log(0.13), adj = 0, font = 2, cex = 10 / 9 * par("cex"))
}

source("dispositivo.R", encoding = "UTF-8", local = TRUE)
for (formato in FORMATOS) {
  abrir_archivo("fig_S_LIHC", 7.2, 5.6, formato)
  layout(matrix(c(1, 2, 3, 4, 4, 4, 5, 5, 5), 3, byrow = TRUE), heights = c(3.35, 0.25, 2.0))
  par(cex = 1, family = "sans", oma = c(0, 0, 0, 0))
  par(mar = c(5.6, 3.6, 2.6, 0.7)); for (i in 1:3) panel_km(i)
  par(mar = c(0, 0, 0, 0)); plot.new()
  legend("center", c("High score", "Low score"), col = COLOR, lty = TRAZO, lwd = 1.6, horiz = TRUE, bty = "n", cex = TXT, seg.len = 3)
  par(mar = c(2.8, 1.2, 1.4, 0.7)); panel_hr()
  invisible(dev.off())
}
cat("Figura guardada en resultados/fig_S_LIHC (.png y .pdf)\n")
