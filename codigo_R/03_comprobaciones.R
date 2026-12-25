# Compara los resultados con los de referencia:
# el mismo meta-análisis hecho en Python y el análisis de hepatocarcinoma del 23/12/2026.
# Guarda resultados/comprobaciones.csv.

TOLERANCIA <- 1e-3

comparar <- function(archivo, referencia, claves, columnas) {
  a <- read.csv(archivo, encoding = "UTF-8")
  b <- read.csv(referencia, encoding = "UTF-8")
  mismas_filas <- identical(do.call(paste, a[claves]), do.call(paste, b[claves]))
  do.call(rbind, lapply(columnas, function(col) {
    x <- as.numeric(a[[col]]); y <- as.numeric(b[[col]])
    calculado <- any(!is.na(x))
    dif <- if (mismas_filas && calculado) max(abs(x - y), na.rm = TRUE) else NA
    estado <- if (!mismas_filas) "DIFIERE" else if (!calculado) "sin calcular"
              else if (any(is.na(x) != is.na(y)) || dif > TOLERANCIA) "DIFIERE" else "correcto"
    data.frame(archivo = basename(archivo), columna = col, diferencia_maxima = signif(dif, 2), estado = estado)
  }))
}

comprobaciones <- rbind(
  comparar("resultados/meta_analisis.csv", "referencia/meta_analisis_python.csv", "analisis",
           c("k", "N", "HR", "IC_inf", "IC_sup", "PI_inf", "PI_sup", "tau2", "I2", "CR2_inf", "CR2_sup",
             "simple_HR", "simple_inf", "simple_sup", "egger_b", "egger_p", "egger_clasica_p")),
  comparar("resultados/modulo_LIHC.csv", "referencia/modulo_LIHC.csv", c("cohorte", "panel"),
           c("n", "muertes", "HR_DE", "inf", "sup", "p", "HR_alto_bajo", "p_logrank", "C", "HR_DE_ajustado",
             "inf_aj", "sup_aj")))

write.csv(comprobaciones, "resultados/comprobaciones.csv", row.names = FALSE, fileEncoding = "UTF-8")
print(comprobaciones, row.names = FALSE)

mal <- sum(comprobaciones$estado == "DIFIERE"); sin <- sum(comprobaciones$estado == "sin calcular")
if (mal) warning(mal, " columnas no coinciden con la referencia: revisa la tabla.", call. = FALSE) else
  cat("\nTodo coincide con la referencia", if (sin) paste0(" (", sin, " columnas sin calcular: falta clubSandwich)"), ".\n", sep = "")
