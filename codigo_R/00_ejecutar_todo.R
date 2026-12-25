# Ejecuta todos los guiones en orden.
# Abrir codigo_R.Rproj y escribir: source("00_ejecutar_todo.R", encoding = "UTF-8")

if (!file.exists("datos/listas_congeladas.csv"))
  stop("R no está en la carpeta codigo_R. Abre el proyecto con codigo_R.Rproj y repite.")

paquetes <- c("metafor", "meta", "clubSandwich", "survival")
faltan <- paquetes[!vapply(paquetes, requireNamespace, logical(1), quietly = TRUE)]
imprescindibles <- intersect(faltan, c("metafor", "survival"))
if (length(faltan))
  message("Paquetes que faltan. Para instalarlos:\n  install.packages(c(",
          paste0('"', faltan, '"', collapse = ", "), "))")
if (length(imprescindibles))
  stop("Sin ", paste(imprescindibles, collapse = " y "), " no se puede continuar.")

dir.create("resultados", showWarnings = FALSE)
for (guion in c("01_meta_analisis.R", "02_modulo_LIHC.R", "03_comprobaciones.R",
                 "04_figura_LIHC.R", "05_figuras_meta_analisis.R", "06_figuras_PROBAST.R",
                 "07_figura_PRISMA.R", "08_ajustados.R")) {
  cat("\n", guion, "\n", sep = "")
  source(guion, local = new.env(), encoding = "UTF-8")
}

writeLines(capture.output(sessionInfo()), "resultados/versiones_R.txt")
cat("\nTerminado. Los resultados están en la carpeta 'resultados'.\n")
