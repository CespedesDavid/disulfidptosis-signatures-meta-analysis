# Abre el archivo de una figura, en PNG (400 ppp) o en PDF. Lo usan los guiones 04 a 07.

FORMATOS <- c("png", "pdf")

abrir_archivo <- function(nombre, ancho, alto, formato) {
  dir.create("resultados", showWarnings = FALSE)
  archivo <- file.path("resultados", paste0(nombre, ".", formato))
  if (formato == "png")
    png(archivo, width = ancho, height = alto, units = "in", res = 400, pointsize = 9, type = "cairo")
  else
    cairo_pdf(archivo, width = ancho, height = alto, pointsize = 9, family = "sans")
}
