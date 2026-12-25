# HR ajustados frente a sin ajustar, en C0 y D0.
# Comparación añadida con los resultados ya vistos (Supplementary Methods, punto 13).

suppressPackageStartupMessages(library(metafor))
leer <- function(f) read.csv(file.path("datos", f), colClasses = c(fila_id = "character"), encoding = "UTF-8")
d <- merge(leer("listas_congeladas.csv"), leer("ajuste.csv"), by = c("analisis", "fila_id"))
d$vi <- d$sei^2

ajustar <- function(x, multi, mod = ~ 1)
  if (multi) rma.mv(yi, vi, mods = mod, random = ~ 1 | grupo/fila_id, data = x, method = "REML", test = "t", dfs = "contain") else
    rma(yi, vi, mods = mod, data = x, method = "REML", test = "knha")

salida <- do.call(rbind, lapply(c("C0", "D0"), function(a) {
  x <- d[d$analisis == a, ]; multi <- a == "D0"
  p <- ajustar(x, multi, ~ ajustado)$pval[2]
  do.call(rbind, lapply(1:0, function(k) {
    m <- predict(ajustar(x[x$ajustado == k, ], multi), transf = exp)
    data.frame(analisis = a, ajustado = k, HR_n = sum(x$ajustado == k), HR = m$pred, IC_inf = m$ci.lb, IC_sup = m$ci.ub, p_diferencia = p)
  }))
}))
dir.create("resultados", showWarnings = FALSE)
write.csv(salida, "resultados/ajustados.csv", row.names = FALSE)
print(salida, digits = 3, row.names = FALSE)
