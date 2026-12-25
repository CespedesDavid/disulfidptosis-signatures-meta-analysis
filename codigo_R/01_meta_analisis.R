# HR combinados: análisis principales y de sensibilidad.
# Lee datos/listas_congeladas.csv (HR fijados antes de combinar) y datos/listas_posteriores.csv
# (D4 a D6, F5 y F6, añadidos con los resultados ya vistos).
# Guarda resultados/meta_analisis.csv y resultados/pesos.csv (peso de cada HR, para las figuras).
#
# Modelo simple: efectos aleatorios sobre ln(HR), REML, IC de Hartung-Knapp, predicción con t(k-1).
# Modelo multinivel: tres niveles (grupo / HR), REML, t con (grupos - 1) grados de libertad.
# El grupo es el estudio en D y F, y la cohorte de pacientes en C1.

suppressPackageStartupMessages(library(metafor))
hay_club <- requireNamespace("clubSandwich", quietly = TRUE)
hay_meta <- requireNamespace("meta", quietly = TRUE)

CONTROL_SIMPLE <- list(threshold = 1e-10, maxiter = 1000)
CONTROL_MULTI <- list(optimizer = "nlminb", rel.tol = 1e-10)
CON_EGGER <- c("D0", "F0", "G0")  # análisis principales con 10 HR o más

ajustar_simple <- function(d, moderador = ~ 1)
  rma(yi, vi, mods = moderador, data = d, method = "REML", test = "knha", control = CONTROL_SIMPLE)

ajustar_multinivel <- function(d, moderador = ~ 1)
  rma.mv(yi, vi, mods = moderador, random = ~ 1 | grupo/fila_id, data = d,
         method = "REML", test = "t", dfs = "contain", control = CONTROL_MULTI)

# I2 del modelo multinivel (varianza entre HR frente a la varianza de muestreo típica)
i2_multinivel <- function(m, d) {
  W <- diag(1 / d$vi)
  X <- model.matrix(m)
  P <- W - W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W
  100 * sum(m$sigma2) / (sum(m$sigma2) + (m$k - m$p) / sum(diag(P)))
}

# Varianza robusta CR2 con grados de libertad de Satterthwaite
ic_robusto <- function(m, d) {
  if (!hay_club) return(c(NA, NA, NA))
  cr <- clubSandwich::conf_int(m, vcov = "CR2", cluster = d$grupo, test = "Satterthwaite")
  c(exp(cr$CI_L), exp(cr$CI_U), cr$df)
}

# Repetición con el paquete meta. En el multinivel, meta usa (número de HR - 1) grados
# de libertad y su IC sale algo más estrecho; se informa el de metafor.
repetir_con_meta <- function(d, multi) {
  if (!hay_meta) return(c(NA, NA, NA, NA))
  comunes <- list(TE = d$yi, seTE = d$sei, studlab = d$fila_id, sm = "HR", method.tau = "REML",
                  method.random.ci = "HK", adhoc.hakn.ci = "", common = FALSE)
  propios <- if (multi) list(cluster = d$grupo, control = CONTROL_MULTI) else list(control = CONTROL_SIMPLE)
  g <- suppressWarnings(do.call(meta::metagen, c(comunes, propios)))
  c(exp(c(g$TE.random, g$lower.random, g$upper.random)), sum(g$tau2))
}

analizar <- function(d) {
  codigo <- d$analisis[1]
  multi <- grepl("^multinivel", d$modelo[1])
  s <- ajustar_simple(d)
  m <- if (multi) ajustar_multinivel(d) else s
  p <- predict(m, transf = exp)

  r <- data.frame(
    analisis = codigo, nombre = d$nombre[1], modelo = d$modelo[1],
    k = nrow(d), estudios = length(unique(d$estudio)), N = sum(d$N),
    HR = p$pred, IC_inf = p$ci.lb, IC_sup = p$ci.ub, p = m$pval[1],
    PI_inf = p$pi.lb, PI_sup = p$pi.ub,
    tau2 = if (multi) sum(m$sigma2) else m$tau2,
    I2 = if (multi) i2_multinivel(m, d) else m$I2,
    gl = if (multi) m$ddf[1] else m$k - 1)

  robusto <- if (multi) ic_robusto(m, d) else c(NA, NA, NA)
  r[c("CR2_inf", "CR2_sup", "CR2_gl")] <- as.list(robusto)
  r[c("simple_HR", "simple_inf", "simple_sup")] <-
    if (multi) as.list(exp(c(s$b[1], s$ci.lb, s$ci.ub))) else list(NA, NA, NA)

  # Asimetría del funnel plot: ln(HR) sobre su error estándar (Egger), en el mismo modelo
  # egger_clasica_p: versión original, ln(HR)/EE sobre 1/EE sin ponderar ni agrupar
  r[c("egger_b", "egger_p", "egger_gl", "egger_clasica_p")] <- list(NA, NA, NA, NA)
  if (codigo %in% CON_EGGER) {
    e <- if (multi) ajustar_multinivel(d, ~ sei) else ajustar_simple(d, ~ sei)
    r[c("egger_b", "egger_p", "egger_gl")] <- list(e$b[2], e$pval[2], if (multi) e$ddf[2] else e$k - 2)
    r$egger_clasica_p <- summary(lm(I(yi / sei) ~ I(1 / sei), data = d))$coefficients[1, 4]
  }

  r[c("meta_HR", "meta_inf", "meta_sup", "meta_tau2")] <- as.list(repetir_con_meta(d, multi))
  r
}

# Peso de cada HR (%) en los análisis principales
pesos <- function(d) {
  w <- if (grepl("^multinivel", d$modelo[1])) weights(ajustar_multinivel(d), type = "rowsum") else weights(ajustar_simple(d))
  data.frame(analisis = d$analisis, fila_id = d$fila_id, peso = as.numeric(w))
}

leer_lista <- function(f) read.csv(file.path("datos", f), colClasses = c(fila_id = "character"), encoding = "UTF-8")
listas <- rbind(leer_lista("listas_congeladas.csv"), leer_lista("listas_posteriores.csv"))
listas <- listas[order(listas$analisis), ]
listas$vi <- listas$sei^2
codigos <- unique(listas$analisis)
resultado <- do.call(rbind, lapply(codigos, function(a) analizar(listas[listas$analisis == a, ])))

dir.create("resultados", showWarnings = FALSE)
write.csv(resultado, "resultados/meta_analisis.csv", row.names = FALSE, fileEncoding = "UTF-8")
principales <- c("C0", "D0", "F0", "G0")
write.csv(do.call(rbind, lapply(principales, function(a) pesos(listas[listas$analisis == a, ]))),
          "resultados/pesos.csv", row.names = FALSE)

f <- function(x) formatC(as.numeric(x), format = "f", digits = 2)
print(with(resultado, data.frame(
  analisis, k, estudios,
  HR = paste0(f(HR), " (", f(IC_inf), "-", f(IC_sup), ")"),
  prediccion = paste0(f(PI_inf), "-", f(PI_sup)),
  tau2 = round(tau2, 3), I2 = round(I2))), row.names = FALSE)
if (!hay_club) message("Aviso: sin clubSandwich no se calcula la varianza robusta CR2.")
if (!hay_meta) message("Aviso: sin meta no se hace la repetición con ese paquete.")
