"""El mismo meta-análisis que codigo_R/01_meta_analisis.R, programado aparte para contrastarlo.

El modelo simple es de efectos aleatorios (REML, Hartung-Knapp, predicción con t(k-1)). El multinivel tiene tres
niveles (grupo / HR) y usa t con (grupos - 1) grados de libertad; se acompaña de la varianza robusta CR2 y del
modelo simple. La prueba de Egger se hace solo en los análisis principales con 10 o más HR."""
import numpy as np
import pandas as pd
from scipy import optimize, stats

from funciones import DATOS, RAIZ

CON_EGGER = ("D0", "F0", "G0")


def varianza(v, g, entre, dentro):
    return np.diag(v + dentro) + entre * (g[:, None] == g[None, :])


def minimos_cuadrados(y, X, M):
    W = np.linalg.inv(M)
    A = np.linalg.inv(X.T @ W @ X)
    b = A @ X.T @ W @ y
    return W, A, b, y - X @ b


def reml(y, X, v, g, multinivel):
    """Varianzas entre grupos y dentro de los grupos."""
    n = 2 if multinivel else 1

    def menos_logverosimilitud(p):
        p = np.abs(p)
        M = varianza(v, g, p[0] if multinivel else 0.0, p[-1])
        W, A, _, e = minimos_cuadrados(y, X, M)
        return 0.5 * (np.linalg.slogdet(M)[1] - np.linalg.slogdet(A)[1] + e @ W @ e)

    mejor = None
    for inicio in ([0.001] * n, [0.05] * n, [0.3] * n, [0.1, 0.001][:n], [0.02, 0.1][:n]):
        r = optimize.minimize(menos_logverosimilitud, inicio, method="L-BFGS-B", bounds=[(0, 10)] * n)
        r = optimize.minimize(menos_logverosimilitud, r.x, method="Nelder-Mead",
                              options={"xatol": 1e-11, "fatol": 1e-14, "maxiter": 20000})
        if mejor is None or r.fun < mejor.fun - 1e-12:
            mejor = r
    x = np.abs(mejor.x)
    x[x < 1e-8] = 0
    return (x[0], x[1]) if multinivel else (0.0, x[0])


def i_cuadrado(v, X, tau2):
    w = np.diag(1 / v)
    P = w - w @ X @ np.linalg.inv(X.T @ w @ X) @ X.T @ w
    tipica = (len(v) - X.shape[1]) / np.trace(P)
    return 100 * tau2 / (tau2 + tipica)


def robusta_cr2(X, M, e, g):
    """Error estándar robusto CR2 y sus grados de libertad."""
    W = np.linalg.inv(M)
    A = np.linalg.inv(X.T @ W @ X)
    I_H = np.eye(len(e)) - X @ A @ X.T @ W
    filas, suma = [], 0.0
    for u in np.unique(g):
        i = np.where(g == u)[0]
        D = np.linalg.cholesky(M[np.ix_(i, i)]).T
        l, U = np.linalg.eigh(D @ (I_H[i] @ M @ I_H[i].T) @ D.T)
        ajuste = D.T @ (U @ np.diag(np.where(l > 1e-12, np.maximum(l, 1e-300) ** -0.5, 0)) @ U.T) @ D
        c = (A @ X[i].T @ W[np.ix_(i, i)] @ ajuste)[-1]
        suma += (c @ e[i]) ** 2
        filas.append(I_H[i].T @ c)
    P = np.array(filas)
    T = P @ M @ P.T
    return suma ** 0.5, np.trace(T) ** 2 / (T ** 2).sum()


def combinar(d, multinivel):
    y, v, k = d.yi.values, d.sei.values ** 2, len(d)
    g = pd.factorize(d.grupo)[0] if multinivel else np.arange(k)
    X = np.ones((k, 1))
    entre, dentro = reml(y, X, v, g, multinivel)
    M = varianza(v, g, entre, dentro)
    W, A, b, e = minimos_cuadrados(y, X, M)
    b = b[0]
    if multinivel:
        ee, gl = A[0, 0] ** 0.5, len(set(g)) - 1
    else:
        ee, gl = (A[0, 0] * (e @ W @ e) / (k - 1)) ** 0.5, k - 1
    t = stats.t.ppf(0.975, gl)
    prediccion = t * (ee ** 2 + entre + dentro) ** 0.5
    r = {"k": k, "estudios": d.estudio.nunique(), "N": int(d.N.sum()), "HR": np.exp(b),
         "IC_inf": np.exp(b - t * ee), "IC_sup": np.exp(b + t * ee), "p": 2 * stats.t.sf(abs(b / ee), gl),
         "PI_inf": np.exp(b - prediccion), "PI_sup": np.exp(b + prediccion),
         "tau2": entre + dentro, "I2": i_cuadrado(v, X, entre + dentro), "gl": gl}
    if multinivel:
        ee_r, gl_r = robusta_cr2(X, M, e, g)
        t = stats.t.ppf(0.975, gl_r)
        r |= {"CR2_inf": np.exp(b - t * ee_r), "CR2_sup": np.exp(b + t * ee_r), "CR2_gl": gl_r}
    return r


def egger(d, multinivel):
    """Regresión de ln(HR) sobre su error estándar en el mismo modelo."""
    y, v, k = d.yi.values, d.sei.values ** 2, len(d)
    g = pd.factorize(d.grupo)[0] if multinivel else np.arange(k)
    X = np.column_stack([np.ones(k), d.sei.values])
    W, A, b, e = minimos_cuadrados(y, X, varianza(v, g, *reml(y, X, v, g, multinivel)))
    gl = k - 2
    ee = A[1, 1] ** 0.5 if multinivel else (A[1, 1] * (e @ W @ e) / gl) ** 0.5
    c = stats.linregress(1 / d.sei.values, y / d.sei.values)  # versión original de Egger, sin agrupar
    return {"egger_b": b[1], "egger_gl": gl, "egger_p": 2 * stats.t.sf(abs(b[1] / ee), gl),
            "egger_clasica_p": 2 * stats.t.sf(abs(c.intercept / c.intercept_stderr), gl)}


def main():
    listas = pd.concat([pd.read_csv(DATOS / f, dtype={"fila_id": str}) for f in ("listas_congeladas.csv", "listas_posteriores.csv")])
    listas = listas.sort_values("analisis", kind="stable")
    salida = []
    for codigo, d in listas.groupby("analisis", sort=False):
        multinivel = d.modelo.iloc[0].startswith("multinivel")
        r = combinar(d, multinivel)
        if multinivel:
            s = combinar(d, False)
            r |= {"simple_HR": s["HR"], "simple_inf": s["IC_inf"], "simple_sup": s["IC_sup"]}
        if codigo in CON_EGGER:
            r |= egger(d, multinivel)
        salida.append({"analisis": codigo, "nombre": d.nombre.iloc[0]} | r)
    d = pd.DataFrame(salida)
    d.to_csv(RAIZ / "resultados" / "meta_analisis.csv", index=False, encoding="utf-8")
    print(d[["analisis", "k", "N", "HR", "IC_inf", "IC_sup", "PI_inf", "PI_sup", "I2"]].round(2).to_string(index=False))


if __name__ == "__main__":
    main()
