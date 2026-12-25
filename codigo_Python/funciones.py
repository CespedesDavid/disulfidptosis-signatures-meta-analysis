"""Funciones comunes: lectura de datos públicos, score de cada firma y regresión de Cox."""
import gzip
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

RAIZ = Path(__file__).resolve().parent
DATOS = RAIZ / "datos"
DESCARGAS = DATOS / "descargados"
MANUALES = DATOS / "manuales"

# Símbolos antiguos con los que un gen puede figurar en los datos
ALIAS = {
    "SEPT10": {"SEPTIN10"}, "TMX4": {"TXNDC13"}, "ERO1A": {"ERO1L"}, "SLC35G2": {"TMEM22"},
    "FAM219B": {"C15orf17"}, "LARGE2": {"GYLTL1B"}, "SDE2": {"C1orf55"},
    "ACKR3": {"CXCR7"}, "TLDC2": {"C20orf118"},
}
# ICGC BOCA-FR identifica los genes por su código de Ensembl
ENSEMBL = {"ENSG00000151012": "SLC7A11", "ENSG00000163902": "RPN1", "ENSG00000104812": "GYS1"}


def nombres(gen):
    return {gen} | ALIAS.get(gen, set())


def leer_firmas():
    """{estudio: {gen: coeficiente}}"""
    tabla = pd.read_csv(DATOS / "firmas.csv")
    return {n: dict(zip(d.gen, d.coeficiente)) for n, d in tabla.groupby("estudio")}


def genes_de_las_firmas():
    return set().union(*(nombres(g) for firma in leer_firmas().values() for g in firma))


def num(x):
    return pd.to_numeric(x, errors="coerce")


def abrir(ruta):
    return gzip.open(ruta, "rt", errors="replace") if str(ruta).endswith(".gz") else open(ruta, errors="replace")


# Lectura de GEO
def leer_serie(ruta, sondas=None):
    """Expresión (muestras x sondas) y datos clínicos de una series_matrix de GEO."""
    muestras, titulos, clinica, valores = [], [], {}, {}
    with abrir(ruta) as f:
        for linea in f:
            v = [z.strip('"') for z in linea.rstrip("\n").split("\t")]
            if v[0] == "!Sample_title":
                titulos = v[1:]
            elif v[0] == "!Sample_geo_accession":
                muestras = v[1:]
            elif v[0].startswith("!Sample_characteristics"):
                for m, texto in zip(muestras, v[1:]):
                    if ": " in texto:
                        campo, valor = texto.split(": ", 1)
                        clinica.setdefault(m, {}).setdefault(campo, valor)
            elif v[0] == "!series_matrix_table_begin":
                break
        columnas = [z.strip('"\n') for z in next(f).split("\t")[1:]]
        for linea in f:
            if linea.startswith("!"):
                break
            sonda = linea[:linea.find("\t")].strip('"')
            if sondas is None or sonda in sondas:
                valores[sonda] = [float(z) if z.strip().strip('"') not in ("", "null", "NA") else np.nan
                                  for z in linea.rstrip("\n").split("\t")[1:]]
    clinica = pd.DataFrame(clinica).T.reindex(muestras)
    clinica["titulo"] = titulos
    return pd.DataFrame(valores, index=columnas), clinica


def leer_plataforma(gpl):
    """{sonda: símbolos de gen} de la tabla de anotación de una plataforma."""
    posibles = ("Gene symbol", "GeneSymbol", "Gene Symbol", "Gene.Symbol", "ORF")
    mapa = {}
    with abrir(DESCARGAS / "geo" / f"{gpl}.annot.gz") as f:
        for linea in f:
            if linea.startswith("!platform_table_begin"):
                break
        cabecera = next(f).rstrip("\n").split("\t")
        i = cabecera.index(next(c for c in posibles if c in cabecera))
        for linea in f:
            if linea.startswith("!platform_table_end"):
                break
            v = linea.rstrip("\n").split("\t")
            if len(v) > i:
                mapa[v[0]] = {z.strip() for z in re.split(r"///|;|,| // ", v[i]) if z.strip()}
    return mapa


# Score
@dataclass
class Cohorte:
    X: pd.DataFrame  # expresión: pacientes o muestras x sondas (o genes)
    meses: pd.Series
    evento: pd.Series
    clinica: pd.DataFrame
    sondas: dict = None  # {sonda: genes}; None si ya hay un valor por gen
    desenlace: str = "OS"
    paciente: pd.Series = None  # si hay varias muestras por paciente, se promedia su score


ESCALAS = {
    "depositada": lambda X: X,
    "log2(x+1)": lambda X: np.log2(X.clip(lower=0) + 1),
    "log2(max(x,1))": lambda X: np.log2(X.clip(lower=1)),
    "log2(max(x,0.01))": lambda X: np.log2(X.clip(lower=0.01)),
    "signo invertido": lambda X: -X,
}


def calcular_score(cohorte, firma, escala):
    """Suma de coeficiente x expresión. Con varias sondas por gen se usa la de mayor media,
    con preferencia por las que solo corresponden a ese gen. Un gen sin sonda se omite."""
    X = ESCALAS[escala](cohorte.X)
    score, usadas, faltan = 0, [], []
    for gen, coeficiente in firma.items():
        if cohorte.sondas is None:
            candidatas = [c for c in X.columns if c in nombres(gen)]
        else:
            todas = [s for s in X.columns if cohorte.sondas.get(s, set()) & nombres(gen)]
            candidatas = [s for s in todas if len(cohorte.sondas[s]) == 1] or todas
        if not candidatas:
            faltan.append(gen)
            continue
        sonda = X[candidatas].mean().idxmax()
        usadas.append(gen if sonda == gen else f"{gen} {sonda}")
        score = score + coeficiente * X[sonda]
    if cohorte.paciente is not None:
        score = score.groupby(cohorte.paciente).mean()
    return score, usadas, faltan


def seleccionar(clinica, regla):
    """Pacientes que cumplen 'columna=valor|valor'; sin regla, todos."""
    if not isinstance(regla, str) or not regla:
        return clinica.index
    columna, valores = regla.split("=", 1)
    return clinica.index[clinica[columna].isin(valores.split("|"))]


# Cox
def cox(t, e, x):
    """Regresión de Cox con una variable (empates de Efron). Devuelve ln(HR) y su error estándar."""
    t, e, x = (np.asarray(v, float) for v in (t, e, x))
    orden = np.argsort(t)
    t, e, x = t[orden], e[orden], x[orden] - x.mean()
    tiempos, grupo = np.unique(t[e == 1], return_inverse=True)
    primero = np.searchsorted(t, tiempos)  # inicio del grupo en riesgo
    muertes = np.bincount(grupo)
    xm = x[e == 1]
    b = 0.0
    for _ in range(100):
        r = np.exp(b * x)
        riesgo = [np.cumsum((r * x**k)[::-1])[::-1][primero] for k in range(3)]
        propio = [np.bincount(grupo, np.exp(b * xm) * xm**k) for k in range(3)]
        g, H = xm.sum(), 0.0
        for l in range(muertes.max()):
            i = muertes > l
            q = l / muertes[i]
            a0, a1, a2 = (riesgo[k][i] - q * propio[k][i] for k in range(3))
            g -= (a1 / a0).sum()
            H += (a2 / a0 - (a1 / a0) ** 2).sum()
        paso = np.clip(g / H, -1, 1)
        b += paso
        if abs(paso) < 1e-10:
            break
    return b, H ** -0.5


def hr_por_de(score, meses, evento, pacientes=None):
    """HR por 1 desviación estándar del score, con los pacientes de seguimiento mayor de 0."""
    d = pd.DataFrame({"score": score, "meses": meses, "evento": evento}).dropna()
    if pacientes is not None:
        d = d[d.index.isin(pacientes)]
    d = d[d.meses > 0]
    b, ee = cox(d.meses, d.evento, d.score / d.score.std())
    return {"n": len(d), "eventos": int(d.evento.sum()), "lnHR": b, "EE": ee, "HR": np.exp(b),
            "IC_inf": np.exp(b - 1.96 * ee), "IC_sup": np.exp(b + 1.96 * ee)}
