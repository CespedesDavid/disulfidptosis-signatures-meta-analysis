"""Compara los resultados con los HR usados en la revisión y con el meta-análisis hecho en R."""
import sys

import pandas as pd

from funciones import DATOS, RAIZ

TOLERANCIA = 1e-3


def comparar_hr():
    a = pd.read_csv(RAIZ / "resultados" / "hr_por_de.csv").set_index("fila")
    b = pd.read_csv(RAIZ / "referencia" / "hr_por_de.csv").set_index("fila")
    listas = pd.read_csv(DATOS / "listas_congeladas.csv", dtype={"fila_id": str})
    listas = listas[listas.analisis.str[0].isin(["F", "G"])]
    listas = listas.assign(fila=listas.fila_id.astype(int)).drop_duplicates("fila").set_index("fila")
    salida = []
    for fila, r in b.iterrows():
        x = a.loc[fila]
        if x.estado != "calculado":
            estado, dif = x.estado, None
        else:
            dif = max(abs(x.lnHR - r.lnHR), abs(x.EE - r.EE))
            igual = dif <= TOLERANCIA and x.n == r.n and x.eventos == r.eventos
            estado = "correcto" if igual else "DIFIERE"
        if fila in listas.index and max(abs(listas.yi[fila] - r.lnHR), abs(listas.sei[fila] - r.EE)) > TOLERANCIA:
            estado = "DIFIERE de la lista congelada"
        salida.append({"comprobacion": "HR por 1 DE", "elemento": f"fila {fila}: estudio {r.estudio}, {r.cohorte}",
                       "diferencia_maxima": dif, "estado": estado})
    return salida


def comparar_meta():
    a = pd.read_csv(RAIZ / "resultados" / "meta_analisis.csv").set_index("analisis")
    b = pd.read_csv(RAIZ / "referencia" / "meta_analisis_R.csv").set_index("analisis")
    salida = []
    for columna in [c for c in a.columns if c in b.columns and c != "nombre"]:
        x, y = a[columna], b[columna].reindex(a.index)
        # diferencia absoluta en los valores menores de 1 y relativa en los demás
        dif = ((x - y).abs() / y.abs().clip(lower=1)).max()
        mal = dif > TOLERANCIA or (x.isna() != y.isna()).any()
        salida.append({"comprobacion": "Meta-análisis, Python y R", "elemento": columna, "diferencia_maxima": dif,
                       "estado": "DIFIERE" if mal else "correcto"})
    return salida


def main():
    d = pd.DataFrame(comparar_hr() + comparar_meta())
    d.to_csv(RAIZ / "resultados" / "comprobaciones.csv", index=False, encoding="utf-8")
    for nombre, x in d.groupby("comprobacion", sort=False):
        bien = (x.estado == "correcto").sum()
        print(f"{nombre}: {bien} de {len(x)} correctos; diferencia máxima {x.diferencia_maxima.max():.1e}")
        if bien < len(x):
            print(x.loc[x.estado != "correcto", ["elemento", "estado", "diferencia_maxima"]].to_string(index=False))
    if d.estado.str.startswith("DIFIERE").any():
        sys.exit("\nHay resultados que no coinciden con la referencia.")
    sin = d.estado.str.startswith("sin datos").sum()
    print("\nTodo coincide con la referencia" + (f" ({sin} filas sin datos)" if sin else "") + ".")


if __name__ == "__main__":
    main()
