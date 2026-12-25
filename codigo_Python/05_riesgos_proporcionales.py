"""Prueba de riesgos proporcionales de cada HR por 1 DE (Sección 3.6).

Residuos de Schoenfeld escalados frente a los rangos de los tiempos de muerte (lifelines). Con tiempos empatados,
el p depende algo del orden de los pacientes; por eso se mira también si queda al mismo lado de 0,05."""
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import proportional_hazard_test

from cohortes import cargar
from funciones import DATOS, RAIZ, calcular_score, leer_firmas, seleccionar


def main():
    firmas = leer_firmas()
    ref = pd.read_csv(RAIZ / "referencia" / "riesgos_proporcionales.csv").set_index("fila").p
    salida = []
    for f in pd.read_csv(DATOS / "filas.csv", keep_default_na=False).itertuples():
        firma = {"score": 1} if f.clave.startswith("score_publicado") else firmas[f.estudio]
        try:
            c = cargar(f.clave)
        except FileNotFoundError:
            continue
        score, _, _ = calcular_score(c, firma, f.escala)
        d = pd.DataFrame({"x": score, "t": c.meses, "e": c.evento}).dropna()
        d = d[d.index.isin(seleccionar(c.clinica, f.seleccion)) & (d.t > 0)]
        d["x"] /= d.x.std()
        modelo = CoxPHFitter().fit(d, "t", "e")
        p = float(proportional_hazard_test(modelo, d, time_transform="rank").p_value[0])
        salida.append({"fila": f.fila, "estudio": f.estudio, "cohorte": f.cohorte, "p": p, "p_revision": ref[f.fila],
                       "mismo_lado_de_0.05": (p < 0.05) == (ref[f.fila] < 0.05)})
    d = pd.DataFrame(salida)
    d.to_csv(RAIZ / "resultados" / "riesgos_proporcionales.csv", index=False, encoding="utf-8")
    dif = (d.p - d.p_revision).abs()
    print(f"Riesgos proporcionales: {len(d)} pruebas; {(dif < 1e-3).sum()} iguales a la revisión (diferencia < 0,001) "
          f"y {d['mismo_lado_de_0.05'].sum()} al mismo lado de 0,05.")


if __name__ == "__main__":
    main()
