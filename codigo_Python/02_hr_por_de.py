"""HR por 1 desviación estándar del score de cada firma, en cohortes externas y en TCGA.

Cox univariado con expresión en log2, un valor por gen (la sonda de mayor media) y por paciente, y seguimiento
mayor de 0. Se usan los coeficientes de cada artículo, sin reajustarlos."""
import pandas as pd

from cohortes import cargar
from funciones import DATOS, RAIZ, calcular_score, hr_por_de, leer_firmas, seleccionar


def main():
    firmas = leer_firmas()
    filas = pd.read_csv(DATOS / "filas.csv", keep_default_na=False)
    salida = []
    for f in filas.itertuples():
        base = {"fila": f.fila, "estudio": f.estudio, "cohorte": f.cohorte}
        firma = {"score": 1} if f.clave.startswith("score_publicado") else firmas[f.estudio]
        try:
            c = cargar(f.clave)
        except FileNotFoundError as e:
            salida.append(base | {"estado": f"sin datos: {str(e.filename).split('/')[-1]}"})
            continue
        score, usadas, faltan = calcular_score(c, firma, f.escala)
        r = hr_por_de(score, c.meses, c.evento, seleccionar(c.clinica, f.seleccion))
        salida.append(base | {"desenlace": c.desenlace} | r | {
            "genes_usados": f"{len(usadas)} de {len(firma)}", "genes_que_faltan": "; ".join(faltan),
            "sondas": "" if c.sondas is None else "; ".join(usadas), "estado": "calculado"})
        print(f"{f.fila:>4}  estudio {f.estudio:<3} {f.cohorte:<24} HR {r['HR']:.2f} ({r['IC_inf']:.2f}-{r['IC_sup']:.2f}), n = {r['n']}", flush=True)
    d = pd.DataFrame(salida)
    d.to_csv(RAIZ / "resultados" / "hr_por_de.csv", index=False, encoding="utf-8")
    sin = d[d.estado != "calculado"]
    print(f"\nCalculados {len(d) - len(sin)} de {len(d)} HR.")
    if len(sin):
        print("Sin datos:\n" + sin[["fila", "estudio", "cohorte", "estado"]].to_string(index=False))


if __name__ == "__main__":
    main()
