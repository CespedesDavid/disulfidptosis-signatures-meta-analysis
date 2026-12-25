"""Ejecuta todos los guiones en orden."""
import subprocess
import sys
from pathlib import Path

carpeta = Path(__file__).resolve().parent
(carpeta / "resultados").mkdir(exist_ok=True)
for guion in ("01_descargar_datos.py", "02_hr_por_de.py", "03_meta_analisis.py", "05_riesgos_proporcionales.py", "04_comprobar.py"):
    print(f"\n{guion}", flush=True)
    r = subprocess.run([sys.executable, str(carpeta / guion)], cwd=carpeta)
    if r.returncode and guion != "01_descargar_datos.py":
        sys.exit(f"{guion} ha terminado con errores.")
