"""Descarga los datos públicos de GEO, cBioPortal, ArrayExpress e ICGC (unos 2 GB).

Se puede repetir: solo baja lo que falte. De cBioPortal e ICGC se guardan solo los genes de las firmas."""
import gzip
import json
import re
import shutil
import sys
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor

from funciones import DESCARGAS, ENSEMBL, MANUALES, genes_de_las_firmas

GENES = genes_de_las_firmas()
GEO = "https://ftp.ncbi.nlm.nih.gov/geo"
DATAHUB = "https://media.githubusercontent.com/media/cBioPortal/datahub/master/public"
CBIOPORTAL = "https://www.cbioportal.org/api/studies"
ICGC = "https://object.genomeinformatics.org/icgc25k-open"
ARRAYEXPRESS = "https://www.ebi.ac.uk/biostudies/files/E-MTAB-1980"

SERIES = """GSE13213 GSE13507 GSE13876 GSE17118 GSE26712 GSE26939 GSE29013 GSE29609 GSE30219 GSE31210 GSE3141
GSE32548 GSE32894 GSE37745 GSE39582 GSE41271 GSE50081 GSE52903 GSE65904 GSE68465 GSE72094 GSE74187 GSE76427
GSE84433 GSE84437 GSE103479 GSE13041-GPL570 GSE17538-GPL570 GSE14520-GPL3921 GSE14520-GPL571""".split()
PLATAFORMAS = "GPL96 GPL570 GPL571 GPL1708 GPL3921 GPL6102 GPL6244 GPL6480 GPL6884 GPL6947 GPL10558".split()
# Plataformas sin archivo .annot: su tabla se toma del archivo SOFT de la serie
PLATAFORMAS_SOFT = {"GPL7759": "GSE13876", "GPL9053": "GSE26939", "GPL15048": "GSE72094", "GPL23985": "GSE103479"}
TUMORES = "blca brca cesc coadread esca gbm kirc lgg lihc luad lusc ov sarc skcm stad".split()


def abrir(url, intentos=8):
    for i in range(intentos):
        try:
            return urllib.request.urlopen(url, timeout=300)
        except Exception as e:
            error = e
            if getattr(e, "code", None) == 404:
                break
            time.sleep(3 * (i + 1))
    raise RuntimeError(f"{url}: {error}")


def guardar(url, destino):
    """Descarga a un archivo temporal y lo renombra al terminar, para no dejar archivos a medias."""
    if destino.exists():
        return
    destino.parent.mkdir(parents=True, exist_ok=True)
    temporal = destino.with_name(destino.name + ".parcial")
    with abrir(url) as r, open(temporal, "wb") as f:
        shutil.copyfileobj(r, f)
    temporal.replace(destino)
    print("  ", destino.parent.name, destino.name, flush=True)


def carpeta_geo(codigo):
    return re.sub(r"\d{1,3}$", "nnn", codigo)


def tabla_de_plataforma(entrada, destino):
    """Copia la tabla de la plataforma de un archivo SOFT y deja de leer al terminarla."""
    temporal = destino.with_name(destino.name + ".parcial")
    dentro = False
    with gzip.open(entrada, "rt", errors="replace") as f, gzip.open(temporal, "wt") as g:
        for linea in f:
            dentro = dentro or linea.startswith("!platform_table_begin")
            if dentro:
                g.write(linea)
            if linea.startswith("!platform_table_end"):
                break
    temporal.replace(destino)


def bajar_geo():
    d = DESCARGAS / "geo"
    d.mkdir(parents=True, exist_ok=True)
    for s in SERIES:
        serie = s.split("-")[0]
        guardar(f"{GEO}/series/{carpeta_geo(serie)}/{serie}/matrix/{s}_series_matrix.txt.gz", d / f"{s}_series_matrix.txt.gz")
    guardar(f"{GEO}/series/GSE14nnn/GSE14520/suppl/GSE14520_Extra_Supplement.txt.gz", d / "GSE14520_Extra_Supplement.txt.gz")
    for p in PLATAFORMAS:
        guardar(f"{GEO}/platforms/{carpeta_geo(p)}/{p}/annot/{p}.annot.gz", d / f"{p}.annot.gz")
    for p, s in PLATAFORMAS_SOFT.items():
        if not (d / f"{p}.annot.gz").exists():
            with abrir(f"{GEO}/series/{carpeta_geo(s)}/{s}/soft/{s}_family.soft.gz") as r:
                tabla_de_plataforma(r, d / f"{p}.annot.gz")
            print("  ", f"{p}.annot.gz", flush=True)


def clinica_cbioportal(estudio, destino):
    """Clínica del datahub; si allí falta (ocurría con GBM, LUSC y OV en diciembre de 2026), de la API."""
    if destino.exists():
        return
    try:
        with abrir(f"{DATAHUB}/{estudio}/data_clinical_patient.txt") as r:
            texto = r.read().decode()
    except RuntimeError:
        texto = ""
    if "PATIENT_ID" not in texto:
        with abrir(f"{CBIOPORTAL}/{estudio}/clinical-data?clinicalDataType=PATIENT&pageSize=1000000") as r:
            datos = json.load(r)
        pacientes = {}
        for x in datos:
            pacientes.setdefault(x["patientId"], {})[x["clinicalAttributeId"]] = x["value"]
        campos = sorted({k for v in pacientes.values() for k in v})
        filas = [["PATIENT_ID"] + campos] + [[p] + [v.get(k, "") for k in campos] for p, v in pacientes.items()]
        texto = "\n".join("\t".join(f) for f in filas) + "\n"
    destino.write_text(texto, encoding="utf-8")
    print("  ", estudio, destino.name, flush=True)


def expresion_cbioportal(estudio, archivo, destino):
    if destino.exists():
        return
    temporal = destino.with_name(destino.name + ".parcial")
    with abrir(f"{DATAHUB}/{estudio}/{archivo}") as r, open(temporal, "wb") as f:
        for i, linea in enumerate(r):
            if i == 0 or linea.split(b"\t", 1)[0].decode() in GENES:
                f.write(linea)
    temporal.replace(destino)
    print("  ", estudio, destino.name, flush=True)


def bajar_cbioportal():
    d = DESCARGAS / "cbioportal"
    estudios = {f"{t}_tcga_pan_can_atlas_2018": "data_mrna_seq_v2_rsem.txt" for t in TUMORES}
    estudios |= {"brca_metabric": "data_mrna_illumina_microarray.txt", "ccrcc_utokyo_2013": None, "lihc_tcga": None}
    for estudio, archivo in estudios.items():
        (d / estudio).mkdir(parents=True, exist_ok=True)
        clinica_cbioportal(estudio, d / estudio / "data_clinical_patient.txt")
        if archivo:
            guardar(f"{DATAHUB}/{estudio}/data_clinical_sample.txt", d / estudio / "data_clinical_sample.txt")
            expresion_cbioportal(estudio, archivo, d / estudio / "expresion.tsv")


def bajar_arrayexpress():
    f = "ccRCC_exp_log_quantile_normalized.txt"
    guardar(f"{ARRAYEXPRESS}/{f}", DESCARGAS / "arrayexpress" / f)


def leer_icgc(ruta, cache):
    """El servidor corta conexiones a menudo: cada archivo se guarda al recibirlo."""
    f = cache / ruta.replace("/", "__")
    if not f.exists():
        with abrir(f"{ICGC}/{ruta}", 25) as r:
            contenido = r.read()
        f.write_bytes(contenido)
    return gzip.decompress(f.read_bytes()).decode()


def bajar_icgc(proyecto):
    tipos = ("donor", "specimen", "exp_seq")
    destinos = {q: DESCARGAS / "icgc" / f"{proyecto}_{q}.tsv.gz" for q in tipos}
    if all(f.exists() for f in destinos.values()):
        return
    cache = DESCARGAS / "icgc" / "cache"
    cache.mkdir(parents=True, exist_ok=True)
    rutas, siguiente = [], ""
    while siguiente is not None:
        with abrir(f"{ICGC}?list-type=2&max-keys=1000&prefix=release_28/data/{proyecto}/{siguiente}", 25) as r:
            x = r.read().decode()
        rutas += [k for k in re.findall(r"<Key>([^<]+)</Key>", x) if k.count("/") == 5 and k.split("/")[4] in tipos]
        m = re.search(r"<NextContinuationToken>([^<]+)<", x)
        siguiente = "&continuation-token=" + urllib.parse.quote(m.group(1)) if m else None
    with ThreadPoolExecutor(8) as ex:
        textos = list(ex.map(lambda k: leer_icgc(k, cache), rutas))
    for q, destino in destinos.items():
        with gzip.open(destino, "wt", encoding="utf-8") as g:
            for ruta, texto in zip(rutas, textos):
                if ruta.split("/")[4] == q:
                    for linea in texto.splitlines():
                        if q != "exp_seq" or linea.split("\t")[7] in GENES | set(ENSEMBL):
                            g.write(linea + "\n")
        print("  ", destino.name, flush=True)


ARCHIVOS_MANUALES = {
    "CGGA.mRNAseq_693.RSEM-genes.20200506.txt": "CGGA, expresión (cgga.org.cn, mRNAseq_693)",
    "CGGA.mRNAseq_693_clinical.20200506.txt": "CGGA, clínica (cgga.org.cn, mRNAseq_693)",
    "Lindgren_2012_Tabla_S2.xls": "Tabla S2 de doi 10.1371/journal.pone.0038863",
    "estudio_02_mmc3.xlsx": "Tabla S1 (mmc3) del estudio 2",
    "estudio_34_Table2.RiskResult.xlsx": "Table2.RiskResult, suplemento del estudio 34",
    "TCGA-ESCA_xena_6_lncRNA.tsv": "UCSC Xena, GDC TCGA-ESCA, STAR FPKM: los seis lncRNA del estudio 68",
}

if __name__ == "__main__":
    pasos = [("GEO", bajar_geo), ("cBioPortal", bajar_cbioportal), ("ArrayExpress", bajar_arrayexpress),
             ("ICGC", lambda: [bajar_icgc(p) for p in ("BOCA-FR", "LIRI-JP")])]
    fallos = 0
    for nombre, paso in pasos:
        print(nombre, flush=True)
        try:
            paso()
        except Exception as e:
            fallos += 1
            print("   No se pudo completar:", e)
    faltan = [f"{f}\n      {origen}" for f, origen in ARCHIVOS_MANUALES.items() if not (MANUALES / f).exists()]
    if faltan:
        print("\nArchivos que hay que descargar a mano y dejar en datos/manuales (sin ellos se omiten esas filas):")
        print("\n".join("   " + f for f in faltan))
    if fallos:
        sys.exit("\nAlguna descarga ha fallado. Vuelve a ejecutar este guion: continúa donde se quedó.")
