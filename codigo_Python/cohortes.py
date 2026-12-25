"""Una función por cohorte: lee sus archivos y devuelve expresión, supervivencia y datos clínicos.

Tiempos en meses (días / 30.44). Evento: 1 = muerte."""
from functools import lru_cache

import numpy as np
import pandas as pd

from funciones import DATOS, DESCARGAS, ENSEMBL, MANUALES, Cohorte, genes_de_las_firmas, leer_plataforma, leer_serie, num

GEO = DESCARGAS / "geo"
DIAS = 30.44
GENES = genes_de_las_firmas()


@lru_cache(None)
def plataforma(gpl):
    return leer_plataforma(gpl)


def geo(serie, gpl):
    """Serie de GEO, solo con las sondas de los genes de las firmas."""
    anotacion = plataforma(gpl)
    X, clinica = leer_serie(GEO / f"{serie}_series_matrix.txt.gz", {s for s, g in anotacion.items() if g & GENES})
    return X, clinica, anotacion


def fechas(c, inicio, fin):
    return (pd.to_datetime(c[fin], errors="coerce") - pd.to_datetime(c[inicio], errors="coerce")).dt.days / DIAS


# GEO
def GSE14520():
    """Tumores de las dos plataformas. La supervivencia está en el suplemento de la serie."""
    partes = [geo(f"GSE14520-{g}", g)[0].assign(plataforma=g) for g in ("GPL3921", "GPL571")]
    X = pd.concat(partes)
    s = pd.read_csv(GEO / "GSE14520_Extra_Supplement.txt.gz", sep="\t")
    s = s[s["Tissue Type"] == "Tumor"].set_index("Affy_GSM")
    s["plataforma"] = X["plataforma"]
    # solo un grupo con hepatitis B, todos de GPL3921
    s["VHB"] = np.where(s["HBV viral status"].isin(["CC", "AVR-CC"]) & (s.plataforma == "GPL3921"), "sí", "no")
    X = X.drop(columns="plataforma")
    return Cohorte(X[X.index.isin(s.index)], num(s["Survival months"]), num(s["Survival status"]), s, plataforma("GPL3921"))


def GSE13876():
    """Datos sin procesar: log2 y normalización por cuantiles. Varias muestras por paciente (415 de 157)."""
    X, c = leer_serie(GEO / "GSE13876_series_matrix.txt.gz")
    X = np.log2(X.clip(lower=1))
    rango = X.rank(axis=1, method="first").astype(int).values - 1
    X = pd.DataFrame(np.sort(X.values, axis=1).mean(0)[rango], index=X.index, columns=X.columns)
    anotacion = plataforma("GPL7759")
    X = X[[s for s in X.columns if anotacion.get(s, set()) & GENES]]
    paciente = c["assigned unique patient id"]
    p = c.groupby(paciente).first()
    return Cohorte(X, num(p.fumnd), num(p.status), p, anotacion, paciente=paciente)


def GSE26712():
    X, c, a = geo("GSE26712", "GPL96")  # GEO solo registra las muertes por la enfermedad (DOD)
    e = c.status.str.startswith("DOD").where(c.status.notna()).astype(float)
    return Cohorte(X, num(c["survival years"]) * 12, e, c, a)


def GSE72094():
    X, c, a = geo("GSE72094", "GPL15048")
    return Cohorte(X, num(c.survival_time_in_days) / DIAS, c.vital_status.map({"Dead": 1, "Alive": 0}), c, a)


def GSE68465():
    X, c, a = geo("GSE68465", "GPL96")
    return Cohorte(X, num(c.months_to_last_contact_or_death), c.vital_status.map({"Dead": 1, "Alive": 0}), c, a)


def GSE37745():
    X, c, a = geo("GSE37745", "GPL570")
    return Cohorte(X, num(c["days to determined death status"]) / DIAS, c.dead.map({"yes": 1, "no": 0}), c, a)


def GSE31210():
    X, c, a = geo("GSE31210", "GPL570")
    return Cohorte(X, num(c["days before death/censor"]) / DIAS, c.death.map({"dead": 1, "alive": 0}), c, a)


def GSE30219():
    X, c, a = geo("GSE30219", "GPL570")
    return Cohorte(X, num(c["follow-up time (months)"]), c.status.map({"DEAD": 1, "ALIVE": 0}), c, a)


def GSE13041():
    X, c, a = geo("GSE13041-GPL570", "GPL570")
    return Cohorte(X, num(c["tts(days)"]) / DIAS, c["vital status"].map({"DECEASED": 1, "ALIVE": 0}), c, a)


def GSE32894():
    X, c, a = geo("GSE32894", "GPL6947")
    return Cohorte(X, num(c["time_to_dod_(months)"]), c["dod_event_(yes/no)"].map({"yes": 1, "no": 0}), c, a, "DSS")


def GSE39582():
    X, c, a = geo("GSE39582", "GPL570")
    c = c[~c.dataset.str.contains("Non Tumoral", na=False)]  # fuera las 19 mucosas normales
    return Cohorte(X[X.index.isin(c.index)], num(c["os.delay (months)"]), num(c["os.event"]), c, a)


def GSE52903():
    """Supervivencia de la Tabla 2 del artículo original (doi 10.1371/journal.pone.0097842)."""
    X, c, a = geo("GSE52903", "GPL6244")
    X.index = c.titulo.str.replace("ST", "")
    s = pd.read_csv(DATOS / "supervivencia_GSE52903.csv").set_index("paciente")
    return Cohorte(X, s.meses.astype(float), s.muerte, s, a)


def GSE84433():
    X, c, a = geo("GSE84433", "GPL6947")
    return Cohorte(X, num(c["duration overall survival"]), num(c.death), c, a)


def GSE84437():
    X, c, a = geo("GSE84437", "GPL6947")
    return Cohorte(X, num(c["duration overall survival"]), num(c.death), c, a)


def GSE74187():
    X, c, a = geo("GSE74187", "GPL6480")
    return Cohorte(X, num(c["os (day)"]) / DIAS, num(c["events_os (death = 1, alive = 0)"]), c, a)


def GSE50081():
    X, c, a = geo("GSE50081", "GPL570")
    return Cohorte(X, num(c["survival time"]) * 12, c.status.map({"dead": 1, "alive": 0}), c, a)


def GSE41271():
    X, c, a = geo("GSE41271", "GPL6884")
    t = fechas(c, "date of surgery", "last follow-up survival")
    return Cohorte(X, t, c["vital statistics"].map({"D": 1, "A": 0}), c, a)


def GSE29013():
    X, c, a = geo("GSE29013", "GPL570")
    return Cohorte(X, num(c.death_time) * 12, num(c.death_event), c, a)


def GSE3141():
    X, c, a = geo("GSE3141", "GPL570")  # toda la clínica va en un solo campo de texto
    texto = c.drop(columns="titulo").apply(lambda f: " ".join(f.dropna()), axis=1)
    c["tipo"] = texto.str.extract(r"Cell type: (\w)")[0]  # A = adenocarcinoma, S = escamoso
    t, e = texto.str.extract(r"Surv\(months\): *>?([\d.]+)")[0], texto.str.extract(r"1=dead\): (\d)")[0]
    return Cohorte(X, num(t), num(e), c, a)


def GSE103479():
    X, c, a = geo("GSE103479", "GPL23985")
    return Cohorte(X, num(c["overall survival time"]), c["status alive.dead"].map({"Dead": 1, "Alive": 0}), c, a)


def GSE17538():
    X, c, a = geo("GSE17538-GPL570", "GPL570")
    e = c["overall_event (death from any cause)"].map({"death": 1, "no death": 0})
    return Cohorte(X, num(c["overall survival follow-up time"]), e, c, a)


def GSE13507():
    X, c, a = geo("GSE13507", "GPL6102")
    return Cohorte(X, num(c["survival month"]), c["overall survival"].map({"death": 1, "survival": 0}), c, a)


def GSE17118():
    X, c, a = geo("GSE17118", "GPL6480")
    return Cohorte(X, num(c["survival (months)"]), num(c["survival status"]), c, a)


def GSE65904():
    X, c, a = geo("GSE65904", "GPL10558")
    t = num(c["disease specific survival in days"]) / DIAS
    return Cohorte(X, t, num(c["disease specific survival (1=death, 0=alive)"]), c, a, "DSS")


def GSE29609():
    """Array de dos colores. El valor depositado tiene el signo invertido (los genes de los cromosomas
    X e Y, XIST y RPS4Y1, solo son compatibles con mezcla/tumor), así que se usa la escala 'signo invertido'."""
    X, c, a = geo("GSE29609", "GPL1708")
    return Cohorte(X, num(c["survival time"]), num(c["death (1=yes, 0=no)"]), c, a)


def GSE13213():
    X, c, a = geo("GSE13213", "GPL6480")
    return Cohorte(X, num(c["Survival (days)"]) / DIAS, c["Status"].map({"Dead": 1, "Alive": 0}), c, a)


def GSE26939():
    X, c, a = geo("GSE26939", "GPL9053")
    return Cohorte(X, num(c.survival_months), num(c["survival_status(0='alive',1='dead')"]), c, a)


def GSE76427():
    X, c, a = geo("GSE76427", "GPL10558")
    c = c[c.tissue.str.contains("tumor$") & ~c.tissue.str.contains("non-tumor")]
    return Cohorte(X[X.index.isin(c.index)], num(c.duryears_os) * 12, num(c.event_os), c, a)


def GSE32548():
    """Supervivencia de la Tabla S2 del artículo original (doi 10.1371/journal.pone.0038863)."""
    s = pd.read_excel(MANUALES / "Lindgren_2012_Tabla_S2.xls")
    s.index = s["Sample ID"].str[:9]
    X, c, a = geo("GSE32548", "GPL6947")
    X.index = c.titulo.str.extract(r"(UC_\d{4}_\d)")[0].str[:9]
    return Cohorte(X, num(s["Followup time (months)"]), s["DOD UC"].map({"YES": 1, "NO": 0}), s, a, "DSS")


# cBioPortal
def tabla_cbio(estudio, archivo):
    return pd.read_csv(DESCARGAS / "cbioportal" / estudio / archivo, sep="\t", comment="#", low_memory=False)


def tcga(tumor, codigos=("01",)):
    """TCGA PanCancer Atlas: RSEM y supervivencia global. Un tumor por paciente (01 = primario)."""
    estudio = f"{tumor}_tcga_pan_can_atlas_2018"
    X = tabla_cbio(estudio, "expresion.tsv").drop(columns="Entrez_Gene_Id").groupby("Hugo_Symbol").mean().T
    X = X[X.index.str[13:15].isin(codigos)].sort_index()
    X = X[~X.index.str[:12].duplicated()]
    X = X.dropna(axis=1, how="all")  # genes sin medir en ese tumor
    muestras = tabla_cbio(estudio, "data_clinical_sample.txt").set_index("SAMPLE_ID").CANCER_TYPE_DETAILED
    tipo = muestras.reindex(X.index).values
    X.index = X.index.str[:12]
    c = tabla_cbio(estudio, "data_clinical_patient.txt").set_index("PATIENT_ID").reindex(X.index)
    c["tipo_detallado"] = tipo
    return Cohorte(X, num(c.OS_MONTHS), num(c.OS_STATUS.str[0]), c)


def tcga_juntas(*tumores):
    partes = [tcga(t) for t in tumores]
    unir = lambda campo: pd.concat([getattr(p, campo) for p in partes])
    return Cohorte(unir("X"), unir("meses"), unir("evento"), unir("clinica"))


def TCGA_LIHC():
    d = tcga("lihc")
    riesgo = tabla_cbio("lihc_tcga", "data_clinical_patient.txt").set_index("PATIENT_ID").HISTORY_HEPATO_CARCINOMA_RISK_FACTORS
    d.clinica["VHB"] = np.where(riesgo.reindex(d.clinica.index).fillna("").str.contains("Hepatitis B"), "sí", "no")
    return d


def TCGA_SKCM():
    return tcga("skcm", ("01", "06", "07"))  # la mayoría son metástasis; se prefiere el primario si lo hay


def METABRIC():
    X = tabla_cbio("brca_metabric", "expresion.tsv").drop(columns="Entrez_Gene_Id").groupby("Hugo_Symbol").mean().T
    c = tabla_cbio("brca_metabric", "data_clinical_patient.txt").set_index("PATIENT_ID")
    return Cohorte(X, num(c.OS_MONTHS), num(c.OS_STATUS.str[0]), c)


# ArrayExpress
def E_MTAB_1980():
    """Expresión de ArrayExpress; supervivencia de cBioPortal (ccrcc_utokyo_2013)."""
    X = pd.read_csv(DESCARGAS / "arrayexpress" / "ccRCC_exp_log_quantile_normalized.txt", sep="\t", low_memory=False)
    X = X.drop(columns=["Feature Numbers", "SystematicName"]).groupby("REF").mean(numeric_only=True).T
    a = dict(plataforma("GPL6480"))
    a["A_33_P3353030"] = {"UCN"}  # sonda de UCN (NM_003353 en el depósito), ausente en GPL6480
    X = X[[s for s in X.columns if a.get(s, set()) & GENES]]
    c = tabla_cbio("ccrcc_utokyo_2013", "data_clinical_patient.txt").set_index("PATIENT_ID")
    c.index = c.index.str.replace("_", "-")
    return Cohorte(X, num(c.FOLLOW_UP_TIME_MONTHS), c.VITAL_STATUS.map({"DECEASED": 1, "LIVING": 0}), c, a)


# ICGC (release 28, archivos sin cabecera)
def icgc(proyecto):
    leer = lambda q: pd.read_csv(DESCARGAS / "icgc" / f"{proyecto}_{q}.tsv.gz", sep="\t", header=None, dtype=str)
    pacientes = leer("donor").drop_duplicates(0).set_index(0)
    # columna 16: supervivencia en días; 17: tiempo hasta el último seguimiento; 5: estado vital
    meses = num(pacientes[16]).fillna(num(pacientes[17])) / DIAS
    evento = pacientes[5].map({"deceased": 1, "alive": 0})
    x = leer("exp_seq")  # 0 paciente, 2 espécimen, 3 muestra, 7 gen, 8 FPKM
    x["gen"] = x[7].replace(ENSEMBL)
    x["valor"] = np.log2(x[8].astype(float) + 1)
    return pacientes, meses, evento, leer("specimen").drop_duplicates(0).set_index(0), x


def ICGC_LIRI_JP():
    """Tumor primario, solo hepatocarcinoma (ICD-O 8170/3). Se promedian las muestras de un paciente."""
    pacientes, meses, evento, especimen, x = icgc("LIRI-JP")
    x = x[x[2].map(especimen[6]).str.startswith("Primary") & (x[2].map(especimen[19]) == "8170/3")]
    X = x.pivot_table(index=[0, 3], columns="gen", values="valor").groupby(level=0).mean().fillna(0)
    return Cohorte(X, meses, evento, pacientes)


def ICGC_BOCA_FR():
    pacientes, meses, evento, _, x = icgc("BOCA-FR")  # sarcoma de Ewing
    return Cohorte(x.pivot_table(index=0, columns="gen", values="valor"), meses, evento, pacientes)


# Archivos que hay que descargar a mano (ver README)
def CGGA_693():
    X = pd.read_csv(MANUALES / "CGGA.mRNAseq_693.RSEM-genes.20200506.txt", sep="\t", index_col=0)
    X = X[X.index.isin(GENES)].T
    c = pd.read_csv(MANUALES / "CGGA.mRNAseq_693_clinical.20200506.txt", sep="\t", na_values=["NA", ""]).set_index("CGGA_ID")
    censura = next(k for k in c if k.startswith("Censor"))  # 1 = muerte
    return Cohorte(X, num(c.OS) / DIAS, num(c[censura]), c)


def TCGA_ESCA_lncRNA():
    """UCSC Xena, GDC TCGA-ESCA: STAR, log2(FPKM+1). Solo carcinoma escamoso."""
    x = pd.read_csv(MANUALES / "TCGA-ESCA_xena_6_lncRNA.tsv", sep="\t").set_index("sample")
    x = x[x["sample_type.samples"] == "Primary Tumor"]
    x.index = x.index.str[:12]
    d = tcga("esca")
    return Cohorte(x[[g for g in x.columns if g in GENES]], d.meses, d.evento, d.clinica)


def score_publicado_2():
    """Estudio 2: score por paciente de su Tabla S1 (mmc3.xlsx)."""
    s = pd.read_excel(MANUALES / "estudio_02_mmc3.xlsx", sheet_name="S1", header=1)
    s = s[s.ID.astype(str).str.startswith("TCGA")].set_index("ID")
    return Cohorte(pd.DataFrame({"score": num(s.DRRS)}), num(s.OS) / DIAS, num(s.Status), s)


def score_publicado_34():
    """Estudio 34: score por paciente de su suplemento (Table2.RiskResult.xlsx)."""
    s = pd.read_excel(MANUALES / "estudio_34_Table2.RiskResult.xlsx", sheet_name="TCGA").set_index("Accession")
    return Cohorte(pd.DataFrame({"score": s.Risk}), s.OS / DIAS, s.Status, s)


@lru_cache(None)
def cargar(clave):
    """Devuelve la cohorte de esa clave. 'TCGA:luad+lusc' lee uno o varios tumores de TCGA."""
    if clave.startswith("TCGA:"):
        return tcga_juntas(*clave[5:].split("+"))
    return globals()[clave]()
