"""Inferencia CTL contra hipoxia con el **animal** como unidad experimental.

Diseño (confirmado por el usuario el 2026-11-30): cada carpeta ``data/raw/<grupo>/<carpeta>`` es un animal.
Hay 4 animales CTL y 3 de hipoxia. Las imágenes (preparados) y las células son submuestras, no réplicas.
La auditoría que justifica cada decisión está en ``docs/estadistica/auditoria.md``.

Agregación fija para todas las métricas, reusando ``resumen``:
célula → mediana por preparado → media por animal (cada preparado pesa lo mismo).

Por métrica (sobre los valores por animal):

- medias por grupo y diferencia Hipoxia − CTL con IC 95 % de Welch, también en % de la media CTL;
- g de Hedges con IC 95 % (inversión de la t no central);
- prueba de permutación exacta sobre todas las asignaciones de animales a grupos (35 con 4/3);
  p bilateral = 2 × min(p de cada cola), cuyo mínimo posible es 2/35 ≈ 0,057;
- modelo mixto por célula como estimación secundaria: ``y ~ grupo + tanda``, con intercepto aleatorio por animal
  y preparado anidado; IC y p con *t* de n_animales − 2 gl; ICC de animal y de preparado.

Métricas principales **propuestas a posteriori**: longitud total del esqueleto y AUC de Sholl. No fueron
preregistradas. Las demás son exploratorias, con Benjamini-Hochberg sobre su familia.

Sholl: curva media por animal y, por grupo, la media de los animales con su rango (mín-máx) en cada radio.
Los resúmenes por célula (AUC, radio crítico, pico, radio máximo) se llevan a animal como cualquier métrica.
No hay pruebas punto a punto ni modelos con radio lineal.

PCA: descriptivo sobre animales (con los preparados proyectados como fondo). No hay prueba de Hotelling.

``analizar()`` devuelve un dict serializable a JSON. ``obtener()`` lo cachea en
``data/resultados/inferencia.json`` según la huella de las tablas de entrada.
"""

from __future__ import annotations

import hashlib
import importlib.metadata as md
import itertools
import json
import math
import time
import warnings
from collections.abc import Iterable, Sequence
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats

from . import __version__, corrida, imagenes, resumen, rutas

VERSION = "1"  # se sube cuando cambia el cálculo, para invalidar la caché
ALFA = 0.05
POTENCIA = 0.80
GRUPOS = resumen.GRUPOS  # ["CTL", "Hypoxia"]
REFERENCIA, TRATADO = GRUPOS

PRINCIPALES = ["total_branch_length_um", "auc"]
METRICA_RADIO_MAX = {"clave": "sholl_radio_max_um", "etiqueta": "Radio máximo con intersecciones (Sholl)",
                     "unidad": "µm", "grupo": "Sholl"}
METRICAS = resumen.METRICAS + [METRICA_RADIO_MAX]
PCA_VARIABLES = ["total_branch_length_um", "auc", "critical_radius_um", "peak_intersections",
                 "n_branches", "ramification_index", "tortuosity_mean", "mean_branch_length_um"]

ENTRADAS = ("skeleton_summary", "sholl_summary", "03_metrics", "sholl_curves_native")

TANDAS = ("26-07-23", "01-08-23")
SIN_TANDA = "sin tanda"


# ----------------------------------------------------------------------------------------------------------------
# Piezas con respuesta exacta (las prueban los tests con datos sintéticos)
# ----------------------------------------------------------------------------------------------------------------

def tanda_de(stem: str) -> str:
    """Tanda de inmunomarcación según el nombre del archivo. ``ctl 2501`` y ``ctl 2501 b`` no la dicen."""
    for t in TANDAS:
        if t in stem:
            return t
    return SIN_TANDA


def diferencia_welch(ctl: Sequence[float], hip: Sequence[float], nivel: float = 0.95) -> dict:
    """Diferencia de medias hip − ctl con IC de Welch y el mismo IC en % de la media de ctl.

    El % no propaga la incertidumbre de la media CTL: es la diferencia y su IC divididos por esa media.
    """
    a, b = np.asarray(ctl, float), np.asarray(hip, float)
    d = b.mean() - a.mean()
    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
    se = math.sqrt(va + vb)
    if se == 0:
        gl, lo, hi = float("nan"), d, d
    else:
        gl = (va + vb) ** 2 / (va**2 / (len(a) - 1) + vb**2 / (len(b) - 1))
        q = stats.t.ppf(0.5 + nivel / 2, gl)
        lo, hi = d - q * se, d + q * se
    ref = a.mean()
    pct = (lambda x: 100 * x / ref) if ref != 0 else (lambda x: float("nan"))
    return {"estimacion": d, "ic95": [lo, hi], "ee": se, "gl": gl,
            "porcentaje": pct(d), "porcentaje_ic95": [pct(lo), pct(hi)]}


def hedges_g(ctl: Sequence[float], hip: Sequence[float], nivel: float = 0.95) -> dict:
    """g de Hedges (hip − ctl, DE combinada) con IC por inversión de la t no central, corregido por J."""
    a, b = np.asarray(ctl, float), np.asarray(hip, float)
    n1, n2 = len(a), len(b)
    gl = n1 + n2 - 2
    sp = math.sqrt(((n1 - 1) * a.var(ddof=1) + (n2 - 1) * b.var(ddof=1)) / gl)
    if sp == 0:
        return {"estimacion": float("nan"), "ic95": [float("nan"), float("nan")], "d_cohen": float("nan"), "j": float("nan")}
    d = (b.mean() - a.mean()) / sp
    j = 1 - 3 / (4 * gl - 1)
    k = math.sqrt(n1 * n2 / (n1 + n2))
    t_obs = d * k

    def ncp_para(prob: float) -> float:
        # F(t_obs; ncp) decrece con ncp: se abre el intervalo de a poco (nct da NaN con ncp extremos).
        f = lambda ncp: stats.nct.cdf(t_obs, gl, ncp) - prob
        paso = 1.0
        lo, hi = t_obs - paso, t_obs + paso
        while f(lo) < 0 and paso < 64:
            paso *= 2
            lo = t_obs - paso
        paso = 1.0
        while f(hi) > 0 and paso < 64:
            paso *= 2
            hi = t_obs + paso
        try:
            return optimize.brentq(f, lo, hi)
        except ValueError:
            return float("nan")

    alfa = 1 - nivel
    lo = ncp_para(1 - alfa / 2) / k
    hi = ncp_para(alfa / 2) / k
    return {"estimacion": j * d, "ic95": [j * lo, j * hi], "d_cohen": d, "j": j}


def permutacion_exacta(ctl: Sequence[float], hip: Sequence[float]) -> dict:
    """Permutación exacta de la diferencia de medias sobre todas las asignaciones de unidades a grupos.

    p bilateral = min(1, 2 × min(P(T ≥ t_obs), P(T ≤ t_obs))), contando la asignación observada.
    Con n1 = 4 y n2 = 3 hay 35 asignaciones y el p mínimo posible es 2/35 ≈ 0,0571.
    """
    a, b = np.asarray(ctl, float), np.asarray(hip, float)
    x = np.r_[a, b]
    n, nb = len(x), len(b)
    obs = b.mean() - a.mean()
    total = x.sum()
    difs = []
    for idx in itertools.combinations(range(n), nb):
        sb = x[list(idx)].sum()
        difs.append(sb / nb - (total - sb) / (n - nb))
    difs = np.asarray(difs)
    tol = 1e-12 * max(1.0, abs(obs))
    p_mayor = float(np.mean(difs >= obs - tol))
    p_menor = float(np.mean(difs <= obs + tol))
    m = len(difs)
    return {"p": min(1.0, 2 * min(p_mayor, p_menor)), "p_cola_superior": p_mayor, "p_cola_inferior": p_menor,
            "n_asignaciones": m, "p_minimo_posible": min(1.0, 2 / m), "estadistico": "diferencia de medias Hipoxia − CTL"}


def benjamini_hochberg(p: Sequence[float]) -> list[float]:
    """p ajustados por Benjamini-Hochberg (NaN se deja como NaN y no cuenta en m)."""
    p = np.asarray(p, float)
    salida = np.full(p.shape, np.nan)
    ok = ~np.isnan(p)
    q = p[ok]
    m = len(q)
    if m == 0:
        return salida.tolist()
    orden = np.argsort(q)
    ajust = q[orden] * m / np.arange(1, m + 1)
    ajust = np.minimum.accumulate(ajust[::-1])[::-1]
    res = np.empty(m)
    res[orden] = np.minimum(ajust, 1.0)
    salida[ok] = res
    return salida.tolist()


def holm(p: Sequence[float]) -> list[float]:
    p = np.asarray(p, float)
    m = len(p)
    orden = np.argsort(p)
    ajust = np.maximum.accumulate((m - np.arange(m)) * p[orden])
    res = np.empty(m)
    res[orden] = np.minimum(ajust, 1.0)
    return res.tolist()


def _pot_t(d: float, gl: float, k: float, alfa: float = ALFA) -> float:
    """Potencia de la t bilateral con no centralidad d·k (la cola contraria con ncp grande da NaN en scipy: vale 0)."""
    qc = stats.t.ppf(1 - alfa / 2, gl)
    ncp = abs(d) * k
    arriba = stats.nct.sf(qc, gl, ncp)
    abajo = stats.nct.cdf(-qc, gl, ncp)
    arriba = 1.0 if np.isnan(arriba) else arriba
    abajo = 0.0 if np.isnan(abajo) else abajo
    return float(min(1.0, arriba + abajo))


def potencia_t(n1: int, n2: int, alfa: float = ALFA, potencia: float = POTENCIA) -> dict:
    """Efecto mínimo detectable (d) con la t de varianzas iguales, bilateral, y la potencia para algunos d."""
    gl = n1 + n2 - 2
    k = math.sqrt(n1 * n2 / (n1 + n2))

    def pot(d: float) -> float:
        return _pot_t(d, gl, k, alfa)

    d_min = optimize.brentq(lambda d: pot(d) - potencia, 1e-6, 20)
    return {"n": {REFERENCIA: n1, TRATADO: n2}, "alfa": alfa, "potencia_objetivo": potencia,
            "d_minimo_detectable": d_min, "potencia_para_d": {str(d): pot(d) for d in (0.5, 1.0, 1.5, 2.0)},
            "nota": ("t de Student bilateral sobre animales. La permutación exacta con 4/3 tiene potencia 0 a α = 0,05, "
                     "porque su p mínimo es 2/35 ≈ 0,057.")}


def n_por_grupo(d: float, alfa: float = ALFA, potencia: float = POTENCIA, n_max: int = 10_000) -> int | None:
    """Animales por grupo (diseño balanceado) para detectar |d| con la t bilateral."""
    d = abs(d)
    if not np.isfinite(d) or d == 0:
        return None
    for n in range(2, n_max + 1):
        if _pot_t(d, 2 * n - 2, math.sqrt(n / 2), alfa) >= potencia:
            return n
    return None


# ----------------------------------------------------------------------------------------------------------------
# Modelo mixto (secundario)
# ----------------------------------------------------------------------------------------------------------------

def modelo_mixto(celulas: pd.DataFrame, metrica: str) -> dict:
    """``y ~ grupo + tanda`` por célula, intercepto aleatorio por animal y preparado anidado (REML).

    El IC y el p del grupo usan t con n_animales − 2 gl: el grupo varía entre animales, no entre células.
    Si el ajuste falla o no converge, lo dice en ``ajustado``/``convergio``/``advertencias``.
    """
    import statsmodels.formula.api as smf

    d = celulas.dropna(subset=[metrica])[["grupo", "carpeta", "preparado", "tanda", metrica]].rename(columns={metrica: "y"})
    d = d.assign(hipoxia=(d.grupo == TRATADO).astype(float))
    n_animales = int(d.carpeta.nunique())
    gl = n_animales - 2
    base = {"formula": "y ~ grupo + tanda", "aleatorios": "intercepto por animal; preparado anidado en animal",
            "gl": gl, "n_animales": n_animales, "n_preparados": int(d.preparado.nunique()), "n_celulas": int(len(d))}
    if gl < 1 or d.groupby("grupo").carpeta.nunique().min() < 2:
        return {**base, "ajustado": False, "convergio": False, "error": "Hacen falta al menos dos animales por grupo."}
    con_tanda = d.tanda.nunique() > 1
    formula = "y ~ hipoxia + C(tanda)" if con_tanda else "y ~ hipoxia"
    advertencias: list[str] = []
    try:
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            m = smf.mixedlm(formula, d, groups=d["carpeta"], re_formula="1", vc_formula={"preparado": "0 + C(preparado)"})
            r = m.fit(reml=True, method=["lbfgs", "powell"])
        advertencias = sorted({str(x.message).splitlines()[0] for x in w})
    except Exception as e:  # noqa: BLE001 (se informa en la salida)
        return {**base, "ajustado": False, "convergio": False, "error": f"{type(e).__name__}: {e}"}
    b, se = float(r.params["hipoxia"]), float(r.bse["hipoxia"])
    q = stats.t.ppf(0.975, gl)
    v_animal = float(r.cov_re.iloc[0, 0])
    v_prep = float(r.vcomp[0]) if len(r.vcomp) else float("nan")
    v_res = float(r.scale)
    tot = v_animal + v_prep + v_res
    if v_animal <= 1e-8 * tot:
        advertencias.append("La varianza entre animales quedó en el borde (≈ 0).")
    tanda = {}
    if con_tanda:
        for k in r.params.index:
            if k.startswith("C(tanda)"):
                nombre = k.split("[T.")[1].rstrip("]")
                tanda[nombre] = {"estimacion": float(r.params[k]), "ee": float(r.bse[k])}
    return {**base, "ajustado": True, "convergio": bool(r.converged), "advertencias": advertencias,
            "con_tanda": con_tanda, "referencia_tanda": sorted(d.tanda.unique())[0] if con_tanda else None,
            "diferencia": {"estimacion": b, "ee": se, "ic95": [b - q * se, b + q * se],
                           "p": float(2 * stats.t.sf(abs(b / se), gl)) if se > 0 else float("nan")},
            "icc_animal": v_animal / tot, "icc_preparado": v_prep / tot,
            "varianzas": {"animal": v_animal, "preparado": v_prep, "residual": v_res},
            "tanda": tanda}


# ----------------------------------------------------------------------------------------------------------------
# Tablas de entrada (todo sale de resumen)
# ----------------------------------------------------------------------------------------------------------------

def _radio_maximo(curvas: pd.DataFrame) -> pd.DataFrame:
    """Radio máximo con al menos una intersección, por célula (0 si la curva es nula)."""
    if curvas.empty:
        return pd.DataFrame(columns=["preparado", "label", METRICA_RADIO_MAX["clave"]])
    c = curvas.assign(r=np.where(curvas.intersections > 0, curvas.radius_um, 0.0))
    return c.groupby(["preparado", "label"], sort=False)["r"].max().rename(METRICA_RADIO_MAX["clave"]).reset_index()


def tablas(preparados: Iterable[imagenes.Preparado] | None = None, carpeta=corrida.carpeta_oficial) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Células (con tanda y radio máximo de Sholl) y curvas de Sholl por célula."""
    preparados = list(imagenes.listar_preparados() if preparados is None else preparados)
    celulas = resumen.tabla_celulas(preparados, carpeta)
    curvas = resumen.curvas_sholl(preparados, carpeta)
    if not celulas.empty:
        celulas = celulas.merge(_radio_maximo(curvas), on=["preparado", "label"], how="left")
        celulas["tanda"] = celulas.preparado.map(tanda_de)
    return celulas, curvas


def por_animal(celulas: pd.DataFrame, metrica: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Mediana por preparado y media por animal de una métrica (sólo células con valor)."""
    if metrica not in celulas.columns:
        celulas = celulas.assign(**{metrica: np.nan})
    validas = celulas.dropna(subset=[metrica])
    prep = resumen.por_preparado(validas, [metrica])
    anim = resumen.por_carpeta(prep, [metrica])
    return prep, anim


def huella(preparados: Iterable[imagenes.Preparado] | None = None, carpeta=corrida.carpeta_oficial) -> str:
    """sha256 de la lista de preparados (grupo, animal, stem) y del contenido de sus tablas de entrada."""
    preparados = sorted(imagenes.listar_preparados() if preparados is None else preparados, key=lambda p: p.stem)
    h = hashlib.sha256()
    for p in preparados:
        h.update(f"{p.grupo}\0{p.carpeta}\0{p.stem}\0".encode())
        for k in ENTRADAS:
            f = carpeta(p.stem) / corrida.ARCHIVOS[k]
            h.update(f"{corrida.ARCHIVOS[k]}\0".encode())
            h.update(f.read_bytes() if f.exists() else b"<falta>")
    h.update(f"inferencia v{VERSION}".encode())
    return h.hexdigest()


# ----------------------------------------------------------------------------------------------------------------
# Secciones del resultado
# ----------------------------------------------------------------------------------------------------------------

def _valores(anim: pd.DataFrame, metrica: str, grupo: str) -> np.ndarray:
    return anim.loc[anim.grupo == grupo, metrica].dropna().to_numpy(float)


def _metrica(celulas: pd.DataFrame, info: dict, mixto: bool) -> dict:
    clave = info["clave"]
    prep, anim = por_animal(celulas, clave)
    a, b = _valores(anim, clave, REFERENCIA), _valores(anim, clave, TRATADO)
    salida = {
        **info,
        "rol": "principal_propuesta" if clave in PRINCIPALES else "exploratoria",
        "n": {g: {"animales": int((anim.grupo == g).sum()), "preparados": int((prep.grupo == g).sum()),
                  "celulas": int(prep.loc[prep.grupo == g, "n_celulas"].sum())} for g in GRUPOS},
        "animales": [{"grupo": r.grupo, "animal": r.carpeta, "valor": float(r[clave]),
                      "n_preparados": int(r.n_preparados), "n_celulas": int(r.n_celulas)} for _, r in anim.iterrows()],
    }
    if len(a) < 2 or len(b) < 2:
        salida["error"] = "Hacen falta al menos dos animales con datos por grupo."
        return salida
    salida["por_grupo"] = {g: {"media": float(v.mean()), "de": float(v.std(ddof=1)), "min": float(v.min()), "max": float(v.max())}
                           for g, v in ((REFERENCIA, a), (TRATADO, b))}
    salida["diferencia"] = diferencia_welch(a, b)
    salida["hedges_g"] = hedges_g(a, b)
    salida["permutacion"] = permutacion_exacta(a, b)
    salida["n_por_grupo_para_80"] = n_por_grupo(salida["hedges_g"]["estimacion"])
    if mixto:
        salida["mixto"] = modelo_mixto(celulas, clave)
    return salida


def _sholl(curvas: pd.DataFrame) -> dict:
    niveles = resumen.sholl_por_nivel(curvas)
    anim = niveles["carpetas"]
    por_grupo = (anim.groupby(["grupo", "radius_um"]).intersections
                 .agg(media="mean", min="min", max="max", n_animales="count").reset_index())
    return {
        "nota": ("Curva de cada animal = media de las curvas de sus preparados (cada una, media de sus células). "
                 "Por grupo: media de los animales y su rango (mín-máx) en cada radio. Sin pruebas por radio."),
        "curvas_por_animal": [{"grupo": r.grupo, "animal": r.carpeta, "radius_um": float(r.radius_um),
                               "intersections": float(r.intersections), "n_preparados": int(r.n_preparados)}
                              for r in anim.itertuples()],
        "por_grupo": [{"grupo": r.grupo, "radius_um": float(r.radius_um), "media": float(r.media), "min": float(r.min),
                       "max": float(r.max), "n_animales": int(r.n_animales)} for r in por_grupo.itertuples()],
        "resumenes_por_celula": ["auc", "critical_radius_um", "peak_intersections", METRICA_RADIO_MAX["clave"]],
    }


def _pca(celulas: pd.DataFrame, variables: list[str] = PCA_VARIABLES) -> dict:
    variables = [v for v in variables if v in celulas.columns]
    prep = resumen.por_preparado(celulas, variables)
    anim = resumen.por_carpeta(prep, variables).dropna(subset=variables)
    if len(anim) < 3 or len(variables) < 2:
        return {"error": "Faltan animales o variables para el PCA."}
    X = anim[variables].to_numpy(float)
    mu, de = X.mean(0), X.std(0, ddof=1)
    de[de == 0] = 1.0
    Z = (X - mu) / de
    _, s, vt = np.linalg.svd(Z, full_matrices=False)
    var = s**2 / (s**2).sum()
    k = min(2, len(var))
    puntaje = Z @ vt[:k].T
    pp = prep.dropna(subset=variables)
    fondo = ((pp[variables].to_numpy(float) - mu) / de) @ vt[:k].T
    return {
        "nota": ("Descriptivo. Variables estandarizadas con la media y el DE de los animales; los preparados se proyectan "
                 "en los mismos ejes como fondo. Sin prueba de Hotelling: con 7 animales no hay inferencia multivariada útil."),
        "variables": variables,
        "varianza_explicada": var[:k].tolist(),
        "cargas": {f"PC{i+1}": dict(zip(variables, vt[i].tolist())) for i in range(k)},
        "animales": [{"grupo": r.grupo, "animal": r.carpeta, **{f"PC{i+1}": float(puntaje[j, i]) for i in range(k)}}
                     for j, r in enumerate(anim.itertuples())],
        "preparados": [{"grupo": r.grupo, "animal": r.carpeta, "preparado": r.preparado,
                        **{f"PC{i+1}": float(fondo[j, i]) for i in range(k)}} for j, r in enumerate(pp.itertuples())],
    }


def _diseno(celulas: pd.DataFrame) -> dict:
    prep = celulas.groupby(["grupo", "carpeta", "preparado", "tanda"]).size().rename("n_celulas").reset_index()
    animales = []
    for (g, c), t in prep.groupby(["grupo", "carpeta"]):
        animales.append({"grupo": g, "animal": c, "n_preparados": int(len(t)), "n_celulas": int(t.n_celulas.sum()),
                         "preparados_por_tanda": {k: int(v) for k, v in t.tanda.value_counts().sort_index().items()}})
    sin = sorted(prep.loc[prep.tanda == SIN_TANDA, "preparado"])
    return {
        "unidad_experimental": "animal",
        "definicion": "Cada carpeta data/raw/<grupo>/<carpeta> es un animal (confirmado por el usuario el 2026-11-30).",
        "agregacion": "célula → mediana por preparado → media por animal",
        "n": {g: {"animales": int(prep.loc[prep.grupo == g, "carpeta"].nunique()),
                  "preparados": int((prep.grupo == g).sum()),
                  "celulas": int(prep.loc[prep.grupo == g, "n_celulas"].sum())} for g in GRUPOS},
        "animales": animales,
        "tandas": {"criterio": "Fecha de inmunomarcación en el nombre del archivo (26-07-23 o 01-08-23).",
                   "sin_tanda": sin,
                   "nota": (f"{', '.join(sin)} no traen la fecha en el nombre: se asignan a '{SIN_TANDA}' hasta que se confirme su tanda."
                            if sin else "Todos los preparados tienen tanda.")},
    }


def _procedencia(huella_entradas: str) -> dict:
    versiones = {}
    for paquete in ("numpy", "scipy", "pandas", "statsmodels"):
        try:
            versiones[paquete] = md.version(paquete)
        except md.PackageNotFoundError:
            versiones[paquete] = None
    return {"fecha": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "commit": corrida._commit(), "astrocitos": __version__,
            "version_inferencia": VERSION, "huella_entradas": huella_entradas,
            "entradas": [corrida.ARCHIVOS[k] for k in ENTRADAS], "versiones": versiones}


def _avisos(diseno: dict, n_asig: int | None) -> list[str]:
    n = diseno["n"]
    pmin = 2 / n_asig if n_asig else float("nan")
    return [
        f"Unidad experimental: el animal (n = {n[REFERENCIA]['animales']} CTL y {n[TRATADO]['animales']} hipoxia). "
        "Preparados y células son submuestras y no cuentan como réplicas.",
        f"La permutación exacta tiene {n_asig} asignaciones posibles. Su p mínimo es {pmin:.4f}: con este diseño "
        "ningún resultado puede quedar por debajo de 0,05. Se informan estimaciones con IC, no significancia.",
        "Las métricas principales (longitud total del esqueleto y AUC de Sholl) se proponen a posteriori, después de "
        "ver los datos. No fueron preregistradas. Las demás son exploratorias y sus p se ajustan por Benjamini-Hochberg "
        "dentro de esa familia.",
        "El modelo mixto es una estimación secundaria. Su IC usa t con n_animales − 2 gl, así que no agrega réplicas.",
        "El PCA es descriptivo, sin prueba multivariada.",
        diseno["tandas"]["nota"],
    ]


def analizar(preparados: Iterable[imagenes.Preparado] | None = None, carpeta=corrida.carpeta_oficial,
             mixto: bool = True) -> dict:
    """Todo el análisis, como dict serializable a JSON. No escribe nada."""
    preparados = list(imagenes.listar_preparados() if preparados is None else preparados)
    h = huella(preparados, carpeta)
    celulas, curvas = tablas(preparados, carpeta)
    diseno = _diseno(celulas)
    metricas = [_metrica(celulas, info, mixto) for info in METRICAS]
    princ = [m for m in metricas if m["rol"] == "principal_propuesta" and "permutacion" in m]
    expl = [m for m in metricas if m["rol"] == "exploratoria" and "permutacion" in m]
    for m, q in zip(princ, holm([m["permutacion"]["p"] for m in princ])):
        m["permutacion"]["p_ajustado"], m["permutacion"]["ajuste"] = q, f"Holm sobre las {len(princ)} principales propuestas"
    for m, q in zip(expl, benjamini_hochberg([m["permutacion"]["p"] for m in expl])):
        m["permutacion"]["p_ajustado"], m["permutacion"]["ajuste"] = q, f"Benjamini-Hochberg sobre las {len(expl)} exploratorias"
    n = diseno["n"]
    n_asig = math.comb(n[REFERENCIA]["animales"] + n[TRATADO]["animales"], n[TRATADO]["animales"]) if all(
        n[g]["animales"] for g in GRUPOS) else None
    pot = potencia_t(n[REFERENCIA]["animales"], n[TRATADO]["animales"]) if n_asig and min(n[g]["animales"] for g in GRUPOS) >= 2 else None
    resultado = {
        "procedencia": _procedencia(h),
        "diseno": diseno,
        "avisos": _avisos(diseno, n_asig),
        "metricas_principales_propuestas": PRINCIPALES,
        "metricas": metricas,
        "potencia": pot,
        "sholl": _sholl(curvas),
        "pca": _pca(celulas),
    }
    return _a_json(resultado)


def ruta_cache() -> Path:
    return rutas.raiz() / "data" / "resultados" / "inferencia.json"


def obtener(usar_cache: bool = True, escribir: bool = True) -> dict:
    """``analizar()`` con caché en ``data/resultados/inferencia.json``, válida mientras la huella coincida."""
    preparados = imagenes.listar_preparados()
    h = huella(preparados)
    f = ruta_cache()
    if usar_cache and f.exists():
        try:
            guardado = json.loads(f.read_text())
            if guardado.get("procedencia", {}).get("huella_entradas") == h:
                return guardado
        except Exception:  # noqa: BLE001 (caché corrupta: se recalcula)
            pass
    r = analizar(preparados)
    if escribir:
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text(json.dumps(r, ensure_ascii=False, indent=1))
    return r


def _a_json(x):
    """numpy → tipos de Python; NaN e infinitos → None."""
    if isinstance(x, dict):
        return {str(k): _a_json(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_a_json(v) for v in x]
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (float, np.floating)):
        x = float(x)
        return x if math.isfinite(x) else None
    if isinstance(x, np.bool_):
        return bool(x)
    return x
