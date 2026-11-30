"""Inferencia CTL contra hipoxia con el **animal** como unidad experimental.

Diseño (confirmado por el usuario el 2026-11-30): cada carpeta ``data/raw/<grupo>/<carpeta>`` es un animal.
Son 4 animales CTL y 3 de hipoxia. Las imágenes (preparados) y las células son submuestras. La auditoría está en
``docs/estadistica/auditoria.md``.

Este módulo reproduce el análisis por animal que se entregó a la investigadora el 2026-11-30 (ver
``REFERENCIA_ENTREGADA``) y pone cada cifra junto a la entregada.

- **Agregación principal:** un valor por animal, la media de todas sus células (la del análisis entregado).
  Como sensibilidad se calcula célula → mediana por preparado → media por animal, que pesa igual a cada preparado.
- **Escalares:** t de Welch sobre animales con la diferencia Hipoxia − CTL e IC 95 % (también en %), g de Hedges con
  IC, potencia con t no central y n necesario. Como confirmación, una permutación exacta de las etiquetas entre
  animales: 35 asignaciones con estadístico |diferencia de medias|. Con grupos de distinto tamaño el p mínimo es 1/35.
- **Comparaciones múltiples:** Holm sobre las 8 métricas del análisis entregado, con los p de Welch. Longitud total y
  AUC de Sholl se marcan como principales propuestas (a posteriori, sin preregistro). Las métricas que no integran
  esa familia se informan sin ajuste y como descriptivas.
- **Curva de Sholl:** una curva por animal (media de sus células). Modelo mixto
  ``y ~ grupo * cr(radio, df, centrado)`` con curva aleatoria por animal (intercepto + bases spline como componentes
  de varianza), Wald χ² de los términos de grupo (total y sólo la interacción) y p por permutación de animales.
- **PCA:** descriptivo sobre animales. Hotelling T² de las 4 variables del informe, con p por permutación de animales.
- **Sensibilidad:** modelo mixto escalar por célula, ``y ~ grupo + tanda``, con animal y preparado anidado aleatorios.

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

VERSION = "2"  # se sube cuando cambia el cálculo, para invalidar la caché
ALFA = 0.05
POTENCIA = 0.80
GRUPOS = resumen.GRUPOS  # ["CTL", "Hypoxia"]
REFERENCIA, TRATADO = GRUPOS

PRINCIPALES = ["total_branch_length_um", "auc"]
# La familia de Holm del análisis entregado, en su orden.
FAMILIA_HOLM = ["total_branch_length_um", "n_junctions", "n_branches", "ramification_index", "tortuosity_mean",
                "auc", "critical_radius_um", "peak_intersections"]
METRICA_RADIO_MAX = {"clave": "sholl_radio_max_um", "etiqueta": "Radio máximo con intersecciones (Sholl)",
                     "unidad": "µm", "grupo": "Sholl"}
METRICAS = resumen.METRICAS + [METRICA_RADIO_MAX]
PCA_VARIABLES = ["total_branch_length_um", "peak_intersections", "auc", "critical_radius_um"]  # las del informe (§5.3)
SPLINE_DF = (4, 3)  # el primero es el principal
OPTIMIZADORES = ("lbfgs", "bfgs", "cg", "nm", "powell")

ENTRADAS = ("skeleton_summary", "sholl_summary", "03_metrics", "sholl_curves_native")
TANDAS = ("26-07-23", "01-08-23")
SIN_TANDA = "sin tanda"

AGREGACIONES = {
    "media_celulas": "media de todas las células de cada animal (análisis entregado)",
    "mediana_preparado": "mediana de las células de cada preparado y media de los preparados de cada animal",
}

# Tabla entregada el 2026-11-30, de RESUMEN_ESTADISTICA_PARA_AGENTE.md, §1. Cada valor va con sus decimales
# publicados; "coincide" quiere decir que el valor recalculado, redondeado a esos decimales, es igual.
# Las medias van ± EE entre animales.
REFERENCIA_ENTREGADA = {
    "fecha": "2026-11-30",
    "fuente": "RESUMEN_ESTADISTICA_PARA_AGENTE.md, §1 (análisis por animal hecho en otra PC; scripts no disponibles aquí)",
    "metricas": {
        "total_branch_length_um": {"ctl_media": (97.8, 1), "ctl_ee": (15.0, 1), "hip_media": (62.0, 1), "hip_ee": (9.5, 1), "cambio_pct": (-37, 0), "p_welch": (0.103, 3), "p_perm": (0.143, 3), "p_informe_anterior": 0.018},
        "n_junctions": {"ctl_media": (13.9, 1), "ctl_ee": (2.5, 1), "hip_media": (8.5, 1), "hip_ee": (1.6, 1), "cambio_pct": (-39, 0), "p_welch": (0.130, 3), "p_perm": (0.143, 3), "p_informe_anterior": 0.031},
        "n_branches": {"ctl_media": (25.8, 1), "ctl_ee": (4.4, 1), "hip_media": (16.6, 1), "hip_ee": (2.6, 1), "cambio_pct": (-36, 0), "p_welch": (0.138, 3), "p_perm": (0.143, 3), "p_informe_anterior": 0.088},
        "ramification_index": {"ctl_media": (2.04, 2), "ctl_ee": (0.05, 2), "hip_media": (2.11, 2), "hip_ee": (0.04, 2), "cambio_pct": (3, 0), "p_welch": (0.321, 3), "p_perm": (0.400, 3), "p_informe_anterior": 0.044},
        "tortuosity_mean": {"ctl_media": (1.11, 2), "ctl_ee": (0.01, 2), "hip_media": (1.12, 2), "hip_ee": (0.01, 2), "cambio_pct": (1, 0), "p_welch": (0.226, 3), "p_perm": (0.286, 3), "p_informe_anterior": 0.534},
        "auc": {"ctl_media": (64.7, 1), "ctl_ee": (9.9, 1), "hip_media": (40.7, 1), "hip_ee": (6.2, 1), "cambio_pct": (-37, 0), "p_welch": (0.098, 3), "p_perm": (0.143, 3), "p_informe_anterior": 0.014},
        "critical_radius_um": {"ctl_media": (7.17, 2), "ctl_ee": (0.71, 2), "hip_media": (5.45, 2), "hip_ee": (0.28, 2), "cambio_pct": (-24, 0), "p_welch": (0.091, 3), "p_perm": (0.114, 3), "p_informe_anterior": 0.066},
        "peak_intersections": {"ctl_media": (7.69, 2), "ctl_ee": (0.74, 2), "hip_media": (6.34, 2), "hip_ee": (0.39, 2), "cambio_pct": (-18, 0), "p_welch": (0.175, 3), "p_perm": (0.200, 3), "p_informe_anterior": None},
    },
    "p_holm_todas": (0.725, 3),
    "curva_sholl_p_perm": (0.143, 3),
    "pca_hotelling_p_perm": (0.657, 3),
}


# ----------------------------------------------------------------------------------------------------------------
# Piezas con respuesta exacta (las prueban los tests con datos sintéticos)
# ----------------------------------------------------------------------------------------------------------------

def tanda_de(stem: str) -> str:
    """Tanda de inmunomarcación según el nombre del archivo. ``ctl 2501`` y ``ctl 2501 b`` no la dicen."""
    for t in TANDAS:
        if t in stem:
            return t
    return SIN_TANDA


def welch(ctl: Sequence[float], hip: Sequence[float], nivel: float = 0.95) -> dict:
    """t de Welch para hip − ctl: diferencia con su IC, t, gl y p bilateral; también en % de la media de ctl.

    El % no propaga la incertidumbre de la media CTL: es la diferencia y su IC divididos por esa media.
    """
    a, b = np.asarray(ctl, float), np.asarray(hip, float)
    d = b.mean() - a.mean()
    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
    se = math.sqrt(va + vb)
    if se == 0:
        gl, lo, hi, t, p = float("nan"), d, d, float("nan"), float("nan")
    else:
        gl = (va + vb) ** 2 / (va**2 / (len(a) - 1) + vb**2 / (len(b) - 1))
        q = stats.t.ppf(0.5 + nivel / 2, gl)
        lo, hi = d - q * se, d + q * se
        t = d / se
        p = float(2 * stats.t.sf(abs(t), gl))
    ref = a.mean()
    pct = (lambda x: 100 * x / ref) if ref != 0 else (lambda x: float("nan"))
    return {"estimacion": d, "ic95": [lo, hi], "ee": se, "gl": gl, "t": t, "p": p,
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


def asignaciones(n: int, n_tratado: int) -> list[np.ndarray]:
    """Todas las máscaras booleanas con ``n_tratado`` unidades tratadas de ``n``."""
    salida = []
    for idx in itertools.combinations(range(n), n_tratado):
        m = np.zeros(n, bool)
        m[list(idx)] = True
        salida.append(m)
    return salida


def p_minimo_permutacion(n1: int, n2: int) -> float:
    """p mínimo alcanzable con |diferencia de medias|: 1/C(n, n2) si los grupos difieren en tamaño, 2/C si no.

    Con tamaños iguales, una asignación y su complemento dan el mismo |diferencia|. Con 4 contra 3, el complemento de
    una asignación de 3 tratados tiene 4, así que no es otra asignación posible y la más extrema puede ser única.
    """
    m = math.comb(n1 + n2, n2)
    return (2 if n1 == n2 else 1) / m


def permutacion_exacta(ctl: Sequence[float], hip: Sequence[float]) -> dict:
    """Permutación exacta de etiquetas entre unidades con estadístico |media hip − media ctl|.

    p = proporción de asignaciones (incluida la observada) con |diferencia| ≥ la observada.
    """
    a, b = np.asarray(ctl, float), np.asarray(hip, float)
    x = np.r_[a, b]
    obs = abs(b.mean() - a.mean())
    ms = asignaciones(len(x), len(b))
    difs = np.array([abs(x[m].mean() - x[~m].mean()) for m in ms])
    p = float(np.mean(difs >= obs - 1e-12 * max(1.0, obs)))
    return {"p": p, "n_asignaciones": len(ms), "p_minimo_posible": p_minimo_permutacion(len(a), len(b)),
            "estadistico": "|media Hipoxia − media CTL|"}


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


def potencia_observada(d: float, n1: int, n2: int, alfa: float = ALFA) -> float:
    """Potencia de la t bilateral (varianzas iguales) para un efecto |d| con n1 y n2."""
    if not np.isfinite(d):
        return float("nan")
    return _pot_t(d, n1 + n2 - 2, math.sqrt(n1 * n2 / (n1 + n2)), alfa)


def potencia_t(n1: int, n2: int, alfa: float = ALFA, potencia: float = POTENCIA) -> dict:
    """Efecto mínimo detectable (d) con la t de varianzas iguales, bilateral, y la potencia para algunos d."""
    gl = n1 + n2 - 2
    k = math.sqrt(n1 * n2 / (n1 + n2))

    def pot(d: float) -> float:
        return _pot_t(d, gl, k, alfa)

    d_min = optimize.brentq(lambda d: pot(d) - potencia, 1e-6, 20)
    pmin = p_minimo_permutacion(n1, n2)
    return {"n": {REFERENCIA: n1, TRATADO: n2}, "alfa": alfa, "potencia_objetivo": potencia,
            "d_minimo_detectable": d_min, "potencia_para_d": {str(d): pot(d) for d in (0.5, 1.0, 1.5, 2.0)},
            "p_minimo_permutacion": pmin,
            "nota": (f"t de Student bilateral (t no central) sobre animales. Con {n1} contra {n2}, la permutación exacta "
                     f"no puede dar p menor que {pmin:.3f}.")}


def n_por_grupo(d: float, alfa: float = ALFA, potencia: float = POTENCIA, n_max: int = 10_000) -> int | None:
    """Animales por grupo (diseño balanceado) para detectar |d| con la t bilateral."""
    d = abs(d)
    if not np.isfinite(d) or d == 0:
        return None
    for n in range(2, n_max + 1):
        if _pot_t(d, 2 * n - 2, math.sqrt(n / 2), alfa) >= potencia:
            return n
    return None


def hotelling_t2(X: np.ndarray, tratado: np.ndarray) -> float:
    """T² de Hotelling de dos muestras con covarianza combinada (sin p paramétrico)."""
    a, b = X[~tratado], X[tratado]
    n1, n2 = len(a), len(b)
    S = ((n1 - 1) * np.cov(a.T) + (n2 - 1) * np.cov(b.T)) / (n1 + n2 - 2)
    d = a.mean(0) - b.mean(0)
    return float(n1 * n2 / (n1 + n2) * d @ np.linalg.solve(np.atleast_2d(S), d))


def hotelling_permutacion(X: np.ndarray, tratado: np.ndarray) -> dict:
    """T² observado y su p por permutación exacta de etiquetas entre unidades."""
    X = np.asarray(X, float)
    obs = hotelling_t2(X, tratado)
    ts = []
    for m in asignaciones(len(X), int(tratado.sum())):
        try:
            ts.append(hotelling_t2(X, m))
        except np.linalg.LinAlgError:
            ts.append(np.nan)
    ts = np.asarray(ts)
    return {"t2": obs, "p_perm": float(np.mean(ts[~np.isnan(ts)] >= obs - 1e-9 * max(1.0, obs))),
            "n_asignaciones": len(ts)}


# ----------------------------------------------------------------------------------------------------------------
# Modelos mixtos
# ----------------------------------------------------------------------------------------------------------------

def _ajustar(modelo, reml: bool = True):
    """Prueba los optimizadores en orden hasta que uno converja. Devuelve (resultado, optimizador, advertencias)."""
    ultimo, advertencias = None, []
    for metodo in OPTIMIZADORES:
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            try:
                r = modelo.fit(reml=reml, method=metodo)
            except Exception as e:  # noqa: BLE001
                advertencias.append(f"{metodo}: {type(e).__name__}: {e}")
                continue
        msgs = sorted({str(x.message).splitlines()[0] for x in w})
        ultimo = (r, metodo, msgs)
        if r.converged:
            return r, metodo, advertencias + msgs
        advertencias.append(f"{metodo}: no convergió")
    if ultimo is None:
        return None, None, advertencias
    return ultimo[0], ultimo[1], advertencias + ultimo[2]


def modelo_mixto(celulas: pd.DataFrame, metrica: str) -> dict:
    """Sensibilidad: ``y ~ grupo + tanda`` por célula, intercepto aleatorio por animal y preparado anidado (REML).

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
    try:
        m = smf.mixedlm(formula, d, groups=d["carpeta"], re_formula="1", vc_formula={"preparado": "0 + C(preparado)"})
    except Exception as e:  # noqa: BLE001
        return {**base, "ajustado": False, "convergio": False, "error": f"{type(e).__name__}: {e}"}
    r, metodo, advertencias = _ajustar(m)
    if r is None:
        return {**base, "ajustado": False, "convergio": False, "error": "; ".join(advertencias)}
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
                tanda[k.split("[T.")[1].rstrip("]")] = {"estimacion": float(r.params[k]), "ee": float(r.bse[k])}
    return {**base, "ajustado": True, "convergio": bool(r.converged), "optimizador": metodo, "advertencias": advertencias,
            "con_tanda": con_tanda, "referencia_tanda": sorted(d.tanda.unique())[0] if con_tanda else None,
            "diferencia": {"estimacion": b, "ee": se, "ic95": [b - q * se, b + q * se],
                           "p": float(2 * stats.t.sf(abs(b / se), gl)) if se > 0 else float("nan")},
            "icc_animal": v_animal / tot, "icc_preparado": v_prep / tot,
            "varianzas": {"animal": v_animal, "preparado": v_prep, "residual": v_res},
            "tanda": tanda}


def modelo_curva(curvas_animal: pd.DataFrame, df: int = 4, permutar: bool = True) -> dict:
    """Curva de Sholl por animal: ``y ~ grupo * cr(radio, df, centrado)`` con curva aleatoria por animal.

    ``curvas_animal`` tiene una fila por animal y radio (grupo, carpeta, radius_um, intersections). Los efectos
    aleatorios son un intercepto por animal y un coeficiente por animal para cada base spline (componentes de
    varianza independientes). Se informa el Wald χ² de los términos de grupo, total y de la interacción sola (forma),
    con su p asintótico y su p por permutación exacta de las etiquetas de grupo entre animales.
    """
    import statsmodels.formula.api as smf
    from patsy import dmatrix

    d = curvas_animal[["grupo", "carpeta", "radius_um", "intersections"]].dropna().reset_index(drop=True)
    base = {"formula": f"intersections ~ grupo * cr(radius_um, df={df}, constraints='center')",
            "aleatorios": "intercepto y un coeficiente por base spline, por animal (componentes de varianza)",
            "df_spline": df, "n_animales": int(d.carpeta.nunique()), "n_filas": int(len(d))}
    try:
        B = np.asarray(dmatrix(f"cr(radius_um, df={df}, constraints='center') - 1", d, return_type="dataframe"))
    except Exception as e:  # noqa: BLE001
        return {**base, "ajustado": False, "error": f"Bases spline: {type(e).__name__}: {e}"}
    k = B.shape[1]
    nombres = [f"B{j + 1}" for j in range(k)]
    for j, n in enumerate(nombres):
        d[n] = B[:, j]
    suma = " + ".join(nombres)
    animales = d.groupby("carpeta").grupo.first()
    if animales.value_counts().reindex(GRUPOS).fillna(0).min() < 2:
        return {**base, "ajustado": False, "error": "Hacen falta al menos dos animales por grupo."}

    def wald(hip: set[str]):
        dd = d.assign(hip=d.carpeta.isin(hip).astype(float))
        m = smf.mixedlm(f"intersections ~ hip * ({suma})", dd, groups=dd["carpeta"], re_formula="1",
                        vc_formula={n.lower(): f"0 + {n}" for n in nombres})
        r, metodo, adv = _ajustar(m)
        if r is None:
            raise RuntimeError("; ".join(adv))
        fe = r.fe_params
        V = r.cov_params().loc[fe.index, fe.index]
        tot = [c for c in fe.index if c.startswith("hip")]
        inter = [c for c in tot if ":" in c]

        def chi2(cols):
            b = fe[cols].to_numpy()
            return float(b @ np.linalg.solve(V.loc[cols, cols].to_numpy(), b))

        return chi2(tot), chi2(inter), len(tot), len(inter), r, metodo, adv

    hip_obs = set(animales[animales == TRATADO].index)
    try:
        w_tot, w_int, gl_tot, gl_int, r, metodo, adv = wald(hip_obs)
    except Exception as e:  # noqa: BLE001
        return {**base, "ajustado": False, "error": f"{type(e).__name__}: {e}"}
    salida = {**base, "ajustado": True, "convergio": bool(r.converged), "optimizador": metodo, "advertencias": adv,
              "wald_grupo_total": {"chi2": w_tot, "gl": gl_tot, "p_asintotico": float(stats.chi2.sf(w_tot, gl_tot))},
              "wald_interaccion": {"chi2": w_int, "gl": gl_int, "p_asintotico": float(stats.chi2.sf(w_int, gl_int))}}
    if permutar:
        lista = list(animales.index)
        n_hip = len(hip_obs)
        tot_p, int_p, fallos = [], [], 0
        for idx in itertools.combinations(lista, n_hip):
            try:
                a, b, *_ = wald(set(idx))
                tot_p.append(a)
                int_p.append(b)
            except Exception:  # noqa: BLE001
                fallos += 1
        tot_p, int_p = np.asarray(tot_p), np.asarray(int_p)
        salida["wald_grupo_total"]["p_perm"] = float(np.mean(tot_p >= w_tot - 1e-9 * max(1, w_tot))) if len(tot_p) else None
        salida["wald_interaccion"]["p_perm"] = float(np.mean(int_p >= w_int - 1e-9 * max(1, w_int))) if len(int_p) else None
        salida["permutacion"] = {"n_asignaciones": math.comb(len(lista), n_hip), "ajustes_fallidos": fallos}
    return salida


# ----------------------------------------------------------------------------------------------------------------
# Tablas de entrada (la lectura es la de resumen)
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


def por_animal(celulas: pd.DataFrame, metrica: str, agregacion: str = "media_celulas") -> pd.DataFrame:
    """Un valor por animal (columnas grupo, carpeta, n_preparados, n_celulas, <metrica>), sólo con células con valor."""
    if metrica not in celulas.columns:
        celulas = celulas.assign(**{metrica: np.nan})
    validas = celulas.dropna(subset=[metrica])
    if agregacion == "mediana_preparado":
        return resumen.por_carpeta(resumen.por_preparado(validas, [metrica]), [metrica])
    if agregacion != "media_celulas":
        raise KeyError(agregacion)
    g = validas.groupby(["grupo", "carpeta"], sort=True)
    salida = g[[metrica]].mean()
    salida.insert(0, "n_preparados", g.preparado.nunique())
    salida.insert(1, "n_celulas", g.size())
    return salida.reset_index()


def curvas_por_animal(curvas: pd.DataFrame, agregacion: str = "media_celulas") -> pd.DataFrame:
    """Curva de Sholl de cada animal: media de todas sus células (principal) o media de las curvas de sus preparados."""
    if agregacion == "mediana_preparado":
        return resumen.sholl_por_nivel(curvas)["carpetas"]
    if curvas.empty:
        return pd.DataFrame(columns=["grupo", "carpeta", "radius_um", "intersections", "n_celulas"])
    c = curvas.assign(celula=curvas.preparado + "#" + curvas.label.astype(str))
    return c.groupby(["grupo", "carpeta", "radius_um"], sort=True).agg(
        intersections=("intersections", "mean"), n_celulas=("celula", "nunique")).reset_index()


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

def _escalares(anim: pd.DataFrame, clave: str) -> dict:
    a = anim.loc[anim.grupo == REFERENCIA, clave].dropna().to_numpy(float)
    b = anim.loc[anim.grupo == TRATADO, clave].dropna().to_numpy(float)
    salida = {"animales": [{"grupo": r.grupo, "animal": r.carpeta, "valor": float(r[clave]),
                            "n_preparados": int(r.n_preparados), "n_celulas": int(r.n_celulas)} for _, r in anim.iterrows()]}
    if len(a) < 2 or len(b) < 2:
        salida["error"] = "Hacen falta al menos dos animales con datos por grupo."
        return salida
    g = hedges_g(a, b)
    salida.update({
        "por_grupo": {grp: {"media": float(v.mean()), "de": float(v.std(ddof=1)), "ee": float(v.std(ddof=1) / math.sqrt(len(v))),
                            "min": float(v.min()), "max": float(v.max()), "n": int(len(v))}
                      for grp, v in ((REFERENCIA, a), (TRATADO, b))},
        "welch": welch(a, b),
        "hedges_g": g,
        "potencia": {"observada": potencia_observada(g["estimacion"], len(a), len(b)),
                     "n_por_grupo_para_80": n_por_grupo(g["estimacion"])},
        "permutacion": permutacion_exacta(a, b),
    })
    return salida


def _concordancia(clave: str, r: dict) -> dict | None:
    ref = REFERENCIA_ENTREGADA["metricas"].get(clave)
    if ref is None or "welch" not in r:
        return None
    pg = r["por_grupo"]
    calc = {"ctl_media": pg[REFERENCIA]["media"], "ctl_ee": pg[REFERENCIA]["ee"], "hip_media": pg[TRATADO]["media"],
            "hip_ee": pg[TRATADO]["ee"], "cambio_pct": r["welch"]["porcentaje"], "p_welch": r["welch"]["p"],
            "p_perm": r["permutacion"]["p"]}
    campos, difieren, fuera_de_redondeo = {}, [], []
    for k, v in calc.items():
        valor, dec = ref[k]
        ok = round(v, dec) == round(valor, dec)
        campos[k] = {"entregado": valor, "recalculado": v, "coincide": ok}
        if not ok:
            difieren.append(k)
            if abs(v - valor) > 10 ** (-dec) + 1e-12:  # más de una unidad del último decimal publicado
                fuera_de_redondeo.append(k)
    nota = None
    if difieren and not fuera_de_redondeo:
        nota = ("Difiere sólo en el redondeo de " + ", ".join(difieren) + " (menos de una unidad del último decimal "
                "publicado); el resto coincide.")
    return {"campos": campos, "coincide": not difieren, "coincide_salvo_redondeo": not fuera_de_redondeo,
            "difieren": difieren, "nota": nota, "p_informe_anterior": ref.get("p_informe_anterior")}


def _metrica(celulas: pd.DataFrame, info: dict, mixto: bool) -> dict:
    clave = info["clave"]
    anim = por_animal(celulas, clave, "media_celulas")
    sens = por_animal(celulas, clave, "mediana_preparado")
    prep = resumen.por_preparado(celulas.dropna(subset=[clave]) if clave in celulas.columns else celulas.iloc[0:0], [clave])
    salida = {
        **info,
        "rol": "principal_propuesta" if clave in PRINCIPALES else "exploratoria",
        "familia_holm": clave in FAMILIA_HOLM,
        "agregacion": "media_celulas",
        "n": {g: {"animales": int((anim.grupo == g).sum()), "preparados": int((prep.grupo == g).sum()),
                  "celulas": int(anim.loc[anim.grupo == g, "n_celulas"].sum())} for g in GRUPOS},
        **_escalares(anim, clave),
    }
    s = _escalares(sens, clave)
    salida["sensibilidad_mediana_preparado"] = {k: s[k] for k in ("animales", "por_grupo", "welch", "hedges_g", "permutacion", "error") if k in s}
    salida["referencia_entregada"] = _concordancia(clave, salida)
    if mixto and "welch" in salida:
        salida["sensibilidad_mixto_tanda"] = modelo_mixto(celulas, clave)
    return salida


def _sholl(curvas: pd.DataFrame, modelo: bool) -> dict:
    anim = curvas_por_animal(curvas, "media_celulas")
    por_grupo = (anim.groupby(["grupo", "radius_um"]).intersections
                 .agg(media="mean", min="min", max="max", n_animales="count").reset_index())
    salida = {
        "nota": ("Curva de cada animal = media de las curvas de todas sus células. Por grupo: media de los animales "
                 "y su rango (mín-máx) en cada radio. Sin pruebas radio por radio."),
        "curvas_por_animal": [{"grupo": r.grupo, "animal": r.carpeta, "radius_um": float(r.radius_um),
                               "intersections": float(r.intersections), "n_celulas": int(r.n_celulas)}
                              for r in anim.itertuples()],
        "por_grupo": [{"grupo": r.grupo, "radius_um": float(r.radius_um), "media": float(r.media), "min": float(r.min),
                       "max": float(r.max), "n_animales": int(r.n_animales)} for r in por_grupo.itertuples()],
        "resumenes_por_celula": ["auc", "critical_radius_um", "peak_intersections", METRICA_RADIO_MAX["clave"]],
    }
    if modelo and not anim.empty:
        salida["modelos"] = [modelo_curva(anim, df=df) for df in SPLINE_DF]
        principal = salida["modelos"][0]
        ref, dec = REFERENCIA_ENTREGADA["curva_sholl_p_perm"]
        p = principal.get("wald_grupo_total", {}).get("p_perm")
        salida["referencia_entregada"] = {"p_perm": ref, "recalculado": p,
                                          "coincide": p is not None and round(p, dec) == round(ref, dec)}
    return salida


def _pca(celulas: pd.DataFrame, variables: list[str] = PCA_VARIABLES) -> dict:
    variables = [v for v in variables if v in celulas.columns]
    if len(variables) < 2:
        return {"error": "Faltan variables para el PCA."}
    validas = celulas.dropna(subset=variables)
    g = validas.groupby(["grupo", "carpeta"], sort=True)
    anim = g[variables].mean().reset_index()
    if anim.groupby("grupo").size().reindex(GRUPOS).fillna(0).min() < 2 or len(anim) <= len(variables) + 1:
        return {"error": "Faltan animales para el PCA."}
    X = anim[variables].to_numpy(float)
    mu, de = X.mean(0), X.std(0, ddof=1)
    de[de == 0] = 1.0
    Z = (X - mu) / de
    _, s, vt = np.linalg.svd(Z, full_matrices=False)
    var = s**2 / (s**2).sum()
    k = min(2, len(var))
    puntaje = Z @ vt[:k].T
    prep = resumen.por_preparado(validas, variables).dropna(subset=variables)
    fondo = ((prep[variables].to_numpy(float) - mu) / de) @ vt[:k].T
    tratado = (anim.grupo == TRATADO).to_numpy()
    h = hotelling_permutacion(Z, tratado)
    ref, dec = REFERENCIA_ENTREGADA["pca_hotelling_p_perm"]
    return {
        "nota": ("PCA descriptivo sobre la media de células de cada animal, con las variables estandarizadas por los "
                 "animales; los preparados (medianas) se proyectan en los mismos ejes como fondo. El T² de Hotelling se "
                 "calcula sobre las variables (no sobre las componentes) y su p es por permutación exacta de etiquetas "
                 "entre animales; no se informa el p paramétrico."),
        "variables": variables,
        "varianza_explicada": var[:k].tolist(),
        "cargas": {f"PC{i+1}": dict(zip(variables, vt[i].tolist())) for i in range(k)},
        "animales": [{"grupo": r.grupo, "animal": r.carpeta, **{f"PC{i+1}": float(puntaje[j, i]) for i in range(k)}}
                     for j, r in enumerate(anim.itertuples())],
        "preparados": [{"grupo": r.grupo, "animal": r.carpeta, "preparado": r.preparado,
                        **{f"PC{i+1}": float(fondo[j, i]) for i in range(k)}} for j, r in enumerate(prep.itertuples())],
        "hotelling": {**h, "referencia_entregada": {"p_perm": ref, "coincide": round(h["p_perm"], dec) == round(ref, dec)}},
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
        "agregacion": AGREGACIONES["media_celulas"],
        "agregacion_sensibilidad": AGREGACIONES["mediana_preparado"],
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
    for paquete in ("numpy", "scipy", "pandas", "statsmodels", "patsy"):
        try:
            versiones[paquete] = md.version(paquete)
        except md.PackageNotFoundError:
            versiones[paquete] = None
    return {"fecha": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "commit": corrida._commit(), "astrocitos": __version__,
            "version_inferencia": VERSION, "huella_entradas": huella_entradas,
            "entradas": [corrida.ARCHIVOS[k] for k in ENTRADAS], "versiones": versiones}


def _avisos(diseno: dict) -> list[str]:
    n = diseno["n"]
    n1, n2 = n[REFERENCIA]["animales"], n[TRATADO]["animales"]
    m = math.comb(n1 + n2, n2) if n1 and n2 else 0
    pmin = p_minimo_permutacion(n1, n2) if m else float("nan")
    return [
        f"Unidad experimental: el animal (n = {n1} CTL y {n2} hipoxia). Cada animal vale la media de sus células; "
        "preparados y células son submuestras, no réplicas.",
        f"La permutación exacta tiene {m} asignaciones y su p mínimo es {pmin:.3f} (1/{m}: con grupos de distinto tamaño "
        "la asignación más extrema puede ser única). Se informan estimaciones con IC, no significancia.",
        f"Holm sobre las {len(FAMILIA_HOLM)} métricas del análisis entregado, con los p de Welch. Longitud total y AUC "
        "de Sholl se proponen como principales a posteriori (no preregistradas). Las métricas fuera de esa familia se "
        "informan sin ajuste y como descriptivas.",
        "Sensibilidad: la agregación mediana por preparado → media por animal y el modelo mixto por célula con tanda.",
        "Curva de Sholl: modelo mixto con curva aleatoria por animal y p por permutación de animales. Sin pruebas "
        "radio por radio.",
        "PCA descriptivo. Hotelling T² con p por permutación de animales.",
        diseno["tandas"]["nota"],
    ]


def analizar(preparados: Iterable[imagenes.Preparado] | None = None, carpeta=corrida.carpeta_oficial,
             mixto: bool = True, modelo_sholl: bool = True) -> dict:
    """Todo el análisis, como dict serializable a JSON. No escribe nada."""
    preparados = list(imagenes.listar_preparados() if preparados is None else preparados)
    h = huella(preparados, carpeta)
    celulas, curvas = tablas(preparados, carpeta)
    diseno = _diseno(celulas)
    metricas = [_metrica(celulas, info, mixto) for info in METRICAS]
    familia = [m for m in metricas if m["familia_holm"] and "welch" in m]
    ps = [m["welch"]["p"] for m in familia]
    for m, q in zip(familia, holm(ps) if ps else []):
        m["welch"]["p_holm"] = q
    ref_holm, dec = REFERENCIA_ENTREGADA["p_holm_todas"]
    n1, n2 = diseno["n"][REFERENCIA]["animales"], diseno["n"][TRATADO]["animales"]
    resultado = {
        "procedencia": _procedencia(h),
        "diseno": diseno,
        "avisos": _avisos(diseno),
        "metricas_principales_propuestas": PRINCIPALES,
        "familia_holm": {"metricas": [m["clave"] for m in familia], "p_de": "t de Welch sobre animales",
                         "referencia_entregada": {"p_holm_todas": ref_holm,
                                                  "coincide": bool(familia) and all(round(m["welch"]["p_holm"], dec) == ref_holm for m in familia)}},
        "metricas": metricas,
        "potencia": potencia_t(n1, n2) if min(n1, n2) >= 2 else None,
        "sholl": _sholl(curvas, modelo_sholl),
        "pca": _pca(celulas),
        "referencia_entregada": {"fecha": REFERENCIA_ENTREGADA["fecha"], "fuente": REFERENCIA_ENTREGADA["fuente"]},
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
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    return x
