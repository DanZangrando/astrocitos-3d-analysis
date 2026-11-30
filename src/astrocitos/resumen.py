"""Resúmenes descriptivos entre grupos, por nivel: célula, preparado y carpeta. Sin pruebas de hipótesis.

La unidad experimental (animal o camada) está en revisión (``docs/estadistica/``). Mientras tanto se describe cada nivel
por separado y se dice su n:

- **Célula:** cada astrocito medido. No son independientes entre sí.
- **Preparado:** cada archivo de ``data/raw``; su valor es la **mediana** de sus células.
- **Carpeta:** ``data/raw/<grupo>/<carpeta>`` (el ``individual`` de la página 06 de Streamlit); su valor es la **media de
  las medianas** de sus preparados, para que cada preparado pese lo mismo aunque tenga más células.

La tabla por célula se arma como ``load_all_metrics`` de la página 06: esqueleto, Sholl y métricas de núcleo
de los candidatos, unidas por etiqueta.
"""

from __future__ import annotations

from collections.abc import Iterable
from pathlib import Path

import numpy as np
import pandas as pd

from . import corrida
from .imagenes import Preparado

# Las mismas métricas que ofrecía la página 06, en el mismo orden.
METRICAS: list[dict] = [
    {"clave": "critical_radius_um", "etiqueta": "Radio crítico de Sholl", "unidad": "µm", "grupo": "Sholl"},
    {"clave": "peak_intersections", "etiqueta": "Intersecciones máximas de Sholl", "unidad": "cruces", "grupo": "Sholl"},
    {"clave": "auc", "etiqueta": "Área bajo la curva de Sholl", "unidad": "cruces·µm", "grupo": "Sholl"},
    {"clave": "total_branch_length_um", "etiqueta": "Longitud total del esqueleto", "unidad": "µm", "grupo": "Topología"},
    {"clave": "n_endpoints", "etiqueta": "Terminaciones", "unidad": "", "grupo": "Topología"},
    {"clave": "n_branches", "etiqueta": "Ramas", "unidad": "", "grupo": "Topología"},
    {"clave": "n_junctions", "etiqueta": "Uniones (píxeles de grado > 2)", "unidad": "", "grupo": "Topología"},
    {"clave": "mean_branch_length_um", "etiqueta": "Longitud media de rama", "unidad": "µm", "grupo": "Longitud de ramas"},
    {"clave": "branch_length_std_um", "etiqueta": "Desvío de la longitud de rama", "unidad": "µm", "grupo": "Longitud de ramas"},
    {"clave": "branch_length_p75_um", "etiqueta": "Percentil 75 de la longitud de rama", "unidad": "µm", "grupo": "Longitud de ramas"},
    {"clave": "ramification_index", "etiqueta": "Índice de ramificación (ramas/uniones)", "unidad": "", "grupo": "Índices"},
    {"clave": "tortuosity_mean", "etiqueta": "Tortuosidad media", "unidad": "", "grupo": "Índices"},
    {"clave": "tortuosity_std", "etiqueta": "Desvío de la tortuosidad", "unidad": "", "grupo": "Índices"},
    {"clave": "nucleus_volume_um3", "etiqueta": "Volumen nuclear", "unidad": "µm³", "grupo": "Núcleo"},
]
CLAVES_METRICAS = [m["clave"] for m in METRICAS]
GRUPOS = ["CTL", "Hypoxia"]
ID = ["grupo", "carpeta", "preparado"]


def _leer(ruta: Path, **kw) -> pd.DataFrame | None:
    try:
        return pd.read_csv(ruta, **kw) if ruta.exists() else None
    except Exception:
        return None


def tabla_celulas(preparados: Iterable[Preparado], carpeta=corrida.carpeta_oficial) -> pd.DataFrame:
    """Una fila por astrocito con esqueleto analizado (o con Sholl si falta el esqueleto)."""
    filas = []
    for p in preparados:
        od = carpeta(p.stem)
        ident = {"grupo": p.grupo, "carpeta": p.carpeta, "preparado": p.stem}
        skel = _leer(od / corrida.ARCHIVOS["skeleton_summary"])
        sholl = _leer(od / corrida.ARCHIVOS["sholl_summary"])
        nuc = _leer(od / corrida.ARCHIVOS["03_metrics"])
        if skel is not None and not skel.empty:
            df = skel.copy()
            if sholl is not None and not sholl.empty:
                df = df.merge(sholl, on="label", how="left")
        elif sholl is not None and not sholl.empty:
            df = sholl.copy()
        else:
            continue
        if nuc is not None and not nuc.empty and "is_astrocyte_candidate" in nuc.columns:
            cand = nuc[nuc["is_astrocyte_candidate"] == True].copy()  # noqa: E712 (columna leída como bool u objeto)
            cand["label"] = cand["label"].astype(int)
            df = df.merge(cand, on="label", how="left")
        for k, v in ident.items():
            df[k] = v
        filas.append(df)
    if not filas:
        return pd.DataFrame(columns=ID + ["label"])
    df = pd.concat(filas, ignore_index=True)
    return df[ID + [c for c in df.columns if c not in ID]]


def curvas_sholl(preparados: Iterable[Preparado], carpeta=corrida.carpeta_oficial) -> pd.DataFrame:
    """Curvas de Sholl por célula (``sholl_2d_native.csv``, como la página 06)."""
    filas = []
    for p in preparados:
        df = _leer(carpeta(p.stem) / corrida.ARCHIVOS["sholl_curves_native"], usecols=["label", "radius_um", "intersections"])
        if df is None or df.empty:
            continue
        df["grupo"], df["carpeta"], df["preparado"] = p.grupo, p.carpeta, p.stem
        filas.append(df)
    if not filas:
        return pd.DataFrame(columns=ID + ["label", "radius_um", "intersections"])
    return pd.concat(filas, ignore_index=True)


def por_preparado(celulas: pd.DataFrame, metricas: list[str] | None = None) -> pd.DataFrame:
    """Mediana de cada métrica por preparado, con cuántas células entran en cada una."""
    metricas = [m for m in (metricas or CLAVES_METRICAS) if m in celulas.columns]
    if celulas.empty:
        return pd.DataFrame(columns=ID + ["n_celulas"] + metricas)
    g = celulas.groupby(ID, sort=True)
    salida = g[metricas].median()
    salida.insert(0, "n_celulas", g.size())
    for m in metricas:
        salida[f"n_{m}"] = g[m].count()
    return salida.reset_index()


def por_carpeta(preparados: pd.DataFrame, metricas: list[str] | None = None) -> pd.DataFrame:
    """Media de las medianas por preparado, por carpeta, con cuántos preparados y células entran."""
    metricas = [m for m in (metricas or CLAVES_METRICAS) if m in preparados.columns]
    claves = ["grupo", "carpeta"]
    if preparados.empty:
        return pd.DataFrame(columns=claves + ["n_preparados", "n_celulas"] + metricas)
    g = preparados.groupby(claves, sort=True)
    salida = g[metricas].mean()
    salida.insert(0, "n_preparados", g.size())
    salida.insert(1, "n_celulas", g["n_celulas"].sum())
    for m in metricas:
        salida[f"n_preparados_{m}"] = g[m].count()
    return salida.reset_index()


def resumen_metrica(celulas: pd.DataFrame, metrica: str) -> dict:
    """Los tres niveles de una métrica, con su n por grupo. Las filas sin valor no cuentan en ningún nivel."""
    if metrica not in CLAVES_METRICAS:
        raise KeyError(metrica)
    if metrica not in celulas.columns:
        celulas = celulas.assign(**{metrica: np.nan})
    validas = celulas.dropna(subset=[metrica])[ID + ["label", metrica]]
    prep = por_preparado(validas, [metrica])
    carp = por_carpeta(prep, [metrica])
    n = {}
    for grupo in GRUPOS:
        n[grupo] = {
            "celulas": int((validas.grupo == grupo).sum()),
            "preparados": int((prep.grupo == grupo).sum()),
            "carpetas": int((carp.grupo == grupo).sum()),
        }
    return {
        "metrica": next(m for m in METRICAS if m["clave"] == metrica),
        "n": n,
        "celulas": validas.rename(columns={metrica: "valor"}).to_dict("records"),
        "preparados": prep[ID + ["n_celulas", metrica]].rename(columns={metrica: "valor"}).to_dict("records"),
        "carpetas": carp[["grupo", "carpeta", "n_preparados", "n_celulas", metrica]].rename(columns={metrica: "valor"}).to_dict("records"),
    }


def sholl_por_nivel(curvas: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """Curva media por preparado (media de sus células en cada radio) y por carpeta (media de sus preparados)."""
    if curvas.empty:
        vacia = pd.DataFrame(columns=["grupo", "carpeta", "radius_um", "intersections"])
        return {"preparados": vacia.assign(preparado=[], n_celulas=[]), "carpetas": vacia.assign(n_preparados=[])}
    prep = curvas.groupby(ID + ["radius_um"], sort=True).agg(intersections=("intersections", "mean"), n_celulas=("label", "nunique")).reset_index()
    carp = prep.groupby(["grupo", "carpeta", "radius_um"], sort=True).agg(intersections=("intersections", "mean"), n_preparados=("preparado", "nunique")).reset_index()
    return {"preparados": prep, "carpetas": carp}


def conteo_por_grupo(celulas: pd.DataFrame) -> dict:
    """Cuántas carpetas, preparados y células hay en cada grupo, sin mirar ninguna métrica."""
    return {
        g: {
            "carpetas": int(celulas.loc[celulas.grupo == g, "carpeta"].nunique()),
            "preparados": int(celulas.loc[celulas.grupo == g, "preparado"].nunique()),
            "celulas": int((celulas.grupo == g).sum()),
        }
        for g in GRUPOS
    }
