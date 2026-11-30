"""Carga de tablas por célula con la jerarquía explícita.

Jerarquía: grupo > carpeta (animal o camada, sin resolver) > preparado (imagen) > célula > radio.
La tanda de inmunomarcación (26-07-23 / 01-08-23) se lee del nombre del archivo y
está cruzada con la carpeta (casi todas las carpetas tienen imágenes de las dos tandas).

Uso: importado por los otros scripts. ROOT se pasa por argumento o variable de entorno.
"""
from __future__ import annotations

import os
import re
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(os.environ.get("ASTRO_ROOT", sys.argv[1] if len(sys.argv) > 1 else ".")).resolve()
RAW = ROOT / "data" / "raw"
PROC = ROOT / "data" / "processed"


def tanda_de(nombre: str) -> str:
    if "26-07-23" in nombre:
        return "26-07-23"
    if "01-08-23" in nombre:
        return "01-08-23"
    return "sin_tanda"


def listar_preparados() -> pd.DataFrame:
    filas = []
    for sub, grupo in (("CTL", "CTL"), ("hip", "Hipoxia")):
        for p in sorted((RAW / sub).rglob("*.tif")):
            filas.append(
                dict(
                    grupo=grupo,
                    carpeta=p.parent.name,
                    preparado=p.stem,
                    tanda=tanda_de(p.stem),
                    procesado=(PROC / p.stem).is_dir(),
                )
            )
    return pd.DataFrame(filas)


def celulas() -> pd.DataFrame:
    """Una fila por célula: esqueleto + resumen de Sholl (merge por label dentro del preparado)."""
    prep = listar_preparados()
    out = []
    for r in prep.itertuples():
        d = PROC / r.preparado
        sk = pd.read_csv(d / "skeletons" / "summary.csv")
        sh = pd.read_csv(d / "sholl_summary.csv")
        m = sk.merge(sh, on="label", how="outer", indicator=True)
        m["merge_ok"] = m["_merge"] == "both"
        m = m.drop(columns="_merge")
        for c in ("grupo", "carpeta", "preparado", "tanda"):
            m[c] = getattr(r, c)
        out.append(m)
    df = pd.concat(out, ignore_index=True)
    df["celula"] = df["preparado"] + "#" + df["label"].astype(str)
    return df


def nucleos() -> pd.DataFrame:
    prep = listar_preparados()
    out = []
    for r in prep.itertuples():
        n = pd.read_csv(PROC / r.preparado / "03_nucleus_metrics.csv")
        for c in ("grupo", "carpeta", "preparado", "tanda"):
            n[c] = getattr(r, c)
        out.append(n)
    return pd.concat(out, ignore_index=True)


def curvas_sholl() -> pd.DataFrame:
    prep = listar_preparados()
    out = []
    for r in prep.itertuples():
        c = pd.read_csv(PROC / r.preparado / "sholl_2d_native.csv", usecols=["label", "radius_um", "intersections"])
        for k in ("grupo", "carpeta", "preparado", "tanda"):
            c[k] = getattr(r, k)
        out.append(c)
    df = pd.concat(out, ignore_index=True)
    df["celula"] = df["preparado"] + "#" + df["label"].astype(str)
    return df
