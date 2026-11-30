"""API de la app: rutas finas sobre ``astrocitos``. No calcula ciencia: lee resultados, arma vistas y lanza tareas.

Corre en 127.0.0.1. No acepta rutas del usuario: los preparados se nombran por su stem y se buscan en data/raw.
"""

from __future__ import annotations

import importlib.metadata as md
import io
import json
import math
from pathlib import Path
from typing import Literal

import pandas as pd
import yaml
from fastapi import FastAPI, HTTPException, Query
from fastapi.responses import Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel

from astrocitos import celulas, corrida, estados, imagenes, inferencia, parametros, resumen, rutas, trabajo, visor, vistas
from astrocitos.segmentacion import cellpose_disponible

from . import modelos as m
from . import pipeline as pl

app = FastAPI(title="Astrocitos GFAP+ · hipoxia y control", version="0.1.0")
WEB = rutas.raiz() / "web" / "out"


def _version(paquete: str) -> str | None:
    try:
        return md.version(paquete)
    except md.PackageNotFoundError:
        return None


def _preparado(stem: str) -> imagenes.Preparado:
    try:
        return imagenes.buscar(stem)
    except KeyError:
        raise HTTPException(404, "Ese preparado no está en data/raw") from None


def _fuente(stem: str, fuente: str) -> Path:
    """La carpeta de salida que se mira: la corrida oficial o una tarea de calibración."""
    if fuente == "oficial":
        return corrida.carpeta_oficial(stem)
    try:
        estado = trabajo.leer(fuente)
    except KeyError:
        raise HTTPException(404, "Esa tarea no existe") from None
    if estado["pedido"]["destino"] != "calibracion" or stem not in estado["pedido"]["preparados"]:
        raise HTTPException(404, "Esa tarea no calibró este preparado")
    return trabajo.carpeta_salida(estado, stem)


def _sin_nan(x):
    """NaN e infinitos pasan a null: JSON no los admite."""
    if isinstance(x, dict):
        return {k: _sin_nan(v) for k, v in x.items()}
    if isinstance(x, list):
        return [_sin_nan(v) for v in x]
    if isinstance(x, float) and not math.isfinite(x):
        return None
    if hasattr(x, "item"):  # escalares de numpy
        return _sin_nan(x.item())
    return x


def _registros(df: pd.DataFrame) -> list[dict]:
    return json.loads(df.to_json(orient="records"))


def _leer_csv(ruta: Path) -> list[dict]:
    if not ruta.exists():
        return []
    return _registros(pd.read_csv(ruta))


@app.get("/api/salud", response_model=m.Salud)
def salud():
    return {
        "cellpose": cellpose_disponible(),
        "napari": visor.disponible(),
        "pipeline_yaml": rutas.pipeline_yaml().exists(),
        "versiones": {p: _version(p) for p in ("astrocitos", "numpy", "scipy", "scikit-image", "skan", "tifffile", "pandas", "cellpose", "torch", "napari", "fastapi")},
        "grupos": estados.GRUPOS,
        "canales": estados.CANALES,
        "capas": estados.CAPAS,
        "fondos": estados.FONDOS,
    }


@app.get("/api/pasos", response_model=m.Pasos)
def pasos():
    return {"pasos": parametros.esquema(), "oficiales": parametros.oficiales(), "sin_efecto": parametros.SIN_EFECTO,
            "archivo": rutas.parametros_oficiales().relative_to(rutas.raiz()).as_posix()}


class PedidoParametros(BaseModel):
    parametros: dict


@app.put("/api/parametros/oficiales")
def guardar_oficiales(pedido: PedidoParametros):
    try:
        return {"oficiales": parametros.guardar_oficiales(pedido.parametros)}
    except ValueError as err:
        raise HTTPException(422, str(err)) from None


@app.get("/api/preparados", response_model=list[m.PreparadoResumen])
def preparados():
    salida = []
    for p in imagenes.listar_preparados():
        od = corrida.carpeta_oficial(p.stem)
        salida.append({"stem": p.stem, "grupo": p.grupo, "carpeta": p.carpeta, "archivo": p.relativa,
                       "estado": corrida.estado_preparado(od)})
    return salida


def _conteos(od: Path) -> dict:
    n = {"nucleos": None, "candidatos_gfap": None, "finales": None, "esqueletos": None, "sholl": None}
    met = od / corrida.ARCHIVOS["03_metrics"]
    if met.exists():
        df = pd.read_csv(met)
        n["nucleos"] = int(len(df))
        n["candidatos_gfap"] = int(df["is_astrocyte_candidate"].sum())
    f2 = od / corrida.ARCHIVOS["04_2d"]
    f3 = od / corrida.ARCHIVOS["04"]
    if f3.exists() or f2.exists():
        import numpy as np

        n["finales"] = int(len(np.unique(vistas.mascara(f3 if f3.exists() else f2))) - 1)
    for k, a in (("esqueletos", "skeleton_summary"), ("sholl", "sholl_summary")):
        ruta = od / corrida.ARCHIVOS[a]
        if ruta.exists():
            n[k] = int(len(pd.read_csv(ruta)))
    return n


@app.get("/api/preparados/{stem}", response_model=m.PreparadoDetalle)
def preparado(stem: str, fuente: str = "oficial"):
    p = _preparado(stem)
    od = _fuente(stem, fuente)
    prov = od / "procedencia.json"
    return {
        "stem": p.stem, "grupo": p.grupo, "carpeta": p.carpeta, "archivo": p.relativa,
        "metadatos": imagenes.metadatos(p.ruta),
        "estado": corrida.estado_preparado(od),
        "conteos": _conteos(od),
        "salida": od.relative_to(rutas.raiz()).as_posix(),
        "procedencia": json.loads(prov.read_text()) if prov.exists() else None,
        "capas": {k: (od / v["archivo"]).exists() for k, v in estados.CAPAS.items()},
    }


@app.get("/api/preparados/{stem}/vista")
def vista(stem: str, fondo: str = "compuesto", capa: str | None = None, z: int | None = Query(None, ge=0),
          fuente: str = "oficial", ancho: int = Query(768, ge=128, le=2048)):
    """PNG reducido: fondo y una capa encima. Sin ``z``, proyección máxima."""
    p = _preparado(stem)
    od = _fuente(stem, fuente)
    try:
        png = vistas.vista(p.ruta, od, fondo, capa, z, parametros.oficiales(), ancho)
    except FileNotFoundError as err:
        raise HTTPException(404, str(err)) from None
    except ValueError as err:
        raise HTTPException(422, str(err)) from None
    return Response(png, media_type="image/png", headers={"Cache-Control": "no-store"})


@app.get("/api/preparados/{stem}/nucleos")
def nucleos(stem: str, fuente: str = "oficial"):
    _preparado(stem)
    od = _fuente(stem, fuente)
    return {"archivo": corrida.ARCHIVOS["03_metrics"], "filas": _leer_csv(od / corrida.ARCHIVOS["03_metrics"])}


@app.get("/api/preparados/{stem}/esqueleto")
def esqueleto(stem: str, fuente: str = "oficial"):
    _preparado(stem)
    od = _fuente(stem, fuente)
    return {
        "archivos": {k: corrida.ARCHIVOS[k] for k in ("skeleton_summary", "sholl_curves", "sholl_summary")},
        "esqueleto": _leer_csv(od / corrida.ARCHIVOS["skeleton_summary"]),
        "sholl_resumen": _leer_csv(od / corrida.ARCHIVOS["sholl_summary"]),
        "sholl": _leer_csv(od / corrida.ARCHIVOS["sholl_curves"]),
    }


class PedidoNapari(BaseModel):
    modo: Literal["3d", "2d"] = "3d"
    fuente: str = "oficial"


@app.post("/api/preparados/{stem}/napari")
def napari(stem: str, pedido: PedidoNapari):
    p = _preparado(stem)
    od = _fuente(stem, pedido.fuente)
    try:
        pid = visor.lanzar(p.ruta, od, pedido.modo, parametros.oficiales())
    except (RuntimeError, ValueError, KeyError) as err:
        raise HTTPException(503, str(err)) from None
    return {"pid": pid}


class PedidoTarea(BaseModel):
    destino: Literal["calibracion", "oficial"] = "calibracion"
    desde: Literal["01", "02", "03", "04"]
    preparados: list[str]
    parametros: dict = {}


@app.post("/api/tareas", response_model=m.Tarea)
def crear_tarea(pedido: PedidoTarea):
    """Lanza la tarea en otro proceso y vuelve enseguida con su id."""
    try:
        return trabajo.lanzar(pedido.model_dump())
    except ValueError as err:
        raise HTTPException(422, str(err)) from None


@app.get("/api/tareas", response_model=list[m.Tarea])
def tareas():
    return trabajo.listar()


@app.get("/api/tareas/{tarea}", response_model=m.Tarea)
def tarea(tarea: str):
    try:
        return trabajo.leer(tarea)
    except KeyError:
        raise HTTPException(404, "Esa tarea no existe") from None


@app.get("/api/comparacion/metricas")
def metricas():
    return {"metricas": resumen.METRICAS, "grupos": estados.GRUPOS}


def _celulas() -> pd.DataFrame:
    return resumen.tabla_celulas(imagenes.listar_preparados())


@app.get("/api/comparacion", response_model=m.Comparacion)
def comparacion(metrica: str = "critical_radius_um"):
    celulas = _celulas()
    try:
        r = resumen.resumen_metrica(celulas, metrica)
    except KeyError:
        raise HTTPException(404, "Métrica desconocida") from None
    return _sin_nan(r)


@app.get("/api/comparacion/sholl")
def comparacion_sholl():
    niveles = resumen.sholl_por_nivel(resumen.curvas_sholl(imagenes.listar_preparados()))
    return {"carpetas": _registros(niveles["carpetas"]), "preparados": _registros(niveles["preparados"])}


@app.get("/api/comparacion/conteo")
def comparacion_conteo():
    return resumen.conteo_por_grupo(_celulas())


DESCARGAS = ("celulas", "preparados", "carpetas", "sholl_preparados", "sholl_carpetas")


@app.get("/api/descargas/{nombre}.csv")
def descarga(nombre: str):
    if nombre not in DESCARGAS:
        raise HTTPException(404, "Tabla desconocida")
    if nombre.startswith("sholl"):
        df = resumen.sholl_por_nivel(resumen.curvas_sholl(imagenes.listar_preparados()))[nombre.split("_")[1]]
    else:
        celulas = _celulas()
        df = {"celulas": lambda: celulas, "preparados": lambda: resumen.por_preparado(celulas),
              "carpetas": lambda: resumen.por_carpeta(resumen.por_preparado(celulas))}[nombre]()
    buf = io.StringIO()
    df.to_csv(buf, index=False)
    return Response(buf.getvalue(), media_type="text/csv; charset=utf-8",
                    headers={"Content-Disposition": f'attachment; filename="{nombre}.csv"'})


@app.get("/api/pipeline", response_model=m.Pipeline)
def pipeline():
    ruta = rutas.pipeline_yaml()
    if not ruta.exists():
        return {"disponible": False, "aviso": "Todavía no hay pipeline.yaml en la raíz del proyecto."}
    try:
        return pl.armar(yaml.safe_load(ruta.read_text()))
    except Exception as err:  # un YAML a medio escribir no tira la página
        return {"disponible": False, "aviso": f"No se pudo leer pipeline.yaml: {type(err).__name__}: {err}"}


@app.get("/api/inferencia", response_model=m.Inferencia)
def ver_inferencia(recalcular: bool = False):
    """La inferencia por animal de ``astrocitos.inferencia``, con su caché por huella de entradas.

    ``def`` y no ``async def``: sin caché tarda unos segundos, y FastAPI la corre en un hilo aparte.
    ``recalcular=true`` ignora la caché y la reescribe.
    """
    return inferencia.obtener(usar_cache=not recalcular)


@app.get("/api/inferencia/tabla.csv")
def tabla_inferencia():
    """La tabla principal (familia de Holm) tal como está en el JSON, una fila por métrica. No calcula nada."""
    r = inferencia.obtener()
    filas = []
    for x in r["metricas"]:
        if not x.get("familia_holm") or not x.get("welch"):
            continue
        g, w, h, perm = x["por_grupo"], x["welch"], x["hedges_g"], x["permutacion"]
        ref = x.get("referencia_entregada") or {}
        filas.append({
            "metrica": x["clave"], "etiqueta": x["etiqueta"], "unidad": x["unidad"],
            "principal_propuesta_a_posteriori": x["clave"] in r["metricas_principales_propuestas"],
            "ctl_media": g["CTL"]["media"], "ctl_ee": g["CTL"]["ee"], "ctl_n_animales": g["CTL"]["n"],
            "hip_media": g["Hypoxia"]["media"], "hip_ee": g["Hypoxia"]["ee"], "hip_n_animales": g["Hypoxia"]["n"],
            "diferencia": w["estimacion"], "diferencia_ic95_inf": w["ic95"][0], "diferencia_ic95_sup": w["ic95"][1],
            "porcentaje": w["porcentaje"], "porcentaje_ic95_inf": w["porcentaje_ic95"][0], "porcentaje_ic95_sup": w["porcentaje_ic95"][1],
            "hedges_g": h["estimacion"], "hedges_g_ic95_inf": h["ic95"][0], "hedges_g_ic95_sup": h["ic95"][1],
            "p_welch": w["p"], "p_holm": w.get("p_holm"), "p_permutacion": perm["p"], "n_asignaciones": perm["n_asignaciones"],
            "coincide_con_lo_entregado": ref.get("coincide"), "difiere_en": " ".join(ref.get("difieren") or []),
        })
    buf = io.StringIO()
    pd.DataFrame(filas).to_csv(buf, index=False)
    return Response(buf.getvalue(), media_type="text/csv; charset=utf-8",
                    headers={"Content-Disposition": 'attachment; filename="inferencia_por_animal.csv"'})


@app.get("/api/celulas", response_model=m.Celulas)
def ver_celulas(recalcular: bool = False):
    """Los análisis a nivel célula de ``astrocitos.celulas`` (con caché por huella). ``recalcular=true`` la ignora."""
    return celulas.obtener(usar_cache=not recalcular)


@app.get("/api/celulas/puntos", response_model=m.PuntosRelacion)
def puntos_relacion(x: str, y: str):
    """Los valores crudos de cada célula para una relación de ``celulas.RELACIONES``, para dibujarlos. No calcula nada."""
    if (x, y) not in set(celulas.RELACIONES):
        raise HTTPException(404, "Relación desconocida")
    tabla = _celulas()
    if x not in tabla.columns or y not in tabla.columns:
        return {"x": x, "y": y, "puntos": []}
    t = tabla.dropna(subset=[x, y])
    return {"x": x, "y": y, "puntos": [{"grupo": r.grupo, "animal": r.carpeta, "x": float(getattr(r, x)), "y": float(getattr(r, y))}
                                       for r in t[["grupo", "carpeta", x, y]].itertuples(index=False)]}


DOCUMENTOS = {"metodos": ("docs", "estadistica", "metodos.md")}


@app.get("/api/documentos/{nombre}")
def documento(nombre: str):
    """Texto de un documento del repositorio, para mostrarlo en la app sin copiarlo a mano."""
    if nombre not in DOCUMENTOS:
        raise HTTPException(404, "Documento desconocido")
    ruta = rutas.raiz().joinpath(*DOCUMENTOS[nombre])
    if not ruta.exists():
        raise HTTPException(404, f"Falta {ruta.relative_to(rutas.raiz()).as_posix()}")
    return Response(ruta.read_text(), media_type="text/markdown; charset=utf-8")


# La interfaz compilada (web/out), servida por la misma API: quien usa la app no necesita Node.
if WEB.exists():
    app.mount("/", StaticFiles(directory=WEB, html=True), name="web")
else:
    @app.get("/")
    def sin_interfaz():
        return Response("Falta compilar la interfaz: cd web && npm install && npm run build", media_type="text/plain; charset=utf-8")
