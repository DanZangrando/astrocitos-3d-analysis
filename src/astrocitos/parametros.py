"""Esquema declarativo de pasos y parámetros: la única fuente de claves, rangos, unidades y textos.

Las claves son las de ``streamlit/calibration.json`` (hoy ``config/parametros.json``), así las funciones de cálculo
siguen recibiendo el mismo diccionario ``cal``. Los rangos son los de los controles de Streamlit.
``defecto_codigo`` es el valor que usa la función si la clave falta; ``config/parametros.json`` tiene los de la corrida oficial.
"""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field
from typing import Literal

from . import rutas

Tipo = Literal["numero", "entero", "booleano", "opcion"]


@dataclass(frozen=True)
class Parametro:
    clave: str
    etiqueta: str
    tipo: Tipo
    defecto_codigo: float | int | bool | str
    ayuda: str
    unidad: str = ""
    minimo: float | None = None
    maximo: float | None = None
    paso: float | None = None
    opciones: tuple[str, ...] = ()


@dataclass(frozen=True)
class Paso:
    clave: str
    numero: str
    titulo: str
    que_hace: str
    recibe: str
    entrega: tuple[str, ...]
    parametros: tuple[Parametro, ...] = field(default_factory=tuple)
    necesita_cellpose: bool = False


PASOS: tuple[Paso, ...] = (
    Paso(
        "calibracion", "00", "Calibración y canales",
        "Fija el tamaño de vóxel de todo el experimento y qué canal es DAPI y cuál GFAP.",
        "Imagen cruda (Z, C, Y, X)", (),
        (
            Parametro("z", "Vóxel en Z", "numero", 1.0, "Distancia entre planos.", "µm", 0.0001, None, 0.01),
            Parametro("y", "Vóxel en Y", "numero", 0.3, "Tamaño de píxel en Y.", "µm", 0.0001, None, 0.01),
            Parametro("x", "Vóxel en X", "numero", 0.3, "Tamaño de píxel en X.", "µm", 0.0001, None, 0.01),
            Parametro("DAPI_CHANNEL_INDEX", "Canal DAPI", "entero", 0, "Índice del canal de núcleos (0 es el primero).", "", 0, 3, 1),
            Parametro("GFAP_CHANNEL_INDEX", "Canal GFAP", "entero", 1, "Índice del canal de GFAP.", "", 0, 3, 1),
        ),
    ),
    Paso(
        "otsu", "01", "Umbral de Otsu sobre DAPI",
        "Umbral de Otsu global sobre el volumen DAPI. Separa núcleos del fondo y define el fondo para el filtrado de GFAP.",
        "Canal DAPI 3D", ("01_otsu_mask.tif",),
    ),
    Paso(
        "cellpose", "02", "Segmentación de núcleos con Cellpose",
        "Cellpose 3D sobre DAPI, con lo que está fuera de Otsu en cero. Cada núcleo recibe una etiqueta.",
        "DAPI 3D enmascarado por Otsu", ("02_cellpose_mask.tif",),
        (
            Parametro("NUCLEUS_DIAMETER", "Diámetro de núcleo", "entero", 30, "Diámetro esperado que recibe Cellpose.", "px", 5, None, 1),
            Parametro("CELLPOSE_USE_GPU", "Usar GPU si está disponible", "booleano", True, "Sin GPU, Cellpose usa la CPU y tarda mucho más."),
        ),
        necesita_cellpose=True,
    ),
    Paso(
        "filtrado", "03", "Filtrado de núcleos de astrocitos",
        "Para cada núcleo, la media de GFAP en una cáscara alrededor. Pasa si supera la media del fondo más N desvíos "
        "y si el centro está lejos del borde. Después se descartan los núcleos chicos por volumen físico.",
        "Máscara de Cellpose, canal GFAP y máscara de Otsu",
        ("03_gfap_filtered_mask.tif", "03_gfap_filtered_mask_2d.tif", "03_nucleus_metrics.csv", "04_final_astrocytes_mask.tif"),
        (
            Parametro("SHELL_RADIUS_UM", "Radio de la cáscara", "numero", 2.0, "Grosor de la cáscara perinuclear donde se mide GFAP.", "µm", 0.1, None, 0.1),
            Parametro("GFAP_STD_DEV_THRESHOLD", "Umbral de GFAP", "numero", 3.0, "Cuántos desvíos estándar sobre la media del fondo (fuera de Otsu) tiene que estar la cáscara.", "desvíos", 0.0, None, 0.1),
            Parametro("MIN_VOLUME_UM3", "Volumen mínimo del núcleo", "numero", 75, "Núcleos más chicos se descartan.", "µm³", 0, None, 1),
            Parametro("BORDER_FILTER_UM", "Margen al borde", "numero", 0.0, "Se descartan núcleos con el centro a menos de esta distancia del borde en XY, para que el Sholl no quede cortado.", "µm", 0.0, None, 1.0),
        ),
    ),
    Paso(
        "esqueleto", "04", "Esqueleto y Sholl 2D",
        "Proyecta la máscara final y GFAP a 2D, reparte el campo en territorios de Voronoi, umbraliza GFAP con Otsu en cada "
        "territorio, esqueletiza, se queda con lo conectado al núcleo, mide la topología con Skan y cuenta cruces de Sholl.",
        "Máscara final 3D y canal GFAP",
        ("04_final_astrocytes_mask_2d.tif", "gfap_projection_2d.tif", "05_skeleton_labels_2d.tif", "skeletons/summary.csv",
         "sholl_2d.csv", "sholl_summary.csv", "sholl_rings.json"),
        (
            Parametro("PROJECTION_2D_METHOD", "Proyección 3D a 2D", "opcion", "max", "La máxima conserva las estructuras más brillantes. También se usa para la proyección 2D del paso 03.", opciones=("max", "mean", "sum")),
            Parametro("TERRITORY_EXCLUSION_UM", "Separación entre territorios", "numero", 1.0, "Banda que se quita en el borde de cada territorio de Voronoi.", "µm", 0.0, 10.0, 0.5),
            Parametro("CONNECT_SKELETON_FRAGMENTS", "Conectar fragmentos cercanos", "booleano", True, "Une fragmentos de GFAP próximos antes de esqueletizar."),
            Parametro("CONNECTION_RADIUS_UM", "Radio de conexión", "numero", 0.5, "Distancia máxima para unir fragmentos.", "µm", 0.1, 5.0, 0.1),
            Parametro("MAX_RADIUS_FROM_NUCLEUS_UM", "Radio máximo desde el núcleo", "numero", 100.0, "Más allá, la señal no se asigna al astrocito.", "µm", 10.0, 200.0, 10.0),
            Parametro("SHOLL_MIN_RADIUS_UM", "Primer radio de Sholl", "numero", 5.0, "Radio del primer círculo.", "µm", 0.0, None, 1.0),
            Parametro("SHOLL_MAX_RADIUS_UM", "Último radio de Sholl", "numero", 100.0, "Radio del último círculo.", "µm", 10.0, None, 10.0),
            Parametro("SHOLL_STEP_UM", "Paso entre círculos", "numero", 2.0, "Distancia entre círculos de Sholl.", "µm", 0.5, None, 0.5),
        ),
    ),
)

PARAMETROS: dict[str, Parametro] = {p.clave: p for paso in PASOS for p in paso.parametros}

# Claves que están en calibration.json o en la página 04 de Streamlit pero que el cálculo vigente no lee (docs/migracion.md).
SIN_EFECTO = {
    "NUCLEUS_CONTACT_RADIUS_UM": "La página 04 de Streamlit lo mostraba, pero el paso 04 vigente no lo usa (sólo lo leía una versión anterior).",
    "PRUNING_MIN_VOXELS": "La página 04 de Streamlit lo mostraba, pero el paso 04 vigente no poda ramas.",
    "MAX_DILATION_ITERATIONS": "No lo lee ninguna función.",
    "GFAP_INTENSITY_THRESHOLD": "No lo lee ninguna función: el filtrado usa GFAP_STD_DEV_THRESHOLD.",
}

ORDEN_PASOS = {"01": 1, "02": 2, "03": 3, "04": 4}


def esquema() -> list[dict]:
    """El esquema como lo recibe la interfaz."""
    return [{**asdict(p), "parametros": [asdict(x) for x in p.parametros]} for p in PASOS]


def oficiales() -> dict:
    """Los valores de la corrida oficial, tal cual están en el archivo (incluidas las claves sin efecto)."""
    ruta = rutas.parametros_oficiales()
    return json.loads(ruta.read_text()) if ruta.exists() else {}


def validar(valores: dict, base: dict | None = None) -> dict:
    """Combina ``valores`` sobre ``base`` (por defecto, los oficiales) y comprueba tipo y rango. Un error es ValueError."""
    if not isinstance(valores, dict):
        raise ValueError("Los parámetros tienen que ser un objeto")
    desconocidas = set(valores) - set(PARAMETROS)
    if desconocidas:
        raise ValueError(f"Parámetros desconocidos: {sorted(desconocidas)}")
    salida = dict(oficiales() if base is None else base)
    for clave, v in valores.items():
        p = PARAMETROS[clave]
        if p.tipo == "booleano":
            if not isinstance(v, bool):
                raise ValueError(f"{p.etiqueta}: tiene que ser sí o no")
        elif p.tipo == "opcion":
            if v not in p.opciones:
                raise ValueError(f"{p.etiqueta}: tiene que ser una de {list(p.opciones)}")
        else:
            if isinstance(v, bool) or not isinstance(v, (int, float)):
                raise ValueError(f"{p.etiqueta}: tiene que ser un número")
            if p.tipo == "entero" and float(v) != int(v):
                raise ValueError(f"{p.etiqueta}: tiene que ser entero")
            if p.minimo is not None and v < p.minimo:
                raise ValueError(f"{p.etiqueta}: {v:g} es menor que {p.minimo:g}")
            if p.maximo is not None and v > p.maximo:
                raise ValueError(f"{p.etiqueta}: {v:g} es mayor que {p.maximo:g}")
            v = int(v) if p.tipo == "entero" else float(v)
        salida[clave] = v
    if float(salida.get("SHOLL_MAX_RADIUS_UM", 100.0)) <= float(salida.get("SHOLL_MIN_RADIUS_UM", 5.0)):
        raise ValueError("El último radio de Sholl tiene que ser mayor que el primero")
    if salida.get("DAPI_CHANNEL_INDEX", 0) == salida.get("GFAP_CHANNEL_INDEX", 1):
        raise ValueError("DAPI y GFAP no pueden ser el mismo canal")
    return salida


def guardar_oficiales(valores: dict) -> dict:
    """Valida y escribe los valores oficiales, conservando las claves que el esquema no maneja."""
    nuevos = validar(valores)
    rutas.parametros_oficiales().parent.mkdir(parents=True, exist_ok=True)
    rutas.parametros_oficiales().write_text(json.dumps(nuevos, indent=2, ensure_ascii=False) + "\n")
    return nuevos
