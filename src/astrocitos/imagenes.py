"""Lectura de las imágenes crudas, sus metadatos y la lista de preparados.

``load_image_any`` y ``reorder_to_zcyx`` vienen de ``streamlit/ui/pipeline.py``; ``read_calibration_from_tiff`` de la página 01;
``detect_group`` de ``streamlit/ui/utils.py``. Sin cambios de comportamiento.
"""

from __future__ import annotations

import hashlib
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import tifffile

from . import rutas


def load_image_any(path: Path) -> tuple[np.ndarray, str | None]:
    """Carga .tif/.tiff y devuelve (array, axes)."""
    suffix = path.suffix.lower()
    if suffix in (".tif", ".tiff"):
        with tifffile.TiffFile(str(path)) as tf:
            series = tf.series[0]
            axes = getattr(series, "axes", None)
            arr = series.asarray()
        return arr, axes
    raise ValueError(f"Extensión no soportada: {suffix}")


def reorder_to_zcyx(arr: np.ndarray, axes: str | None) -> np.ndarray:
    """Reordena un array con ejes reportados a (Z, C, Y, X)."""
    if axes is None:
        if arr.ndim != 4:
            raise ValueError(f"Forma inesperada sin ejes: {arr.shape}")
        chan_axis = int(np.argmin(arr.shape))
        if chan_axis != 1:
            arr = np.moveaxis(arr, chan_axis, 1)
        return arr
    ax_list = list(axes)
    if "T" in ax_list:
        t_idx = ax_list.index("T")
        arr = np.take(arr, indices=0, axis=t_idx)
        ax_list.pop(t_idx)
    if "C" not in ax_list:
        arr = np.expand_dims(arr, axis=0)
        ax_list = ["C"] + ax_list
    needed = ["Z", "C", "Y", "X"]
    if not all(a in ax_list for a in needed):
        raise ValueError(f"Ejes insuficientes: {ax_list}")
    src_order = [ax_list.index(a) for a in needed]
    return np.transpose(arr, axes=src_order)


def cargar_zcyx(path: Path) -> np.ndarray:
    arr, axes = load_image_any(path)
    return reorder_to_zcyx(arr, axes)


def _to_um(value: float, unit: str | None):
    if value is None:
        return None
    if not unit:
        return float(value)
    unit = unit.strip().lower()
    if unit in {"µm", "um", "micrometer", "micrometre"}:
        return float(value)
    if unit in {"nm", "nanometer", "nanometre"}:
        return float(value) / 1000.0
    if unit in {"mm", "millimeter", "millimetre"}:
        return float(value) * 1000.0
    if unit in {"m", "meter", "metre"}:
        return float(value) * 1_000_000.0
    return float(value)


def read_calibration_from_tiff(tif_path: Path) -> tuple[float | None, float | None, float | None]:
    """(z, y, x) en µm según los metadatos del archivo: OME, después ImageJ y después las etiquetas de resolución."""
    z_um = y_um = x_um = None
    with tifffile.TiffFile(str(tif_path)) as tf:
        ome_xml = tf.ome_metadata
        ij_meta = getattr(tf, "imagej_metadata", None)
        try:
            page0 = tf.pages[0]
            xres_tag = page0.tags.get("XResolution")
            yres_tag = page0.tags.get("YResolution")
            res_unit_tag = page0.tags.get("ResolutionUnit")
            XRES = float(xres_tag.value[0]) / float(xres_tag.value[1]) if xres_tag else None
            YRES = float(yres_tag.value[0]) / float(yres_tag.value[1]) if yres_tag else None
            RES_UNIT = res_unit_tag.value if res_unit_tag else None
        except Exception:
            XRES = YRES = RES_UNIT = None
    if ome_xml:
        try:
            root = ET.fromstring(ome_xml)
            ns = [
                "http://www.openmicroscopy.org/Schemas/OME/2016-06",
                "http://www.openmicroscopy.org/Schemas/OME/2015-01",
                "http://www.openmicroscopy.org/Schemas/OME/2013-06",
            ]
            pixels = None
            for n in ns:
                pixels = root.find(f".//{{{n}}}Pixels")
                if pixels is not None:
                    break
            if pixels is None:
                pixels = root.find(".//Pixels")
            if pixels is not None:
                z = pixels.attrib.get("PhysicalSizeZ")
                y = pixels.attrib.get("PhysicalSizeY")
                x = pixels.attrib.get("PhysicalSizeX")
                zu = pixels.attrib.get("PhysicalSizeZUnit") or pixels.attrib.get("PhysicalSizeZUnitSymbol")
                yu = pixels.attrib.get("PhysicalSizeYUnit") or pixels.attrib.get("PhysicalSizeYUnitSymbol")
                xu = pixels.attrib.get("PhysicalSizeXUnit") or pixels.attrib.get("PhysicalSizeXUnitSymbol")
                z_um = _to_um(float(z), zu) if z is not None else None
                y_um = _to_um(float(y), yu) if y is not None else None
                x_um = _to_um(float(x), xu) if x is not None else None
        except Exception:
            pass
    if ij_meta and z_um is None:
        try:
            unit = ij_meta.get("unit")
            spacing = ij_meta.get("spacing")
            z_um = _to_um(float(spacing), unit) if spacing is not None else None
        except Exception:
            pass
    if (x_um is None or y_um is None) and RES_UNIT and (XRES or YRES):
        if RES_UNIT == 2:  # pulgada
            if XRES:
                x_um = 25400.0 / XRES
            if YRES:
                y_um = 25400.0 / YRES
        elif RES_UNIT == 3:  # centímetro
            if XRES:
                x_um = 10000.0 / XRES
            if YRES:
                y_um = 10000.0 / YRES
    return z_um, y_um, x_um


def metadatos(tif_path: Path) -> dict:
    """Forma, ejes, tipo y vóxel detectado de un archivo. El vóxel detectado se muestra; el que se usa es el oficial."""
    with tifffile.TiffFile(str(tif_path)) as tf:
        s = tf.series[0]
        axes, shape, dtype = s.axes, list(s.shape), str(s.dtype)
    z, y, x = read_calibration_from_tiff(tif_path)
    return {"axes": axes, "shape": shape, "dtype": dtype, "voxel_detectado_um": {"z": z, "y": y, "x": x}}


def sha256(path: Path, bloque: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(bloque):
            h.update(chunk)
    return h.hexdigest()


def detect_group(p: Path, root: Path) -> str:
    """Grupo experimental (CTL o Hypoxia) según la ruta. Sin carpeta reconocida, CTL (como en Streamlit)."""
    try:
        rel = str(p.relative_to(root)).lower()
    except Exception:
        rel = str(p).lower()
    if "/hip/" in rel:
        return "Hypoxia"
    if "/ctl/" in rel:
        return "CTL"
    return "CTL"


@dataclass(frozen=True)
class Preparado:
    """Un archivo crudo. ``carpeta`` es ``data/raw/<grupo>/<carpeta>``: el individuo de la página 06 de Streamlit."""

    stem: str
    ruta: Path
    grupo: str
    carpeta: str

    @property
    def relativa(self) -> str:
        return self.ruta.relative_to(rutas.raiz()).as_posix()


def listar_preparados() -> list[Preparado]:
    """Todos los .tif/.tiff de ``data/raw``, en orden. El stem nombra la carpeta de salida y tiene que ser único."""
    raiz, crudos = rutas.raiz(), rutas.crudos()
    archivos = sorted(list(crudos.rglob("*.tif")) + list(crudos.rglob("*.tiff")))
    salida = [Preparado(p.stem, p, detect_group(p, raiz), p.parent.name) for p in archivos]
    stems = [p.stem for p in salida]
    repetidos = sorted({s for s in stems if stems.count(s) > 1})
    if repetidos:
        raise ValueError(f"Hay nombres de archivo repetidos en data/raw (pisarían su salida): {repetidos}")
    return salida


def buscar(stem: str) -> Preparado:
    for p in listar_preparados():
        if p.stem == stem:
            return p
    raise KeyError(stem)
