"""Vistas PNG reducidas para el navegador: un canal (o los dos) y una máscara encima, con barra de escala.

Sólo para mirar: ninguna cifra sale de acá. Las máscaras 3D se muestran en un plano o, con ``z=None``, como
proyección máxima (cualquier vóxel en Z).
"""

from __future__ import annotations

import io
from functools import lru_cache
from pathlib import Path

import numpy as np
import tifffile
from PIL import Image, ImageDraw, ImageFont
from scipy import ndimage as ndi
from skimage.segmentation import find_boundaries

from . import estados, imagenes


@lru_cache(maxsize=8)
def _volumen(ruta: str, mtime: float) -> np.ndarray:
    return imagenes.cargar_zcyx(Path(ruta))


@lru_cache(maxsize=16)
def _tif(ruta: str, mtime: float) -> np.ndarray:
    return tifffile.imread(ruta)


def volumen(ruta: Path) -> np.ndarray:
    return _volumen(str(ruta), ruta.stat().st_mtime)


def mascara(ruta: Path) -> np.ndarray:
    return _tif(str(ruta), ruta.stat().st_mtime)


def plano(arr: np.ndarray, z: int | None) -> np.ndarray:
    """Un plano de un volumen (Z, Y, X), o su proyección máxima si ``z`` es None. Un arreglo 2D se devuelve igual."""
    if arr.ndim == 2:
        return arr
    if z is None:
        return arr.max(axis=0)
    return arr[int(np.clip(z, 0, arr.shape[0] - 1))]


def gris(img: np.ndarray, gamma: float = 0.8) -> np.ndarray:
    """De 0 a 1 entre el percentil 0,5 y el 99,8: sólo para ver."""
    img = img.astype(np.float32)
    lo, hi = np.percentile(img, 0.5), np.percentile(img, 99.8)
    return np.clip((img - lo) / max(hi - lo, 1e-6), 0, 1) ** gamma


def fondo_rgb(vol_zcyx: np.ndarray, fondo: str, z: int | None, dapi: int, gfap: int, gfap_2d: np.ndarray | None = None) -> np.ndarray:
    if fondo == "gfap_2d":
        if gfap_2d is None:
            raise FileNotFoundError("Falta gfap_projection_2d.tif: corré el paso 04")
        g = gris(gfap_2d)
        return np.stack([g, g, g], axis=-1)
    if fondo == "compuesto":
        d = gris(plano(vol_zcyx[:, dapi], z))
        g = gris(plano(vol_zcyx[:, gfap], z))
        cd, cg = (np.array(estados.rgb(estados.CANALES[k]["color"])) / 255.0 for k in ("dapi", "gfap"))
        return np.clip(d[..., None] * cd + g[..., None] * cg, 0, 1)
    canal = {"dapi": dapi, "gfap": gfap}[fondo]
    g = gris(plano(vol_zcyx[:, canal], z))
    return np.stack([g, g, g], axis=-1)


def superponer(rgb: np.ndarray, mask: np.ndarray, tipo: str, color: str, opacidad: float = 0.45) -> np.ndarray:
    """Binaria: relleno translúcido. Etiquetas: contorno de cada objeto. Esqueleto: el trazo, engrosado para verse reducido."""
    c = np.array(estados.rgb(color), dtype=np.float32) / 255.0
    salida = rgb.copy()
    if tipo == "binaria":
        sel = mask > 0
        salida[sel] = (1 - opacidad) * salida[sel] + opacidad * c
    elif tipo == "esqueleto":
        sel = ndi.binary_dilation(mask > 0, iterations=1)
        salida[sel] = c
    else:
        borde = find_boundaries(mask, mode="inner")
        borde = ndi.binary_dilation(borde, iterations=1) & (mask > 0)
        salida[borde] = c
    return salida


@lru_cache(maxsize=8)
def _fuente(tam: int) -> ImageFont.ImageFont:
    """Una fuente TrueType con «µ»; la de PIL por defecto no la tiene."""
    for nombre in ("DejaVuSans.ttf", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", "Arial.ttf", "LiberationSans-Regular.ttf"):
        try:
            return ImageFont.truetype(nombre, tam)
        except OSError:
            continue
    return ImageFont.load_default()


def barra_escala(img: Image.Image, um_por_px: float) -> Image.Image:
    """Barra de escala abajo a la derecha, con una longitud redonda cerca del 15 % del ancho."""
    if not um_por_px or um_por_px <= 0:
        return img
    ancho_um = img.width * um_por_px * 0.15
    largo = min((v for v in (5, 10, 20, 25, 50, 100, 200, 500) if v >= ancho_um), default=500)
    px = largo / um_por_px
    d = ImageDraw.Draw(img)
    m = max(8, img.width // 60)
    alto = max(3, img.width // 200)
    x1, y1 = img.width - m, img.height - m
    d.rectangle([x1 - px, y1 - alto, x1, y1], fill=(255, 255, 255))
    d.text((x1 - px, y1 - alto - 16), f"{largo} µm", fill=(255, 255, 255), font=_fuente(max(11, img.width // 60)))
    return img


def a_png(rgb: np.ndarray, ancho: int, um_por_px: float | None) -> bytes:
    img = Image.fromarray((np.clip(rgb, 0, 1) * 255).astype(np.uint8))
    escala_px = um_por_px
    if ancho and img.width > ancho:
        factor = ancho / img.width
        img = img.resize((ancho, max(1, round(img.height * factor))), Image.LANCZOS)
        escala_px = um_por_px / factor if um_por_px else None
    if escala_px:
        img = barra_escala(img, escala_px)
    buf = io.BytesIO()
    img.save(buf, format="PNG", optimize=True)
    return buf.getvalue()


def vista(img_path: Path, out_dir: Path, fondo: str, capa: str | None, z: int | None, cal: dict, ancho: int = 768) -> bytes:
    """PNG de un preparado: fondo y, si se pide, una capa de ``estados.CAPAS`` leída de ``out_dir``."""
    if fondo not in estados.FONDOS:
        raise ValueError(f"Fondo desconocido: {fondo}")
    vol = volumen(img_path)
    gfap_2d = None
    if fondo == "gfap_2d":
        p = out_dir / "gfap_projection_2d.tif"
        gfap_2d = mascara(p) if p.exists() else None
    dapi = int(cal.get("DAPI_CHANNEL_INDEX", 0))
    gfap = int(cal.get("GFAP_CHANNEL_INDEX", 1 if vol.shape[1] > 1 else 0))
    rgb = fondo_rgb(vol, fondo, z, dapi, gfap, gfap_2d)
    if capa:
        if capa not in estados.CAPAS:
            raise ValueError(f"Capa desconocida: {capa}")
        info = estados.CAPAS[capa]
        ruta = out_dir / info["archivo"]
        if not ruta.exists():
            raise FileNotFoundError(f"Falta {info['archivo']}: todavía no se corrió ese paso")
        m = mascara(ruta)
        m2 = plano(m, z if info["dims"] == 3 else None)
        rgb = superponer(rgb, m2, info["tipo"], info["color"])
    return a_png(rgb, ancho, float(cal.get("x", 0)) or None)
