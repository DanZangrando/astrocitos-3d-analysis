"""Napari en un proceso aparte: el volumen con sus máscaras (3D) o las proyecciones con esqueleto y anillos de Sholl (2D).

Reúne ``streamlit/napari_viewer.py`` y ``streamlit/napari_viewer_2d.py``. La escala es el vóxel de los parámetros oficiales,
el mismo con que se midió. ``python -m astrocitos.visor IMAGEN CARPETA --modo 3d --z .. --y .. --x ..``
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import tifffile

from . import estados, imagenes, rutas


def disponible() -> bool:
    return importlib.util.find_spec("napari") is not None


def lanzar(img_path: Path, out_dir: Path, modo: str, cal: dict) -> int:
    """Abre Napari y vuelve enseguida. Devuelve el pid."""
    if not disponible():
        raise RuntimeError("Napari no está instalado: `uv pip install -e '.[visor]'`")
    if modo not in ("3d", "2d"):
        raise ValueError("El modo es 3d o 2d")
    cmd = [sys.executable, "-m", "astrocitos.visor", str(img_path), str(out_dir), "--modo", modo,
           "--z", str(float(cal["z"])), "--y", str(float(cal["y"])), "--x", str(float(cal["x"])),
           "--dapi", str(int(cal.get("DAPI_CHANNEL_INDEX", 0))), "--gfap", str(int(cal.get("GFAP_CHANNEL_INDEX", 1)))]
    env = {**os.environ, "NAPARI_DISABLE_PLUGIN_AUTOLOAD": "1", "ASTROCITOS_RAIZ": str(rutas.raiz())}
    return subprocess.Popen(cmd, env=env, start_new_session=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).pid


def _anillos(rings_json: Path, escala_yx: tuple[float, float]) -> list[np.ndarray]:
    """Polígonos de los anillos de Sholl en píxeles, como en napari_viewer_2d.py."""
    datos = json.loads(rings_json.read_text())
    sy, sx = escala_yx
    poligonos = []
    t = np.linspace(0, 2 * np.pi, 64, endpoint=False)
    for info in datos.values():
        c = info.get("centroid_um")
        if not c or len(c) < 2:
            continue
        cy, cx = (c[1], c[2]) if len(c) >= 3 else (c[0], c[1])
        for r in info.get("radii_um", []):
            if float(r) <= 0:
                continue
            poligonos.append(np.vstack([cy / sy + (r / sy) * np.sin(t), cx / sx + (r / sx) * np.cos(t)]).T)
    return poligonos


def abrir(img_path: Path, out_dir: Path, modo: str, escala: tuple[float, float, float], dapi: int, gfap: int) -> None:
    import napari

    vol = imagenes.cargar_zcyx(img_path)
    canales = [estados.CANALES["dapi"], estados.CANALES["gfap"]]
    v = napari.Viewer(title=f"{img_path.name} · {modo.upper()}")
    if modo == "3d":
        v.add_image(np.stack([vol[:, dapi], vol[:, gfap]], axis=1), channel_axis=1, name=[c["nombre"] for c in canales],
                    colormap=[c["napari"] for c in canales], scale=escala, blending="additive")
        for clave, info in estados.CAPAS.items():
            ruta = out_dir / info["archivo"]
            if info["dims"] == 3 and ruta.exists():
                v.add_labels(tifffile.imread(ruta), name=info["nombre"], scale=escala, visible=clave == "final")
    else:
        escala_yx = escala[1:]
        proy = np.stack([vol[:, dapi].max(axis=0), vol[:, gfap].max(axis=0)])
        v.add_image(proy, channel_axis=0, name=[f"{c['nombre']} (proyección máxima)" for c in canales],
                    colormap=[c["napari"] for c in canales], scale=escala_yx, visible=False)
        g2 = out_dir / "gfap_projection_2d.tif"
        if g2.exists():
            v.add_image(tifffile.imread(g2), name="GFAP proyectado (paso 04)", colormap="green", scale=escala_yx)
        for clave in ("final_2d", "esqueleto"):
            info = estados.CAPAS[clave]
            ruta = out_dir / info["archivo"]
            if ruta.exists():
                v.add_labels(tifffile.imread(ruta), name=info["nombre"], scale=escala_yx)
        anillos = out_dir / "sholl_rings_2d_native.json"
        if anillos.exists():
            pol = _anillos(anillos, escala_yx)
            if pol:
                v.add_shapes(pol, shape_type="polygon", name="Anillos de Sholl", face_color="transparent",
                             edge_color="#FFFF00", edge_width=2.0, opacity=0.8, scale=escala_yx, visible=False)
    napari.run()


def main() -> None:
    a = argparse.ArgumentParser()
    a.add_argument("imagen")
    a.add_argument("carpeta")
    a.add_argument("--modo", choices=["3d", "2d"], default="3d")
    a.add_argument("--z", type=float, required=True)
    a.add_argument("--y", type=float, required=True)
    a.add_argument("--x", type=float, required=True)
    a.add_argument("--dapi", type=int, default=0)
    a.add_argument("--gfap", type=int, default=1)
    x = a.parse_args()
    abrir(Path(x.imagen), Path(x.carpeta), x.modo, (x.z, x.y, x.x), x.dapi, x.gfap)


if __name__ == "__main__":
    main()
