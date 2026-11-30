"""Correr el pipeline sobre un preparado desde un paso, en la corrida oficial o en una carpeta de calibración.

``correr_preparado`` es ``run_pipeline_for`` de ``streamlit/ui/runner.py`` con la misma lógica de qué recalcular.
Cambios: la carpeta de salida es un argumento (para que la calibración no pise ``data/processed``), hay un aviso de
avance opcional, y el aviso de Streamlit pasó a ``progreso``.
"""

from __future__ import annotations

import json
import platform
import shutil
import subprocess
import time
from collections.abc import Callable
from pathlib import Path
from typing import Literal

import numpy as np
import tifffile

from . import __version__, imagenes, rutas

Step = Literal["01", "02", "03", "04"]

ARCHIVOS = {
    "01": "01_otsu_mask.tif",
    "02": "02_cellpose_mask.tif",
    "03": "03_gfap_filtered_mask.tif",
    "03_2d": "03_gfap_filtered_mask_2d.tif",
    "03_metrics": "03_nucleus_metrics.csv",
    "04": "04_final_astrocytes_mask.tif",
    "04_2d": "04_final_astrocytes_mask_2d.tif",
    "gfap_2d": "gfap_projection_2d.tif",
    "skeleton_2d": "05_skeleton_labels_2d.tif",
    "skeleton_summary": "skeletons/summary.csv",
    "sholl_curves": "sholl_2d.csv",
    "sholl_curves_native": "sholl_2d_native.csv",
    "sholl_summary": "sholl_summary.csv",
    "sholl_rings": "sholl_rings.json",
    "sholl_rings_native": "sholl_rings_2d_native.json",
}

# Qué archivos de pasos anteriores necesita un paso, para copiarlos a una carpeta de calibración.
PREVIOS: dict[str, tuple[str, ...]] = {
    "01": (),
    "02": ("01",),
    "03": ("01", "02"),
    "04": ("01", "02", "03", "03_2d", "03_metrics", "04"),
}


def carpeta_oficial(stem: str) -> Path:
    return rutas.procesados() / stem


def estado_preparado(out_dir: Path) -> dict:
    """Qué salidas existen. Los criterios son los del tablero de ``streamlit/Home.py``."""
    e = lambda k: (out_dir / ARCHIVOS[k]).exists()
    return {
        "otsu": e("01"),
        "nucleos": e("02"),
        "filtrado": e("03") and e("03_metrics"),
        "final": e("04"),
        "esqueleto_sholl": e("skeleton_summary") and e("sholl_summary"),
    }


def correr_preparado(
    img_path: Path,
    out_dir: Path,
    cal: dict,
    start_step: Step,
    overwrite_from_step: bool = True,
    progreso: Callable[[str], None] | None = None,
) -> dict:
    """Ejecuta el pipeline unificado desde un paso dado para una imagen."""
    from . import esqueleto_sholl, segmentacion

    aviso = progreso or (lambda _: None)
    out_dir.mkdir(parents=True, exist_ok=True)

    def get_path(step_id: str) -> Path:
        return out_dir / ARCHIVOS[step_id]

    def need(step: Step) -> bool:
        order = {"01": 1, "02": 2, "03": 3, "04": 4}

        # Para paso 03: verificar tanto la máscara como las métricas
        if step == "03":
            mask_exists = get_path("03").exists()
            metrics_exists = get_path("03_metrics").exists()
            if not mask_exists or not metrics_exists:
                return order[step] >= order[start_step]
            if overwrite_from_step:
                return order[step] >= order[start_step]
            return False

        # Para paso 04: verificar máscara, skeleton summary Y sholl summary
        if step == "04":
            mask_exists = get_path("04").exists()
            skeleton_exists = get_path("skeleton_summary").exists()
            sholl_exists = get_path("sholl_summary").exists()

            if not mask_exists or not skeleton_exists or not sholl_exists:
                return order[step] >= order[start_step]
            if overwrite_from_step:
                return order[step] >= order[start_step]
            return False

        # Para otros pasos: comportamiento original
        if not get_path(step).exists():
            return order[step] >= order[start_step]
        if overwrite_from_step:
            return order[step] >= order[start_step]
        return False

    # --- Cargar Imagen y Canales ---
    aviso("Leyendo la imagen")
    arr, axes = imagenes.load_image_any(img_path)
    vol = imagenes.reorder_to_zcyx(arr, axes)  # Z,C,Y,X
    nC = vol.shape[1]

    dapi_idx = int(cal.get("DAPI_CHANNEL_INDEX", 0))
    gfap_idx = int(cal.get("GFAP_CHANNEL_INDEX", 1 if nC > 1 else 0))

    dapi = vol[:, dapi_idx, :, :]
    gfap = vol[:, gfap_idx, :, :]

    # --- Parámetros ---
    nucleus_diam = int(cal.get("NUCLEUS_DIAMETER", 30))
    use_gpu = bool(cal.get("CELLPOSE_USE_GPU", True))

    # --- 01 Otsu ---
    otsu_mask = None
    if need("01") or (need("03") and not get_path("01").exists()):  # Paso 03 necesita Otsu
        aviso("01 · Otsu")
        otsu_mask, _ = segmentacion.run_otsu_and_save(dapi, out_dir)

    # --- 02 Cellpose ---
    if need("02"):
        aviso("02 · Cellpose")
        if otsu_mask is None and get_path("01").exists():
            otsu_mask = tifffile.imread(get_path("01")).astype(np.uint8)

        dapi_in = dapi
        if otsu_mask is not None:
            dapi_in = np.where(otsu_mask > 0, dapi, 0)

        segmentacion.run_cellpose_and_save(dapi_in, out_dir, nucleus_diameter=nucleus_diam, use_gpu=use_gpu)

    # --- 03 Filtrado (GFAP/Tamaño) ---
    if need("03"):
        aviso("03 · Filtrado de núcleos")
        if not get_path("02").exists():
            raise FileNotFoundError(f"Falta 02_cellpose_mask.tif para {img_path.stem}")
        if otsu_mask is None:
            if not get_path("01").exists():
                print(f"Generando Otsu temporal para filtrado en {img_path.stem}")
                otsu_mask, _ = segmentacion.run_otsu_and_save(dapi, out_dir)
            else:
                otsu_mask = tifffile.imread(get_path("01")).astype(np.uint8)

        cp_masks = tifffile.imread(get_path("02"))

        # 03a - Filtro GFAP (relativo)
        gfap_filtered_mask, _ = segmentacion.run_filter_and_save(cp_masks, gfap, otsu_mask, cal, out_dir)

        # 03b - Filtro por Tamaño
        segmentacion.run_size_filter_and_save(gfap_filtered_mask, cal, out_dir)

    # --- 04 Esqueletización + Sholl (Unificado 2D) ---
    if need("04"):
        aviso("04 · Esqueleto y Sholl 2D")
        if not get_path("04").exists():
            raise FileNotFoundError(f"Falta 04_final_astrocytes_mask.tif para {img_path.stem}")

        esqueleto_sholl.run_unified_2d_skeleton_and_sholl_desde_archivos(
            img_path=img_path, mask_path=get_path("04"), out_dir=out_dir, cal=cal
        )

    return {
        "otsu": get_path("01").exists(),
        "cellpose": get_path("02").exists(),
        "gfap_filtered": get_path("03").exists(),
        "nucleus_metrics": get_path("03_metrics").exists(),
        "final_mask": get_path("04").exists(),
        "skeleton_2d": get_path("skeleton_2d").exists(),
        "skeleton_summary": get_path("skeleton_summary").exists(),
        "sholl_curves": get_path("sholl_curves").exists(),
        "sholl_summary": get_path("sholl_summary").exists(),
    }


def preparar_calibracion(stem: str, destino: Path, start_step: Step) -> list[str]:
    """Copia a ``destino`` las salidas oficiales que el paso pedido necesita. Nunca escribe en ``data/processed``."""
    origen = carpeta_oficial(stem)
    destino.mkdir(parents=True, exist_ok=True)
    copiados = []
    for k in PREVIOS[start_step]:
        f = origen / ARCHIVOS[k]
        if f.exists():
            (destino / ARCHIVOS[k]).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(f, destino / ARCHIVOS[k])
            copiados.append(ARCHIVOS[k])
    return copiados


def _commit() -> str | None:
    try:
        r = subprocess.run(["git", "rev-parse", "HEAD"], cwd=rutas.raiz(), capture_output=True, text=True, timeout=5)
        sucio = subprocess.run(["git", "status", "--porcelain", "--", "src"], cwd=rutas.raiz(), capture_output=True, text=True, timeout=5).stdout.strip()
        return (r.stdout.strip() + ("+cambios" if sucio else "")) if r.returncode == 0 else None
    except Exception:
        return None


def procedencia(img_path: Path, cal: dict, start_step: str, destino: str) -> dict:
    """Commit, parámetros, hash de la imagen y versiones: se guarda junto a cada salida nueva."""
    import importlib.metadata as md

    versiones = {}
    for paquete in ("numpy", "scipy", "scikit-image", "skan", "tifffile", "pandas", "cellpose", "torch"):
        try:
            versiones[paquete] = md.version(paquete)
        except md.PackageNotFoundError:
            versiones[paquete] = None
    return {
        "fecha": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "destino": destino,
        "desde_paso": start_step,
        "imagen": img_path.relative_to(rutas.raiz()).as_posix(),
        "imagen_sha256": imagenes.sha256(img_path),
        "parametros": cal,
        "commit": _commit(),
        "astrocitos": __version__,
        "python": platform.python_version(),
        "versiones": versiones,
    }


def escribir_procedencia(out_dir: Path, datos: dict) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "procedencia.json").write_text(json.dumps(datos, indent=2, ensure_ascii=False))
