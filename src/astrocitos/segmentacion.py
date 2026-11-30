"""Pasos 01 a 03: Otsu sobre DAPI, Cellpose 3D y filtrado de núcleos por GFAP perinuclear, borde y volumen.

Copiado de ``streamlit/ui/pipeline.py`` sin cambios de algoritmo, parámetros por defecto ni nombres de archivo.
Único cambio: Cellpose se importa al usarlo, para que la app arranque sin él (antes se importaba al cargar el módulo).
"""

import json
from pathlib import Path
from typing import Tuple
from concurrent.futures import ProcessPoolExecutor
from functools import partial

import numpy as np
import tifffile
import pandas as pd
from skimage.filters import threshold_otsu
from skimage.measure import regionprops
from skimage.morphology import binary_dilation


def cellpose_disponible() -> bool:
    import importlib.util

    return importlib.util.find_spec("cellpose") is not None and importlib.util.find_spec("torch") is not None


def get_voxel_volume(cal: dict) -> float:
    z_um = float(cal.get('z', 1.0))
    y_um = float(cal.get('y', 1.0))
    x_um = float(cal.get('x', 1.0))
    voxel_vol_um3 = z_um * y_um * x_um
    return voxel_vol_um3 if voxel_vol_um3 > 0 else 1.0

# --- FUNCIONES DE PROYECCIÓN 2D ---

def project_3d_to_2d(volume_3d: np.ndarray, method: str = "max", axis: int = 0) -> np.ndarray:
    """
    Proyecta un volumen 3D a una imagen 2D.
    
    Parameters:
    -----------
    volume_3d : np.ndarray
        Volumen 3D de entrada
    method : str
        Método de proyección: "max", "mean", "sum", "any"
    axis : int
        Eje a lo largo del cual proyectar (default: 0 para Z)
    
    Returns:
    --------
    np.ndarray : Imagen 2D proyectada
    """
    if method == "max":
        return np.max(volume_3d, axis=axis)
    elif method == "mean":
        return np.mean(volume_3d, axis=axis)
    elif method == "sum":
        return np.sum(volume_3d, axis=axis)
    elif method == "any":
        return np.any(volume_3d, axis=axis)
    else:
        raise ValueError(f"Método de proyección no soportado: {method}")

def project_mask_labels_2d(mask_labels_3d: np.ndarray, method: str = "max") -> np.ndarray:
    """
    Proyecta máscaras con labels preservando las etiquetas.
    Para máscaras con labels, usa método inteligente para preservar información.
    """
    if method in ["max", "any"]:
        # Para labels, buscar el label más frecuente por pixel en Z
        projection = np.zeros(mask_labels_3d.shape[1:], dtype=mask_labels_3d.dtype)
        
        for y in range(mask_labels_3d.shape[1]):
            for x in range(mask_labels_3d.shape[2]):
                z_vals = mask_labels_3d[:, y, x]
                non_zero = z_vals[z_vals > 0]
                if len(non_zero) > 0:
                    # Tomar el label más frecuente o el primero si hay empate
                    unique, counts = np.unique(non_zero, return_counts=True)
                    projection[y, x] = unique[np.argmax(counts)]
        
        return projection
    else:
        # Para otros métodos, usar proyección simple
        return project_3d_to_2d(mask_labels_3d, method)


# --- PASO 1: Otsu ---

def run_otsu_and_save(dapi_vol: np.ndarray, out_dir: Path) -> Tuple[np.ndarray, float]:
    """Calcula y guarda la máscara de Otsu."""
    thr = threshold_otsu(dapi_vol)
    otsu_mask = (dapi_vol > thr)
    tifffile.imwrite(out_dir / "01_otsu_mask.tif", otsu_mask.astype(np.uint8))
    return otsu_mask.astype(np.uint8), float(thr)

# --- PASO 2: Cellpose ---

def run_cellpose_and_save(dapi_vol_clean: np.ndarray, out_dir: Path, nucleus_diameter: int, use_gpu: bool) -> np.ndarray:
    """Ejecuta Cellpose y guarda la máscara de núcleos."""
    try:
        from cellpose import models as _cp_models  # type: ignore
    except Exception:
        _cp_models = None
    if _cp_models is None:
        raise RuntimeError("Cellpose no está instalado: instalá el extra con `uv pip install -e '.[cellpose]'`.")
    try:
        model = _cp_models.CellposeModel(gpu=use_gpu)
    except Exception:
        print("ADVERTENCIA: No se pudo inicializar GPU; se usará CPU.")
        model = _cp_models.CellposeModel(gpu=False)

    masks, _, _ = model.eval(
        dapi_vol_clean,
        diameter=int(nucleus_diameter),
        z_axis=0,
        do_3D=True,
    )
    tifffile.imwrite(out_dir / "02_cellpose_mask.tif", masks.astype(np.uint16))
    return masks.astype(np.uint16)

# --- PASO 3: Filtrado de Astrocitos (Paralelizado) ---

def _calculate_background_stats(channel: np.ndarray, otsu_mask: np.ndarray) -> Tuple[float, float]:
    """Calcula la media y std del fondo (definido como fuera de la máscara de Otsu)."""
    background_voxels = channel[otsu_mask == 0]
    if background_voxels.size < 100:
        background_voxels = channel
    
    bg_mean = float(np.mean(background_voxels))
    bg_std = float(np.std(background_voxels))
    return bg_mean, (bg_std if bg_std > 1e-6 else 1.0) 

def _process_nucleus_filter(nucleus_props, cellpose_masks, gfap_channel, se, gfap_decision_thr, voxel_vol_um3, 
                            border_margin_um=0.0, spacing_yx=(0.3, 0.3), img_shape_yx=(0, 0)):
    """
    Función worker para procesar un solo núcleo (usada por ProcessPoolExecutor).
    
    Filtrado basado en:
    1. Intensidad de GFAP en el shell perinuclear.
    2. Distancia a los bordes de la imagen (XY) para asegurar Sholl completo.
    
    ESFERICIDAD: Se calcula en 2D a partir de la proyección MIP del núcleo 3D.
    Usa la fórmula de circularidad: 4π * area / perimeter²
    """
    label = nucleus_props.label
    nucleus_mask = (cellpose_masks == label)
    
    dilated_mask = binary_dilation(nucleus_mask, footprint=se)
    shell_mask = dilated_mask & ~nucleus_mask
    
    shell_gfap_intensity = 0.0
    if np.any(shell_mask):
        shell_gfap_intensity = float(gfap_channel[shell_mask].mean())

    # --- FILTRADO POR BORDE (Sholl Safety) ---
    label = nucleus_props.label
    centroid = nucleus_props.centroid # (z, y, x)
    cy, cx = centroid[1], centroid[2]
    H, W = img_shape_yx
    dy, dx = spacing_yx
    
    dist_y = min(cy, H - cy) * dy
    dist_x = min(cx, W - cx) * dx
    min_dist_border = min(dist_y, dist_x)
    
    is_near_border = False
    if border_margin_um > 0:
        is_near_border = min_dist_border < border_margin_um
        
    # Decisión basada en GFAP y BORDE
    is_astrocyte = (shell_gfap_intensity > gfap_decision_thr) and not is_near_border
    
    volume_vox = nucleus_props.area
    volume_um3 = float(volume_vox) * voxel_vol_um3
    
    # --- CÁLCULO DE ESFERICIDAD EN 2D (Circularidad) ---
    # Proyección MIP del núcleo
    nucleus_2d = np.max(nucleus_mask, axis=0).astype(np.uint8)
    
    sphericity_2d = np.nan
    if np.any(nucleus_2d):
        # Calcular propiedades en 2D
        props_2d = regionprops(nucleus_2d)
        if len(props_2d) > 0:
            area_2d = props_2d[0].area
            perimeter_2d = props_2d[0].perimeter
            
            if perimeter_2d > 0:
                # Circularidad 2D: 4π * area / perimeter²
                # Valor = 1 para círculo perfecto, < 1 para formas irregulares
                sphericity_2d = (4.0 * np.pi * area_2d) / (perimeter_2d ** 2)
                # Limitar al rango [0, 1] para evitar artefactos de discretización
                sphericity_2d = min(sphericity_2d, 1.0)

    metric_dict = {
        "label": label,
        "nucleus_volume_um3": volume_um3,
        "nucleus_sphericity": sphericity_2d,  # Circularidad 2D
        "shell_gfap_mean": shell_gfap_intensity,
        "dist_to_border_um": min_dist_border,
        "is_near_border": is_near_border,
        "is_astrocyte_candidate": is_astrocyte
    }
    
    return label if is_astrocyte else None, metric_dict


def run_filter_and_save(
    cellpose_masks: np.ndarray, 
    gfap_channel: np.ndarray, 
    otsu_mask: np.ndarray,
    cal: dict,
    out_dir: Path
) -> Tuple[np.ndarray, pd.DataFrame]:
    """
    Filtra núcleos de Cellpose basado en umbrales relativos (std dev) 
    en un shell alrededor del núcleo. (Ejecución PARALELIZADA)
    
    Filtrado basado únicamente en la señal de GFAP en el shell perinuclear.
    """
    
    z_um, y_um, x_um = float(cal.get('z', 1.0)), float(cal.get('y', 0.3)), float(cal.get('x', 0.3))
    voxel_vol_um3 = get_voxel_volume(cal)
    
    shell_radius_um = float(cal.get("SHELL_RADIUS_UM", 2.0))
    shell_r_vox_z = max(1, int(round(shell_radius_um / z_um)))
    shell_r_vox_y = max(1, int(round(shell_radius_um / y_um)))
    shell_r_vox_x = max(1, int(round(shell_radius_um / x_um)))

    se = np.zeros((shell_r_vox_z*2+1, shell_r_vox_y*2+1, shell_r_vox_x*2+1), dtype=np.uint8)
    cz, cy, cx = shell_r_vox_z, shell_r_vox_y, shell_r_vox_x
    z, y, x = np.ogrid[-cz:cz+1, -cy:cy+1, -cx:cx+1]
    mask_struct = (z/shell_r_vox_z)**2 + (y/shell_r_vox_y)**2 + (x/shell_r_vox_x)**2 <= 1
    se[mask_struct] = 1

    gfap_std_thr = float(cal.get("GFAP_STD_DEV_THRESHOLD", 3.0))

    gfap_bg_mean, gfap_bg_std = _calculate_background_stats(gfap_channel, otsu_mask)
    
    gfap_decision_thr = gfap_bg_mean + (gfap_std_thr * gfap_bg_std)
    
    border_margin_um = float(cal.get("BORDER_FILTER_UM", 0.0))

    print(f"--- Filtrado Relativo (GFAP + Borde) ---")
    print(f"GFAP Fondo: {gfap_bg_mean:.2f} ± {gfap_bg_std:.2f}. Umbral Decisión: > {gfap_decision_thr:.2f}")
    if border_margin_um > 0:
        print(f"Filtro de Borde habilitado: {border_margin_um:.1f} µm de margen.")

    nuclei_props = regionprops(cellpose_masks)
    astrocyte_labels = []
    metrics_data = []

    task_func = partial(
        _process_nucleus_filter,
        cellpose_masks=cellpose_masks,
        gfap_channel=gfap_channel,
        se=se,
        gfap_decision_thr=gfap_decision_thr,
        voxel_vol_um3=voxel_vol_um3,
        border_margin_um=border_margin_um,
        spacing_yx=(y_um, x_um),
        img_shape_yx=cellpose_masks.shape[1:]
    )
    
    with ProcessPoolExecutor() as executor:
        results = list(executor.map(task_func, nuclei_props))

    for label, metric_dict in results:
        if label is not None:
            astrocyte_labels.append(label)
        metrics_data.append(metric_dict)

    gfap_filtered_mask = np.where(np.isin(cellpose_masks, astrocyte_labels), cellpose_masks, 0)
    tifffile.imwrite(out_dir / "03_gfap_filtered_mask.tif", gfap_filtered_mask.astype(np.uint16))
    
    # Generar proyección 2D si está habilitada
    proj_2d_enable = bool(cal.get("PROJECTION_2D_ENABLE", True))
    if proj_2d_enable:
        proj_method = str(cal.get("PROJECTION_2D_METHOD", "max")).lower()
        gfap_filtered_2d = project_mask_labels_2d(gfap_filtered_mask, method=proj_method)
        tifffile.imwrite(out_dir / "03_gfap_filtered_mask_2d.tif", gfap_filtered_2d.astype(np.uint16))
    
    df_metrics = pd.DataFrame(metrics_data)
    df_metrics.to_csv(out_dir / "03_nucleus_metrics.csv", index=False)
    
    print(f"Máscara filtrada guardada. {len(astrocyte_labels)} candidatos retenidos.")
    return gfap_filtered_mask.astype(np.uint16), df_metrics


def run_size_filter_and_save(gfap_filtered_mask: np.ndarray, cal: dict, out_dir: Path) -> np.ndarray:
    """Aplica filtro por tamaño físico y guarda 04_final_astrocytes_mask.tif"""
    min_volume_um3 = float(cal.get("MIN_VOLUME_UM3", 75))
    voxel_vol_um3 = get_voxel_volume(cal)
    
    min_voxels = int(np.ceil(min_volume_um3 / voxel_vol_um3)) if min_volume_um3 > 0 else 0
    
    if min_voxels <= 1:
        print("Filtro de tamaño deshabilitado (min_voxels <= 1).")
        tifffile.imwrite(out_dir / "04_final_astrocytes_mask.tif", gfap_filtered_mask.astype(np.uint16))
        return gfap_filtered_mask

    props = regionprops(gfap_filtered_mask)
    kept_labels = [p.label for p in props if p.area >= min_voxels]
    
    final_mask = np.where(np.isin(gfap_filtered_mask, kept_labels), gfap_filtered_mask, 0)
    tifffile.imwrite(out_dir / "04_final_astrocytes_mask.tif", final_mask.astype(np.uint16))
    print(f"Máscara final guardada. Objetos finales: {len(kept_labels)}")
    return final_mask.astype(np.uint16)

# --- PASO 4: Esqueletización (Paralelizado) ---
