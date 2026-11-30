"""Nombres y colores de grupos, canales y capas: una sola tabla, que usan la API, las vistas PNG y Napari."""

from __future__ import annotations

# Los colores de grupo de streamlit/ui/plots.py.
GRUPOS = {
    "CTL": {"nombre": "Control", "color": "#1f77b4"},
    "Hypoxia": {"nombre": "Hipoxia", "color": "#d62728"},
}

# Canales: convención del proyecto (DAPI azul, GFAP verde), como en los visores de Napari.
CANALES = {
    "dapi": {"nombre": "DAPI", "color": "#3b82f6", "napari": "blue"},
    "gfap": {"nombre": "GFAP", "color": "#22c55e", "napari": "green"},
}

# Capas por paso. ``archivo`` es el nombre en data/processed/<stem>/; ``dims`` 3 o 2; ``tipo`` binaria o etiquetas.
CAPAS = {
    "otsu": {"nombre": "01 · Otsu (DAPI)", "archivo": "01_otsu_mask.tif", "dims": 3, "tipo": "binaria", "color": "#06b6d4", "paso": "01"},
    "cellpose": {"nombre": "02 · Núcleos de Cellpose", "archivo": "02_cellpose_mask.tif", "dims": 3, "tipo": "etiquetas", "color": "#f8fafc", "paso": "02"},
    "gfap_filtrado": {"nombre": "03 · Núcleos con GFAP perinuclear", "archivo": "03_gfap_filtered_mask.tif", "dims": 3, "tipo": "etiquetas", "color": "#facc15", "paso": "03"},
    "final": {"nombre": "03 · Astrocitos finales (tras volumen)", "archivo": "04_final_astrocytes_mask.tif", "dims": 3, "tipo": "etiquetas", "color": "#f472b6", "paso": "03"},
    "final_2d": {"nombre": "04 · Astrocitos finales proyectados", "archivo": "04_final_astrocytes_mask_2d.tif", "dims": 2, "tipo": "etiquetas", "color": "#f472b6", "paso": "04"},
    "esqueleto": {"nombre": "04 · Esqueleto 2D", "archivo": "05_skeleton_labels_2d.tif", "dims": 2, "tipo": "esqueleto", "color": "#fde047", "paso": "04"},
}

FONDOS = {
    "gfap": "GFAP",
    "dapi": "DAPI",
    "compuesto": "DAPI y GFAP",
    "gfap_2d": "GFAP proyectado (paso 04)",
}


def rgb(color: str) -> tuple[int, int, int]:
    c = color.lstrip("#")
    return int(c[0:2], 16), int(c[2:4], 16), int(c[4:6], 16)
