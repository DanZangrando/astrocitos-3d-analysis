"""Dónde vive cada cosa. Todas las rutas son relativas a la raíz del repositorio; ninguna depende de esta PC.

La raíz se puede cambiar con ``ASTROCITOS_RAIZ`` (los tests la apuntan a una carpeta temporal).
"""

from __future__ import annotations

import os
from pathlib import Path


def raiz() -> Path:
    return Path(os.environ.get("ASTROCITOS_RAIZ") or Path(__file__).resolve().parents[2])


def crudos() -> Path:
    """Imágenes crudas: ``data/raw/<grupo>/<carpeta>/*.tif``."""
    return raiz() / "data" / "raw"


def procesados() -> Path:
    """La corrida oficial: ``data/processed/<stem>/``. Los nombres de archivo son los de la app de Streamlit."""
    return raiz() / "data" / "processed"


def calibraciones() -> Path:
    """Salidas de calibración: ``data/calibracion/<tarea>/<stem>/``. Nunca pisan ``data/processed``."""
    return raiz() / "data" / "calibracion"


def tareas() -> Path:
    """Estado de cada tarea larga, un JSON por tarea."""
    return raiz() / "data" / "tareas"


def parametros_oficiales() -> Path:
    """Los valores de la corrida oficial (antes ``streamlit/calibration.json``)."""
    return raiz() / "config" / "parametros.json"


def pipeline_yaml() -> Path:
    return raiz() / "pipeline.yaml"
