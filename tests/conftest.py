"""Un proyecto de juguete en una carpeta temporal: data/raw con dos grupos y config/parametros.json."""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import numpy as np
import pytest
import tifffile

RAIZ_REAL = Path(__file__).resolve().parents[1]


def escribir_tif(ruta: Path, z=4, y=64, x=64, semilla=0) -> None:
    rng = np.random.default_rng(semilla)
    vol = rng.integers(0, 20, size=(z, 2, y, x), dtype=np.uint8)
    ruta.parent.mkdir(parents=True, exist_ok=True)
    tifffile.imwrite(ruta, vol, imagej=True, metadata={"axes": "ZCYX"})


@pytest.fixture
def proyecto(tmp_path, monkeypatch):
    raiz = tmp_path / "proyecto"
    escribir_tif(raiz / "data/raw/CTL/CTL A/ctl a1.tif", semilla=1)
    escribir_tif(raiz / "data/raw/CTL/CTL A/ctl a2.tif", semilla=2)
    escribir_tif(raiz / "data/raw/CTL/CTL B/ctl b1.tif", semilla=3)
    escribir_tif(raiz / "data/raw/hip/hip C/hip c1.tif", semilla=4)
    (raiz / "config").mkdir(parents=True)
    shutil.copy(RAIZ_REAL / "config/parametros.json", raiz / "config/parametros.json")
    monkeypatch.setenv("ASTROCITOS_RAIZ", str(raiz))
    return raiz


def escribir_salidas(raiz: Path, stem: str, celulas: list[dict], sholl: list[dict] | None = None, nucleos: list[dict] | None = None) -> Path:
    """Salidas mínimas de un preparado, con los nombres de data/processed."""
    import pandas as pd

    od = raiz / "data/processed" / stem
    (od / "skeletons").mkdir(parents=True, exist_ok=True)
    pd.DataFrame(celulas).to_csv(od / "skeletons/summary.csv", index=False)
    if sholl is not None:
        pd.DataFrame(sholl).to_csv(od / "sholl_2d_native.csv", index=False)
    if nucleos is not None:
        pd.DataFrame(nucleos).to_csv(od / "03_nucleus_metrics.csv", index=False)
    return od
