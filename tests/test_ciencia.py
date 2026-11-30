"""La ciencia movida al paquete: resultados conocidos en datos sintéticos, y la corrida oficial reproducida tal cual."""

import os
import shutil

import numpy as np
import pandas as pd
import pytest
import tifffile

from astrocitos import corrida, esqueleto_sholl, imagenes, parametros, rutas, segmentacion
from conftest import RAIZ_REAL


def test_otsu_separa_dos_niveles(tmp_path):
    vol = np.zeros((3, 20, 20), np.uint8)
    vol[:, 5:10, 5:10] = 200
    mask, thr = segmentacion.run_otsu_and_save(vol, tmp_path)
    assert 0 <= thr < 200
    assert mask.sum() == 3 * 25
    assert (tmp_path / "01_otsu_mask.tif").exists()


def test_filtro_gfap_y_borde(tmp_path):
    # Dos núcleos cúbicos; sólo el 1 tiene GFAP alrededor. El 3 tiene GFAP pero está pegado al borde.
    cp = np.zeros((5, 60, 60), np.uint16)
    cp[1:4, 18:22, 18:22] = 1
    cp[1:4, 38:42, 38:42] = 2
    cp[1:4, 1:5, 28:32] = 3
    gfap = np.zeros(cp.shape, np.float32)
    gfap[:, 14:26, 14:26] = 100
    gfap[:, 0:9, 24:36] = 100
    gfap[cp > 0] = 0
    otsu = (cp > 0).astype(np.uint8)
    cal = {"z": 1.0, "y": 1.0, "x": 1.0, "SHELL_RADIUS_UM": 2.0, "GFAP_STD_DEV_THRESHOLD": 1.0, "BORDER_FILTER_UM": 5.0}
    filtrada, metricas = segmentacion.run_filter_and_save(cp, gfap, otsu, cal, tmp_path)
    m = metricas.set_index("label")
    assert set(np.unique(filtrada)) == {0, 1}
    assert bool(m.loc[1, "is_astrocyte_candidate"]) and not bool(m.loc[2, "is_astrocyte_candidate"])
    assert bool(m.loc[3, "is_near_border"]) and not bool(m.loc[3, "is_astrocyte_candidate"])
    assert m.loc[1, "nucleus_volume_um3"] == pytest.approx(48.0)
    for f in ("03_gfap_filtered_mask.tif", "03_gfap_filtered_mask_2d.tif", "03_nucleus_metrics.csv"):
        assert (tmp_path / f).exists()


def test_filtro_por_volumen(tmp_path):
    m = np.zeros((2, 10, 10), np.uint16)
    m[0, 0:2, 0:2] = 1  # 4 vóxeles
    m[:, 5:9, 5:9] = 2  # 32 vóxeles
    final = segmentacion.run_size_filter_and_save(m, {"z": 1.0, "y": 1.0, "x": 1.0, "MIN_VOLUME_UM3": 10}, tmp_path)
    assert set(np.unique(final)) == {0, 2}


def test_sholl_de_una_cruz_cuenta_cuatro_cruces(tmp_path):
    # Un núcleo en el centro y una cruz de GFAP de 3 px de ancho y 25 px por brazo: 4 cruces en cada radio.
    mask = np.zeros((3, 81, 81), np.uint16)
    yy, xx = np.ogrid[:81, :81]
    mask[1][(yy - 40) ** 2 + (xx - 40) ** 2 <= 9] = 1
    gfap = np.zeros((3, 81, 81), np.float32)
    gfap[:, 39:42, 15:66] = 200
    gfap[:, 15:66, 39:42] = 200
    gfap += np.random.default_rng(0).random(gfap.shape).astype(np.float32)
    cal = {"y": 1.0, "x": 1.0, "PROJECTION_2D_METHOD": "max", "TERRITORY_EXCLUSION_UM": 0.0, "CONNECT_SKELETON_FRAGMENTS": False,
           "MAX_RADIUS_FROM_NUCLEUS_UM": 100.0, "SHOLL_MIN_RADIUS_UM": 5.0, "SHOLL_MAX_RADIUS_UM": 20.0, "SHOLL_STEP_UM": 5.0}
    skel, sholl = esqueleto_sholl.run_unified_2d_skeleton_and_sholl(mask, gfap, cal, tmp_path)
    assert sholl.radius_um.tolist() == [5.0, 10.0, 15.0, 20.0]
    assert sholl.intersections.tolist() == [4, 4, 4, 4]
    assert int(skel.loc[0, "n_endpoints"]) == 4
    resumen = pd.read_csv(tmp_path / "sholl_summary.csv")
    assert resumen.loc[0, "peak_intersections"] == 4 and resumen.loc[0, "auc"] == pytest.approx(60.0)


PREPARADO_REAL = "Inmuno 26-07-23-CTL-1-2a"


def _copiar_oficial(destino, hasta):
    origen = RAIZ_REAL / "data/processed" / PREPARADO_REAL
    for k in corrida.PREVIOS[hasta]:
        shutil.copy2(origen / corrida.ARCHIVOS[k], destino / corrida.ARCHIVOS[k])
    return origen


def _comparar(origen, destino, tifs, csvs):
    for f in tifs:
        assert np.array_equal(tifffile.imread(origen / f), tifffile.imread(destino / f)), f
    for f in csvs:
        pd.testing.assert_frame_equal(pd.read_csv(origen / f), pd.read_csv(destino / f), check_exact=False, rtol=1e-9)


@pytest.fixture
def real(tmp_path, monkeypatch):
    monkeypatch.setenv("ASTROCITOS_RAIZ", str(RAIZ_REAL))
    if not (RAIZ_REAL / "data/processed" / PREPARADO_REAL).exists():
        pytest.skip("Sin data/processed en este clon")
    destino = tmp_path / PREPARADO_REAL
    destino.mkdir()
    return destino


def test_paso_04_reproduce_la_corrida_oficial(real):
    origen = _copiar_oficial(real, "04")
    p = imagenes.buscar(PREPARADO_REAL)
    corrida.correr_preparado(p.ruta, real, parametros.oficiales(), "04")
    _comparar(origen, real, ["04_final_astrocytes_mask_2d.tif", "05_skeleton_labels_2d.tif", "gfap_projection_2d.tif"],
              ["skeletons/summary.csv", "sholl_2d.csv", "sholl_2d_native.csv", "sholl_summary.csv"])


@pytest.mark.skipif(not os.environ.get("ASTROCITOS_TEST_LENTO"), reason="Tarda unos 3 minutos: ASTROCITOS_TEST_LENTO=1")
def test_paso_03_reproduce_la_corrida_oficial(real):
    origen = _copiar_oficial(real, "03")
    p = imagenes.buscar(PREPARADO_REAL)
    corrida.correr_preparado(p.ruta, real, parametros.oficiales(), "03")
    _comparar(origen, real, ["03_gfap_filtered_mask.tif", "03_gfap_filtered_mask_2d.tif", "04_final_astrocytes_mask.tif", "05_skeleton_labels_2d.tif"],
              ["03_nucleus_metrics.csv", "skeletons/summary.csv", "sholl_2d.csv", "sholl_summary.csv"])


def test_reordenar_ejes():
    a = np.zeros((2, 3, 4, 5))  # C Z Y X
    assert imagenes.reorder_to_zcyx(a, "CZYX").shape == (3, 2, 4, 5)
    assert imagenes.reorder_to_zcyx(np.zeros((3, 4, 5)), "ZYX").shape == (3, 1, 4, 5)
