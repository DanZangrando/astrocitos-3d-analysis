"""Calibración sin pisar la corrida oficial, tareas en disco, parámetros y vistas."""

import json
import time

import numpy as np
import pytest
import tifffile

from astrocitos import corrida, imagenes, parametros, rutas, trabajo, vistas


def test_calibracion_copia_entradas_y_no_escribe_en_processed(proyecto):
    od = proyecto / "data/processed/ctl a1"
    od.mkdir(parents=True)
    tifffile.imwrite(od / "01_otsu_mask.tif", np.ones((4, 64, 64), np.uint8))
    tifffile.imwrite(od / "02_cellpose_mask.tif", np.zeros((4, 64, 64), np.uint16))
    antes = {p: p.stat().st_mtime for p in od.iterdir()}
    destino = rutas.calibraciones() / "t1" / "ctl a1"
    copiados = corrida.preparar_calibracion("ctl a1", destino, "03")
    assert copiados == ["01_otsu_mask.tif", "02_cellpose_mask.tif"]
    assert {p: p.stat().st_mtime for p in od.iterdir()} == antes
    assert rutas.calibraciones() != rutas.procesados()


def test_tarea_corre_en_otro_proceso_y_deja_estado(proyecto, monkeypatch):
    # El cálculo real se reemplaza por un doble dentro del proceso hijo: se ejecuta el mismo módulo con un pedido de paso 04
    # sobre un preparado sin máscara, y la tarea tiene que terminar en error informado, sin tocar data/processed.
    estado = trabajo.lanzar({"destino": "calibracion", "desde": "04", "preparados": ["ctl a1"], "parametros": {"SHOLL_STEP_UM": 1.0}})
    for _ in range(200):
        e = trabajo.leer(estado["id"])
        if e["estado"] not in ("en_cola", "corriendo"):
            break
        time.sleep(0.1)
    assert e["estado"] == "error"
    assert "04_final_astrocytes_mask.tif" in e["errores"][0]["error"]
    assert not (proyecto / "data/processed").exists()
    assert (rutas.calibraciones() / estado["id"] / "ctl a1").is_dir()
    assert e["pedido"]["cal"]["SHOLL_STEP_UM"] == 1.0


def test_tarea_terminada_con_doble(proyecto, monkeypatch):
    llamadas = []

    def doble(img_path, out_dir, cal, start_step, overwrite_from_step=True, progreso=None):
        progreso("04 · Esqueleto y Sholl 2D")
        llamadas.append((img_path.stem, out_dir, start_step))
        return {}

    monkeypatch.setattr(corrida, "correr_preparado", doble)
    monkeypatch.setattr(corrida, "procedencia", lambda *a: {"doble": True})
    limpio = trabajo.validar_pedido({"destino": "oficial", "desde": "04", "preparados": ["ctl a1", "hip c1"]})
    ruta = rutas.tareas() / "abc.json"
    rutas.tareas().mkdir(parents=True)
    trabajo.escribir(ruta, {"id": "abc", "estado": "en_cola", "pedido": limpio, "hecho": 0, "total": 2, "errores": []})
    assert trabajo.correr(ruta) == 0
    e = json.loads(ruta.read_text())
    assert e["estado"] == "lista" and e["hecho"] == 2
    assert [x[0] for x in llamadas] == ["ctl a1", "hip c1"]
    assert llamadas[0][1] == rutas.procesados() / "ctl a1"


@pytest.mark.parametrize("pedido, mensaje", [
    ({"desde": "05", "preparados": ["ctl a1"]}, "paso de inicio"),
    ({"desde": "04", "preparados": ["../../etc"]}, "no existen"),
    ({"desde": "04", "preparados": ["ctl a1", "hip c1"]}, "un preparado por vez"),
    ({"desde": "04", "destino": "oficial", "preparados": ["ctl a1"], "parametros": {"SHOLL_STEP_UM": 1.0}}, "parámetros oficiales"),
    ({"desde": "04", "preparados": ["ctl a1"], "parametros": {"SHOLL_STEP_UM": 0.1}}, "menor que"),
    ({"desde": "04", "preparados": ["ctl a1"], "parametros": {"NO_EXISTE": 1}}, "desconocidos"),
])
def test_pedidos_invalidos(proyecto, pedido, mensaje):
    with pytest.raises(ValueError, match=mensaje):
        trabajo.validar_pedido(pedido)


def test_tarea_inexistente_o_con_nombre_raro(proyecto):
    with pytest.raises(KeyError):
        trabajo.leer("../config/parametros")
    with pytest.raises(KeyError):
        trabajo.leer("noexiste")


def test_parametros(proyecto):
    of = parametros.oficiales()
    assert of["SHOLL_STEP_UM"] == 0.5
    v = parametros.validar({"NUCLEUS_DIAMETER": 35, "CONNECT_SKELETON_FRAGMENTS": False, "PROJECTION_2D_METHOD": "mean"})
    assert v["NUCLEUS_DIAMETER"] == 35 and v["MAX_DILATION_ITERATIONS"] == of["MAX_DILATION_ITERATIONS"]
    with pytest.raises(ValueError):
        parametros.validar({"PROJECTION_2D_METHOD": "min"})
    with pytest.raises(ValueError):
        parametros.validar({"CELLPOSE_USE_GPU": 1})
    with pytest.raises(ValueError):
        parametros.validar({"SHOLL_MIN_RADIUS_UM": 30.0})
    guardados = parametros.guardar_oficiales({"SHOLL_STEP_UM": 1.0})
    assert parametros.oficiales() == guardados and guardados["SHOLL_STEP_UM"] == 1.0
    # Cada clave del esquema existe en el archivo oficial, y cada clave del archivo está en el esquema o declarada sin efecto.
    assert set(parametros.PARAMETROS) <= set(of)
    assert set(of) <= set(parametros.PARAMETROS) | set(parametros.SIN_EFECTO)


def test_vista_png(proyecto):
    p = imagenes.buscar("ctl a1")
    od = proyecto / "data/processed/ctl a1"
    od.mkdir(parents=True)
    tifffile.imwrite(od / "01_otsu_mask.tif", np.ones((4, 64, 64), np.uint8))
    png = vistas.vista(p.ruta, od, "compuesto", "otsu", None, parametros.oficiales(), ancho=128)
    assert png[:8] == b"\x89PNG\r\n\x1a\n"
    with pytest.raises(FileNotFoundError):
        vistas.vista(p.ruta, od, "gfap", "cellpose", 1, parametros.oficiales())
    with pytest.raises(ValueError):
        vistas.vista(p.ruta, od, "rojo", None, None, parametros.oficiales())


def test_metadatos_sin_voxel(proyecto):
    md = imagenes.metadatos(imagenes.buscar("ctl a1").ruta)
    assert md["axes"] == "ZCYX" and md["shape"] == [4, 2, 64, 64]
