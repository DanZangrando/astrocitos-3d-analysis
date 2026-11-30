"""La API con TestClient, sobre el proyecto de juguete. El cálculo y Napari se reemplazan por dobles."""

import numpy as np
import pytest
import tifffile
from fastapi.testclient import TestClient

from astrocitos import trabajo, visor
from conftest import escribir_salidas


@pytest.fixture
def cliente(proyecto):
    from api.main import app

    escribir_salidas(proyecto, "ctl a1", [{"label": 1, "total_branch_length_um": 3.0, "n_endpoints": 4}],
                     sholl=[{"label": 1, "radius_um": 0.0, "intersections": 2}],
                     nucleos=[{"label": 1, "nucleus_volume_um3": 50.0, "is_astrocyte_candidate": True},
                              {"label": 2, "nucleus_volume_um3": 20.0, "is_astrocyte_candidate": False}])
    escribir_salidas(proyecto, "hip c1", [{"label": 1, "total_branch_length_um": 5.0}])
    tifffile.imwrite(proyecto / "data/processed/ctl a1/01_otsu_mask.tif", np.ones((4, 64, 64), np.uint8))
    return TestClient(app)


def test_salud_y_pasos(cliente):
    s = cliente.get("/api/salud").json()
    assert set(s["grupos"]) == {"CTL", "Hypoxia"} and "otsu" in s["capas"]
    p = cliente.get("/api/pasos").json()
    assert [x["numero"] for x in p["pasos"]] == ["00", "01", "02", "03", "04"]
    assert p["oficiales"]["SHOLL_MAX_RADIUS_UM"] == 25.0
    assert "PRUNING_MIN_VOXELS" in p["sin_efecto"]


def test_preparados(cliente):
    lista = cliente.get("/api/preparados").json()
    assert [x["stem"] for x in lista] == ["ctl a1", "ctl a2", "ctl b1", "hip c1"]
    assert lista[0]["estado"]["otsu"] and not lista[0]["estado"]["nucleos"]
    d = cliente.get("/api/preparados/ctl a1").json()
    assert d["conteos"]["nucleos"] == 2 and d["conteos"]["candidatos_gfap"] == 1 and d["conteos"]["esqueletos"] == 1
    assert d["metadatos"]["voxel_detectado_um"] == {"z": None, "y": None, "x": None}
    assert cliente.get("/api/preparados/no existe").status_code == 404


def test_vista(cliente):
    r = cliente.get("/api/preparados/ctl a1/vista", params={"fondo": "gfap", "capa": "otsu", "z": 1, "ancho": 128})
    assert r.status_code == 200 and r.headers["content-type"] == "image/png"
    assert cliente.get("/api/preparados/ctl a1/vista", params={"capa": "cellpose"}).status_code == 404
    assert cliente.get("/api/preparados/ctl a1/vista", params={"capa": "nada"}).status_code == 422


def test_tablas_de_un_preparado(cliente):
    assert len(cliente.get("/api/preparados/ctl a1/nucleos").json()["filas"]) == 2
    e = cliente.get("/api/preparados/ctl a1/esqueleto").json()
    assert e["esqueleto"][0]["total_branch_length_um"] == 3.0 and e["sholl"] == []


def test_tareas_con_doble(cliente, monkeypatch):
    pedidos = []

    def doble(pedido):
        limpio = trabajo.validar_pedido(pedido)
        pedidos.append(limpio)
        return {"id": "abc123", "estado": "en_cola", "pedido": limpio, "hecho": 0, "total": 1, "errores": []}

    monkeypatch.setattr(trabajo, "lanzar", doble)
    r = cliente.post("/api/tareas", json={"desde": "04", "preparados": ["ctl a1"], "parametros": {"SHOLL_STEP_UM": 1.0}})
    assert r.status_code == 200 and r.json()["id"] == "abc123"
    assert pedidos[0]["destino"] == "calibracion"
    r = cliente.post("/api/tareas", json={"desde": "04", "preparados": ["ctl a1"], "parametros": {"SHOLL_STEP_UM": -1}})
    assert r.status_code == 422 and "menor" in r.json()["detail"]
    assert cliente.get("/api/tareas/noexiste").status_code == 404
    assert cliente.get("/api/tareas").json() == []


def test_fuente_de_otra_tarea_no_se_acepta(cliente):
    assert cliente.get("/api/preparados/ctl a1/vista", params={"fuente": "../x"}).status_code == 404


def test_napari_con_doble(cliente, monkeypatch):
    llamadas = []
    monkeypatch.setattr(visor, "lanzar", lambda img, od, modo, cal: llamadas.append((img.name, od.name, modo)) or 42)
    r = cliente.post("/api/preparados/ctl a1/napari", json={"modo": "2d"})
    assert r.json() == {"pid": 42} and llamadas == [("ctl a1.tif", "ctl a1", "2d")]


def test_comparacion_descriptiva(cliente):
    r = cliente.get("/api/comparacion", params={"metrica": "total_branch_length_um"}).json()
    assert r["n"]["CTL"] == {"celulas": 1, "preparados": 1, "carpetas": 1}
    assert {c["carpeta"]: c["valor"] for c in r["carpetas"]} == {"CTL A": 3.0, "hip C": 5.0}
    assert not any("p" == k or k.startswith("p_") for k in r)
    assert cliente.get("/api/comparacion", params={"metrica": "x"}).status_code == 404
    # Métrica sin valores en hipoxia: n en cero, sin error.
    r = cliente.get("/api/comparacion", params={"metrica": "n_endpoints"}).json()
    assert r["n"]["Hypoxia"]["celulas"] == 0
    assert cliente.get("/api/comparacion/sholl").json()["carpetas"][0]["intersections"] == 2.0


def test_descargas(cliente):
    for nombre in ("celulas", "preparados", "carpetas", "sholl_preparados", "sholl_carpetas"):
        r = cliente.get(f"/api/descargas/{nombre}.csv")
        assert r.status_code == 200 and r.text.splitlines()[0]
    assert cliente.get("/api/descargas/otra.csv").status_code == 404


def test_pipeline_sin_yaml_y_con_yaml(cliente, proyecto):
    assert cliente.get("/api/pipeline").json()["disponible"] is False
    (proyecto / "pipeline.yaml").write_text("""
title: Prueba
graph:
  nodes:
    - {id: img, type: imagen, label: Imagen}
    - {id: t_otsu, type: herramienta, label: Otsu, params: [ninguno], control: {status: sin control}}
    - {id: m, type: mascara, label: Máscara}
    - {id: t_nuevo, type: herramienta, label: Paso nuevo}
  edges:
    - {from: img, to: t_otsu}
    - {from: t_otsu, to: m}
    - {from: m, to: t_nuevo}
""")
    d = cliente.get("/api/pipeline").json()
    assert d["disponible"] and [p["id"] for p in d["pasos"]] == ["t_otsu", "t_nuevo"]
    assert d["pasos"][0]["recibe"][0]["id"] == "img" and d["pasos"][0]["entrega"][0]["id"] == "m"
    assert d["pasos"][0]["app"]["pagina"] == "/nucleos/" and d["pasos"][1]["app"] is None
    (proyecto / "pipeline.yaml").write_text("graph: [roto")
    assert cliente.get("/api/pipeline").json()["disponible"] is False
