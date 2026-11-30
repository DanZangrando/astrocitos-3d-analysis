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


def _inferencia_doble():
    """Un resultado con la forma de ``inferencia.analizar()``, reducido a una métrica de la familia y una descriptiva."""
    n = {"CTL": {"animales": 4, "preparados": 23, "celulas": 714}, "Hypoxia": {"animales": 3, "preparados": 21, "celulas": 614}}
    grupo = lambda media, ee, k: {"media": media, "de": ee * k ** 0.5, "ee": ee, "min": media - 1, "max": media + 1, "n": k}
    welch = {"estimacion": -35.8, "ic95": [-80.0, 9.0], "ee": 17.7, "gl": 4.6, "t": -2.0, "p": 0.103, "porcentaje": -36.6,
             "porcentaje_ic95": [-80.0, 9.0], "p_holm": 0.725}
    perm = {"p": 5 / 35, "n_asignaciones": 35, "p_minimo_posible": 1 / 35, "estadistico": "|media Hipoxia − media CTL|"}
    base = {"etiqueta": "Longitud total del esqueleto", "unidad": "µm", "grupo": "Topología", "agregacion": "media_celulas", "n": n,
            "animales": [{"grupo": "CTL", "animal": "CTL A", "valor": 97.8, "n_preparados": 2, "n_celulas": 10}],
            "por_grupo": {"CTL": grupo(97.8, 15.0, 4), "Hypoxia": grupo(62.0, 9.5, 3)}, "welch": welch,
            "hedges_g": {"estimacion": -1.3, "ic95": [-2.8, 0.3], "d_cohen": -1.5, "j": 0.84},
            "potencia": {"observada": 0.3, "n_por_grupo_para_80": 11}, "permutacion": perm}
    return {
        "procedencia": {"fecha": "2026-11-30T19:00:00-0300", "commit": "abc", "astrocitos": "0.1.0", "version_inferencia": "2",
                        "huella_entradas": "f" * 64, "entradas": ["skeletons/summary.csv"], "versiones": {"numpy": "2.2.6"}},
        "diseno": {"unidad_experimental": "animal", "definicion": "Cada carpeta es un animal.", "agregacion": "media", "agregacion_sensibilidad": "mediana",
                   "n": n, "animales": [{"grupo": "CTL", "animal": "CTL A", "n_preparados": 2, "n_celulas": 10, "preparados_por_tanda": {"26-07-23": 2}}],
                   "tandas": {"criterio": "nombre", "sin_tanda": [], "nota": "Todos tienen tanda."}},
        "avisos": ["Unidad experimental: el animal."],
        "metricas_principales_propuestas": ["total_branch_length_um"],
        "familia_holm": {"metricas": ["total_branch_length_um"], "p_de": "t de Welch", "referencia_entregada": {"p_holm_todas": 0.725, "coincide": True}},
        "metricas": [
            {**base, "clave": "total_branch_length_um", "rol": "principal_propuesta", "familia_holm": True,
             "referencia_entregada": {"campos": {"p_perm": {"entregado": 0.143, "recalculado": 5 / 35, "coincide": True}}, "coincide": True,
                                      "coincide_salvo_redondeo": True, "difieren": [], "nota": None, "p_informe_anterior": 0.018}},
            {**base, "clave": "n_endpoints", "etiqueta": "Terminaciones", "rol": "exploratoria", "familia_holm": False,
             "welch": {**welch, "p_holm": None}},
        ],
        "potencia": {"n": {"CTL": 4, "Hypoxia": 3}, "alfa": 0.05, "potencia_objetivo": 0.8, "d_minimo_detectable": 2.68,
                     "potencia_para_d": {"1.0": 0.19}, "p_minimo_permutacion": 1 / 35, "nota": "t no central"},
        "sholl": {"nota": "curvas", "curvas_por_animal": [], "por_grupo": [],
                  "modelos": [{"df_spline": 4, "wald_grupo_total": {"chi2": 11.6, "gl": 5, "p_asintotico": 0.04, "p_perm": 5 / 35}}]},
        "pca": {"error": "Faltan animales para el PCA."},
        "referencia_entregada": {"fecha": "2026-11-30", "fuente": "resumen"},
    }


def test_inferencia_con_doble(cliente, monkeypatch):
    from astrocitos import inferencia

    llamadas = []

    def doble(usar_cache=True, escribir=True):
        llamadas.append(usar_cache)
        return _inferencia_doble()

    monkeypatch.setattr(inferencia, "obtener", doble)
    r = cliente.get("/api/inferencia")
    assert r.status_code == 200
    d = r.json()
    assert d["diseno"]["n"]["CTL"]["animales"] == 4 and d["metricas"][0]["welch"]["p_holm"] == 0.725
    assert d["sholl"]["modelos"][0]["wald_grupo_total"]["gl"] == 5 and d["pca"]["error"]
    assert cliente.get("/api/inferencia", params={"recalcular": True}).status_code == 200
    assert llamadas == [True, False]
    csv = cliente.get("/api/inferencia/tabla.csv").text.splitlines()
    assert len(csv) == 2  # encabezado y la única métrica de la familia
    assert "p_permutacion" in csv[0] and "total_branch_length_um" in csv[1]


def test_documento_metodos(cliente, proyecto):
    assert cliente.get("/api/documentos/metodos").status_code == 404  # el proyecto de juguete no lo tiene
    (proyecto / "docs/estadistica").mkdir(parents=True)
    (proyecto / "docs/estadistica/metodos.md").write_text("# Métodos\n")
    r = cliente.get("/api/documentos/metodos")
    assert r.status_code == 200 and r.text.startswith("# Métodos")
    assert cliente.get("/api/documentos/..%2Fsecreto").status_code == 404


def _celulas_doble():
    perm = {"p": 5 / 35, "n_asignaciones": 35, "p_minimo_posible": 1 / 35, "estadistico": "|media Hipoxia − media CTL|"}
    return {
        "procedencia": {"fecha": "2026-11-30T19:30:00-0300", "commit": "abc", "astrocitos": "0.1.0", "version_inferencia": "2",
                        "huella_entradas": "e" * 64, "entradas": ["skeletons/summary.csv"], "versiones": {}, "version_celulas": "1",
                        "semilla": 1, "n_boot": 10},
        "respuesta": "Para el efecto de la hipoxia, la unidad sigue siendo el animal.",
        "p_minimo_entre_grupos": 1 / 35,
        "metricas": [{
            "clave": "total_branch_length_um", "n_animales": {"CTL": 4, "Hypoxia": 3}, "n_celulas": 1328,
            "control_negativo": {"pares": [{"grupo": "CTL", "animal_1": "CTL A", "animal_2": "CTL B", "n": [10, 12], "p_mann_whitney": 1e-21, "p_t": 1e-19}],
                                 "n_pares": 9, "significativos_mann_whitney": 8, "significativos_t": 8, "mediana_p_mann_whitney": 2.5e-5,
                                 "mediana_p_t": 3.6e-5, "esperado_si_las_celulas_fueran_replicas": 0.45},
            "morfotipos": {"corte": {"percentil_global": 0.75, "valor": 104.9, "criterio": "a ciegas"}, "animales": [{"grupo": "CTL", "animal": "CTL A", "proporcion_grandes": 0.2}],
                           "por_grupo": {"CTL": 0.36, "Hypoxia": 0.15}, "diferencia": {"estimacion": -0.21, "ic95": [-0.49, 0.07]}, "permutacion": perm},
        }],
        "relaciones_dentro_del_animal": [{"x": "nucleus_volume_um3", "y": "total_branch_length_um", "error": "Falta alguna de las variables."}],
        "bayesiano": "No incluido.",
    }


def test_celulas_con_doble(cliente, monkeypatch):
    from astrocitos import celulas

    llamadas = []
    monkeypatch.setattr(celulas, "obtener", lambda usar_cache=True, escribir=True: llamadas.append(usar_cache) or _celulas_doble())
    d = cliente.get("/api/celulas").json()
    assert d["metricas"][0]["control_negativo"]["significativos_t"] == 8 and d["respuesta"].startswith("Para el efecto")
    assert cliente.get("/api/celulas", params={"recalcular": True}).status_code == 200
    assert llamadas == [True, False]


def test_puntos_de_una_relacion(cliente):
    r = cliente.get("/api/celulas/puntos", params={"x": "nucleus_volume_um3", "y": "total_branch_length_um"}).json()
    assert r["puntos"] == [{"grupo": "CTL", "animal": "CTL A", "x": 50.0, "y": 3.0}]
    assert cliente.get("/api/celulas/puntos", params={"x": "label", "y": "auc"}).status_code == 404
