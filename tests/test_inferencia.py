"""Inferencia con el animal como unidad: piezas con respuesta exacta, un proyecto sintético 4 contra 3 y los datos reales."""

import json
import math
import shutil

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from astrocitos import imagenes, inferencia as inf
from conftest import RAIZ_REAL, escribir_salidas, escribir_tif


# ------------------------------------------------------------------ piezas sueltas

def test_permutacion_exacta_separacion_completa():
    r = inf.permutacion_exacta([1, 2, 3, 4], [5, 6, 7])
    assert r["n_asignaciones"] == 35
    assert r["p_cola_superior"] == pytest.approx(1 / 35)
    assert r["p"] == pytest.approx(2 / 35)
    assert r["p_minimo_posible"] == pytest.approx(2 / 35)


def test_permutacion_exacta_sin_diferencia_y_simetrica():
    assert inf.permutacion_exacta([3, 3, 3, 3], [3, 3, 3])["p"] == 1.0
    a, b = [1.0, 4.0, 2.5, 7.0], [3.0, 5.0, 2.0]
    assert inf.permutacion_exacta(a, b)["p"] == pytest.approx(inf.permutacion_exacta([-x for x in a], [-x for x in b])["p"])


def test_permutacion_cuenta_a_mano():
    # 2 contra 2: 6 asignaciones; diferencias hip − ctl de {1,2} contra {3,4}: la observada (hip = {3,4}) es la mayor.
    r = inf.permutacion_exacta([1, 2], [3, 4])
    assert r["n_asignaciones"] == 6
    assert r["p_cola_superior"] == pytest.approx(1 / 6)
    assert r["p"] == pytest.approx(2 / 6)


def test_diferencia_welch_contra_la_formula():
    a, b = [1, 2, 3, 4], [5, 6, 7]
    r = inf.diferencia_welch(a, b)
    va, vb = np.var(a, ddof=1) / 4, np.var(b, ddof=1) / 3  # 0,41667 y 0,33333
    gl = (va + vb) ** 2 / (va**2 / 3 + vb**2 / 2)
    q = stats.t.ppf(0.975, gl)
    assert r["estimacion"] == pytest.approx(3.5)
    assert r["ee"] == pytest.approx(math.sqrt(0.75))
    assert r["gl"] == pytest.approx(gl) and gl == pytest.approx(4.959, abs=1e-3)
    assert r["ic95"] == pytest.approx([3.5 - q * math.sqrt(0.75), 3.5 + q * math.sqrt(0.75)])
    assert r["porcentaje"] == pytest.approx(140.0)  # 3,5 / 2,5
    ci = stats.ttest_ind(b, a, equal_var=False).confidence_interval()
    assert r["ic95"] == pytest.approx([ci.low, ci.high])


def test_hedges_g():
    r = inf.hedges_g([1, 2, 3, 4], [5, 6, 7])
    sp = math.sqrt((3 * np.var([1, 2, 3, 4], ddof=1) + 2 * 1.0) / 5)
    d = 3.5 / sp
    j = 1 - 3 / 19
    assert r["d_cohen"] == pytest.approx(d)
    assert r["estimacion"] == pytest.approx(j * d)
    k = math.sqrt(12 / 7)
    lo, hi = (x / j * k for x in r["ic95"])  # no centralidad en los extremos
    assert stats.nct.cdf(d * k, 5, lo) == pytest.approx(0.975, abs=1e-6)
    assert stats.nct.cdf(d * k, 5, hi) == pytest.approx(0.025, abs=1e-6)
    assert r["ic95"][0] < r["estimacion"] < r["ic95"][1]
    assert inf.hedges_g([5, 6, 7, 8], [1, 2, 3])["estimacion"] < 0


def test_benjamini_hochberg_y_holm():
    assert inf.benjamini_hochberg([0.01, 0.04, 0.03, 0.005]) == pytest.approx([0.02, 0.04, 0.04, 0.02])
    q = inf.benjamini_hochberg([0.5, float("nan")])
    assert q[0] == pytest.approx(0.5) and math.isnan(q[1])
    assert inf.holm([0.04, 0.01]) == pytest.approx([0.04, 0.02])


def test_potencia_4_contra_3():
    p = inf.potencia_t(4, 3)
    assert p["d_minimo_detectable"] == pytest.approx(2.684, abs=0.01)
    assert inf.n_por_grupo(1.0) == 17
    assert inf.n_por_grupo(0.0) is None


def test_tanda_desde_el_nombre():
    assert inf.tanda_de("Inmuno 26-07-23-CTL-1-2a") == "26-07-23"
    assert inf.tanda_de("Inmuno 01-08-23 glia limitante.lif - hipo 408 a") == "01-08-23"
    assert inf.tanda_de("ctl 2501 b") == inf.SIN_TANDA


# ------------------------------------------------------------------ proyecto sintético: 4 animales CTL y 3 de hipoxia

# Valor por animal de la longitud total = media de las medianas de sus preparados: CTL 1, 2, 3, 4; hipoxia 5, 6, 7.
CELULAS = {
    ("CTL", "CTL A"): {"26-07-23 ctl a1": [0, 0, 5], "01-08-23 ctl a2": [2]},  # medianas 0 y 2 → 1 (no 1,75 = media de células)
    ("CTL", "CTL B"): {"26-07-23 ctl b1": [2, 2]},
    ("CTL", "CTL C"): {"26-07-23 ctl c1": [1, 3, 9], "01-08-23 ctl c2": [3]},  # 3 y 3 → 3
    ("CTL", "CTL D"): {"01-08-23 ctl d1": [4, 4, 4]},
    ("hip", "hip E"): {"26-07-23 hip e1": [5, 5], "01-08-23 hip e2": [4, 6]},  # 5 y 5 → 5
    ("hip", "hip F"): {"26-07-23 hip f1": [6]},
    ("hip", "hip G"): {"01-08-23 hip g1": [7, 7, 7], "sin fecha g2": [6, 8]},  # 7 y 7 → 7
}


@pytest.fixture
def cuatro_contra_tres(tmp_path, monkeypatch):
    raiz = tmp_path / "p"
    (raiz / "config").mkdir(parents=True)
    shutil.copy(RAIZ_REAL / "config/parametros.json", raiz / "config/parametros.json")
    for (grupo, animal), preps in CELULAS.items():
        for i, (stem, valores) in enumerate(preps.items()):
            escribir_tif(raiz / f"data/raw/{grupo}/{animal}/{stem}.tif", z=2, y=8, x=8, semilla=i)
            celulas = [{"label": j + 1, "total_branch_length_um": float(v), "auc": float(v) * 2 + j % 2,
                        "critical_radius_um": 3.0 + j} for j, v in enumerate(valores)]
            # Curva de Sholl de 2 radios: intersecciones = valor de la célula en ambos.
            sholl = [{"label": j + 1, "radius_um": r, "intersections": int(v)} for j, v in enumerate(valores) for r in (0.0, 0.5)]
            escribir_salidas(raiz, stem, celulas, sholl=sholl)
    monkeypatch.setenv("ASTROCITOS_RAIZ", str(raiz))
    return raiz


def _metrica(r, clave):
    return next(m for m in r["metricas"] if m["clave"] == clave)


def test_agregacion_y_estimacion_por_animal(cuatro_contra_tres):
    r = inf.analizar()
    json.dumps(r, allow_nan=False)  # serializable, sin NaN
    assert r["diseno"]["n"]["CTL"] == {"animales": 4, "preparados": 6, "celulas": 13}
    assert r["diseno"]["n"]["Hypoxia"] == {"animales": 3, "preparados": 5, "celulas": 10}
    m = _metrica(r, "total_branch_length_um")
    assert m["rol"] == "principal_propuesta"
    valores = {a["animal"]: a["valor"] for a in m["animales"]}
    assert valores == {"CTL A": 1, "CTL B": 2, "CTL C": 3, "CTL D": 4, "hip E": 5, "hip F": 6, "hip G": 7}
    assert m["por_grupo"]["CTL"]["media"] == pytest.approx(2.5)
    assert m["diferencia"]["estimacion"] == pytest.approx(3.5)
    assert m["permutacion"]["p"] == pytest.approx(2 / 35)
    assert m["permutacion"]["p_minimo_posible"] == pytest.approx(2 / 35)
    assert "Holm" in m["permutacion"]["ajuste"]
    assert _metrica(r, "critical_radius_um")["rol"] == "exploratoria"
    assert "Benjamini-Hochberg" in _metrica(r, "critical_radius_um")["permutacion"]["ajuste"]
    assert any("2/35" in a or "0.0571" in a for a in r["avisos"])
    assert any("a posteriori" in a for a in r["avisos"])


def test_metrica_sin_datos_no_rompe(cuatro_contra_tres):
    m = _metrica(inf.analizar(mixto=False), "nucleus_volume_um3")
    assert "error" in m and "permutacion" not in m


def test_tandas(cuatro_contra_tres):
    d = inf.analizar(mixto=False)["diseno"]
    assert d["tandas"]["sin_tanda"] == ["sin fecha g2"]
    g = next(a for a in d["animales"] if a["animal"] == "hip G")
    assert g["preparados_por_tanda"] == {"01-08-23": 1, inf.SIN_TANDA: 1}


def test_sholl_por_animal_y_rango(cuatro_contra_tres):
    s = inf.analizar(mixto=False)["sholl"]
    ctl = next(x for x in s["por_grupo"] if x["grupo"] == "CTL" and x["radius_um"] == 0.0)
    # Curva por animal = media de las curvas de sus preparados: A (5/3 + 2)/2, B 2, C (13/3 + 3)/2, D 4.
    esperado = [(5 / 3 + 2) / 2, 2, (13 / 3 + 3) / 2, 4]
    assert ctl["media"] == pytest.approx(np.mean(esperado))
    assert (ctl["min"], ctl["max"], ctl["n_animales"]) == (pytest.approx(min(esperado)), pytest.approx(max(esperado)), 4)
    # Radio máximo con intersecciones: 0,5 en toda célula con valor > 0; CTL A tiene células nulas.
    rmax = {a["animal"]: a["valor"] for a in _metrica(inf.analizar(mixto=False), "sholl_radio_max_um")["animales"]}
    assert rmax["CTL A"] == pytest.approx((0.0 + 0.5) / 2)  # medianas por preparado 0 (0, 0, 0,5) y 0,5


def test_modelo_mixto_informa_su_estado(cuatro_contra_tres):
    m = _metrica(inf.analizar(), "total_branch_length_um")["mixto"]
    assert m["gl"] == 5 and m["n_animales"] == 7
    assert isinstance(m["ajustado"], bool)
    if m["ajustado"]:
        assert {"convergio", "advertencias", "icc_animal", "icc_preparado", "diferencia"} <= set(m)


def test_modelo_mixto_sin_animales_suficientes():
    c = pd.DataFrame({"grupo": ["CTL", "CTL", "Hypoxia", "Hypoxia"], "carpeta": ["A", "A", "B", "B"],
                      "preparado": ["a", "a2", "b", "b2"], "tanda": ["x"] * 4, "y": [1.0, 2.0, 3.0, 4.0]})
    r = inf.modelo_mixto(c, "y")
    assert r["ajustado"] is False and "dos animales" in r["error"]


def test_pca_descriptivo(cuatro_contra_tres):
    p = inf.analizar(mixto=False)["pca"]
    assert len(p["animales"]) == 7 and "Hotelling" in p["nota"]
    assert set(p["animales"][0]) == {"grupo", "animal", "PC1", "PC2"}  # sin p-valores
    assert set(p) == {"nota", "variables", "varianza_explicada", "cargas", "animales", "preparados"}  # ni prueba multivariada


def test_cache_por_huella(cuatro_contra_tres):
    r1 = inf.obtener()
    assert inf.ruta_cache().exists()
    assert inf.obtener() == r1  # sale de la caché
    f = cuatro_contra_tres / "data/processed/26-07-23 hip f1/skeletons/summary.csv"
    f.write_text(f.read_text().replace("6.0", "9.0"))
    r2 = inf.obtener()
    assert r2["procedencia"]["huella_entradas"] != r1["procedencia"]["huella_entradas"]
    assert {a["animal"]: a["valor"] for a in _metrica(r2, "total_branch_length_um")["animales"]}["hip F"] == 9


# ------------------------------------------------------------------ datos reales

@pytest.mark.skipif(not (RAIZ_REAL / "data/processed").is_dir(), reason="sin data/processed")
def test_datos_reales_son_4_contra_3_animales(monkeypatch):
    monkeypatch.setenv("ASTROCITOS_RAIZ", str(RAIZ_REAL))
    r = inf.analizar()
    n = r["diseno"]["n"]
    assert (n["CTL"]["animales"], n["Hypoxia"]["animales"]) == (4, 3)
    assert (n["CTL"]["preparados"], n["Hypoxia"]["preparados"]) == (23, 21)
    assert (n["CTL"]["celulas"], n["Hypoxia"]["celulas"]) == (714, 614)
    assert sorted(r["diseno"]["tandas"]["sin_tanda"]) == ["ctl 2501", "ctl 2501 b"]
    for m in r["metricas"]:
        assert m["n"]["CTL"]["animales"] == 4 and m["n"]["Hypoxia"]["animales"] == 3
        assert m["permutacion"]["p"] >= 2 / 35 - 1e-12
    assert r["metricas_principales_propuestas"] == ["total_branch_length_um", "auc"]
