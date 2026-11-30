"""Inferencia con el animal como unidad: piezas con respuesta exacta, un proyecto sintético 4 contra 3 y los datos
reales, contra la tabla entregada el 2026-11-30."""

import json
import math
import shutil

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from astrocitos import inferencia as inf
from conftest import RAIZ_REAL, escribir_salidas, escribir_tif


# ------------------------------------------------------------------ permutación

def test_p_minimo_es_1_sobre_35_con_4_contra_3():
    # Datos asimétricos: la asignación observada es la única con la |diferencia| máxima.
    # hip = {1, 2, 3} da |2 − 9,25| = 7,25 < 8,5 (la observada).
    r = inf.permutacion_exacta([1, 2, 3, 4], [10, 11, 12])
    assert r["n_asignaciones"] == 35
    assert r["p"] == pytest.approx(1 / 35)
    assert r["p_minimo_posible"] == pytest.approx(1 / 35)
    assert 1 / 35 < 2 / 35  # 2/35 es el piso de Mann-Whitney bilateral, no de esta permutación


def test_permutacion_con_datos_simetricos_da_2_sobre_35():
    # Con 1..7, hip = {5, 6, 7} y hip = {1, 2, 3} dan la misma |diferencia| (3,5): dos asignaciones extremas.
    assert inf.permutacion_exacta([1, 2, 3, 4], [5, 6, 7])["p"] == pytest.approx(2 / 35)


def test_permutacion_con_grupos_iguales_tiene_piso_2_sobre_m():
    # 2 contra 2: 6 asignaciones; una asignación y su complemento dan la misma |diferencia|.
    r = inf.permutacion_exacta([1, 2], [3, 4])
    assert r["n_asignaciones"] == 6
    assert r["p"] == pytest.approx(2 / 6)
    assert r["p_minimo_posible"] == pytest.approx(2 / 6)
    assert inf.p_minimo_permutacion(4, 3) == pytest.approx(1 / 35)


def test_permutacion_sin_diferencia():
    assert inf.permutacion_exacta([3, 3, 3, 3], [3, 3, 3])["p"] == 1.0


# ------------------------------------------------------------------ Welch, g, Holm, potencia, Hotelling

def test_welch_contra_la_formula_y_scipy():
    a, b = [1, 2, 3, 4], [5, 6, 7]
    r = inf.welch(a, b)
    va, vb = np.var(a, ddof=1) / 4, np.var(b, ddof=1) / 3  # 0,41667 y 0,33333
    gl = (va + vb) ** 2 / (va**2 / 3 + vb**2 / 2)
    q = stats.t.ppf(0.975, gl)
    assert r["estimacion"] == pytest.approx(3.5)
    assert r["ee"] == pytest.approx(math.sqrt(0.75))
    assert r["gl"] == pytest.approx(gl) and gl == pytest.approx(4.959, abs=1e-3)
    assert r["ic95"] == pytest.approx([3.5 - q * math.sqrt(0.75), 3.5 + q * math.sqrt(0.75)])
    assert r["porcentaje"] == pytest.approx(140.0)  # 3,5 / 2,5
    s = stats.ttest_ind(b, a, equal_var=False)
    assert r["p"] == pytest.approx(s.pvalue) and r["t"] == pytest.approx(s.statistic)
    assert r["ic95"] == pytest.approx([s.confidence_interval().low, s.confidence_interval().high])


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
    assert inf.hedges_g([5, 6, 7, 8], [1, 2, 3])["estimacion"] < 0


def test_holm_y_bh():
    assert inf.holm([0.04, 0.01]) == pytest.approx([0.04, 0.02])
    # Los p de Welch de la tabla entregada: Holm los lleva todos a 8 × 0,0906 ≈ 0,725.
    p = [0.103, 0.130, 0.138, 0.321, 0.226, 0.098, 0.0906, 0.175]
    assert inf.holm(p) == pytest.approx([0.7248] * 8)
    assert inf.benjamini_hochberg([0.01, 0.04, 0.03, 0.005]) == pytest.approx([0.02, 0.04, 0.04, 0.02])


def test_potencia_4_contra_3():
    p = inf.potencia_t(4, 3)
    assert p["d_minimo_detectable"] == pytest.approx(2.684, abs=0.01)
    assert p["p_minimo_permutacion"] == pytest.approx(1 / 35)
    assert inf.potencia_observada(p["d_minimo_detectable"], 4, 3) == pytest.approx(0.80, abs=1e-6)
    assert inf.n_por_grupo(1.0) == 17
    assert inf.n_por_grupo(0.0) is None


def test_hotelling_en_una_variable_es_t_cuadrado():
    x = np.array([1.0, 2.0, 4.0, 3.0, 6.0, 8.0, 7.0])
    trat = np.array([False] * 4 + [True] * 3)
    t = stats.ttest_ind(x[trat], x[~trat], equal_var=True).statistic
    assert inf.hotelling_t2(x[:, None], trat) == pytest.approx(t**2)
    h = inf.hotelling_permutacion(np.array([1, 2, 3, 4, 10, 11, 12.0])[:, None], trat)
    assert h["n_asignaciones"] == 35 and h["p_perm"] == pytest.approx(1 / 35)


def test_tanda_desde_el_nombre():
    assert inf.tanda_de("Inmuno 26-07-23-CTL-1-2a") == "26-07-23"
    assert inf.tanda_de("Inmuno 01-08-23 glia limitante.lif - hipo 408 a") == "01-08-23"
    assert inf.tanda_de("ctl 2501 b") == inf.SIN_TANDA


def _curvas(perfiles: dict[str, tuple[str, float]], radios=np.arange(0, 11.0)) -> pd.DataFrame:
    filas = []
    for animal, (grupo, escala) in perfiles.items():
        for r in radios:
            filas.append({"grupo": grupo, "carpeta": animal, "radius_um": r,
                          "intersections": escala * r * np.exp(-r / 3) + 0.1 * (ord(animal[0]) % 7) * np.sin(r)})
    return pd.DataFrame(filas)


def test_modelo_de_curva_con_permutacion_de_animales():
    c = _curvas({"A": ("CTL", 3.0), "B": ("CTL", 3.2), "C": ("CTL", 2.9), "D": ("CTL", 3.1),
                 "E": ("Hypoxia", 1.5), "F": ("Hypoxia", 1.6), "G": ("Hypoxia", 1.4)})
    r = inf.modelo_curva(c, df=4)
    assert r["ajustado"], r
    assert r["wald_grupo_total"]["gl"] == r["wald_interaccion"]["gl"] + 1
    assert r["permutacion"]["n_asignaciones"] == 35
    assert 1 / 35 <= r["wald_grupo_total"]["p_perm"] <= 1


def test_modelo_de_curva_falla_con_aviso():
    c = _curvas({"A": ("CTL", 3.0), "E": ("Hypoxia", 1.5)})
    r = inf.modelo_curva(c, df=4, permutar=False)
    assert r["ajustado"] is False and "dos animales" in r["error"]


# ------------------------------------------------------------------ proyecto sintético: 4 animales CTL y 3 de hipoxia

CELULAS = {
    ("CTL", "CTL A"): {"26-07-23 ctl a1": [0, 0, 5], "01-08-23 ctl a2": [2]},
    ("CTL", "CTL B"): {"26-07-23 ctl b1": [2, 2]},
    ("CTL", "CTL C"): {"26-07-23 ctl c1": [1, 3, 9], "01-08-23 ctl c2": [3]},
    ("CTL", "CTL D"): {"01-08-23 ctl d1": [4, 4, 4]},
    ("hip", "hip E"): {"26-07-23 hip e1": [5, 5], "01-08-23 hip e2": [4, 6]},
    ("hip", "hip F"): {"26-07-23 hip f1": [6]},
    ("hip", "hip G"): {"01-08-23 hip g1": [7, 7, 7], "sin fecha g2": [6, 8]},
}
# Media de todas las células por animal (principal) y media de las medianas por preparado (sensibilidad).
MEDIA_CELULAS = {"CTL A": 7 / 4, "CTL B": 2, "CTL C": 4, "CTL D": 4, "hip E": 5, "hip F": 6, "hip G": 7}
MEDIANA_PREPARADO = {"CTL A": 1, "CTL B": 2, "CTL C": 3, "CTL D": 4, "hip E": 5, "hip F": 6, "hip G": 7}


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


def test_agregacion_principal_y_sensibilidad(cuatro_contra_tres):
    r = inf.analizar()
    json.dumps(r, allow_nan=False)  # serializable, sin NaN
    assert r["diseno"]["n"]["CTL"] == {"animales": 4, "preparados": 6, "celulas": 13}
    assert r["diseno"]["n"]["Hypoxia"] == {"animales": 3, "preparados": 5, "celulas": 10}
    m = _metrica(r, "total_branch_length_um")
    assert m["rol"] == "principal_propuesta" and m["familia_holm"] and m["agregacion"] == "media_celulas"
    assert {a["animal"]: a["valor"] for a in m["animales"]} == pytest.approx(MEDIA_CELULAS)
    s = m["sensibilidad_mediana_preparado"]
    assert {a["animal"]: a["valor"] for a in s["animales"]} == pytest.approx(MEDIANA_PREPARADO)
    assert s["welch"]["estimacion"] == pytest.approx(3.5)
    assert s["permutacion"]["p"] == pytest.approx(2 / 35)  # 1..7: datos simétricos
    ctl = [MEDIA_CELULAS[k] for k in ("CTL A", "CTL B", "CTL C", "CTL D")]
    hip = [MEDIA_CELULAS[k] for k in ("hip E", "hip F", "hip G")]
    assert m["welch"]["p"] == pytest.approx(stats.ttest_ind(hip, ctl, equal_var=False).pvalue)
    assert m["por_grupo"]["CTL"]["ee"] == pytest.approx(stats.sem(ctl))
    assert m["permutacion"]["p_minimo_posible"] == pytest.approx(1 / 35)
    assert "p_holm" in m["welch"]
    assert "p_holm" not in _metrica(r, "n_endpoints").get("welch", {})  # fuera de la familia (y sin datos aquí)
    assert any("1/35" in a for a in r["avisos"])
    assert any("Holm" in a for a in r["avisos"])


def test_metrica_sin_datos_no_rompe(cuatro_contra_tres):
    m = _metrica(inf.analizar(mixto=False, modelo_sholl=False), "nucleus_volume_um3")
    assert "error" in m and "permutacion" not in m


def test_tandas(cuatro_contra_tres):
    d = inf.analizar(mixto=False, modelo_sholl=False)["diseno"]
    assert d["tandas"]["sin_tanda"] == ["sin fecha g2"]
    g = next(a for a in d["animales"] if a["animal"] == "hip G")
    assert g["preparados_por_tanda"] == {"01-08-23": 1, inf.SIN_TANDA: 1}


def test_sholl_por_animal_y_rango(cuatro_contra_tres):
    r = inf.analizar(mixto=False)
    s = r["sholl"]
    ctl = next(x for x in s["por_grupo"] if x["grupo"] == "CTL" and x["radius_um"] == 0.0)
    esperado = [MEDIA_CELULAS[k] for k in ("CTL A", "CTL B", "CTL C", "CTL D")]  # curva = media de células
    assert ctl["media"] == pytest.approx(np.mean(esperado))
    assert (ctl["min"], ctl["max"], ctl["n_animales"]) == (pytest.approx(min(esperado)), pytest.approx(max(esperado)), 4)
    # Con 2 radios no hay spline de 4 o 3 bases: el modelo lo informa, no falla en silencio.
    assert all(mo["ajustado"] is False and mo["error"] for mo in s["modelos"])
    rmax = {a["animal"]: a["valor"] for a in _metrica(r, "sholl_radio_max_um")["animales"]}
    assert rmax["CTL A"] == pytest.approx(0.25)  # células 0, 0, 0,5, 0,5


def test_modelo_mixto_escalar_informa_su_estado(cuatro_contra_tres):
    m = _metrica(inf.analizar(modelo_sholl=False), "total_branch_length_um")["sensibilidad_mixto_tanda"]
    assert m["gl"] == 5 and m["n_animales"] == 7
    assert isinstance(m["ajustado"], bool)
    if m["ajustado"]:
        assert {"convergio", "optimizador", "advertencias", "icc_animal", "icc_preparado", "diferencia"} <= set(m)


def test_modelo_mixto_sin_animales_suficientes():
    c = pd.DataFrame({"grupo": ["CTL", "CTL", "Hypoxia", "Hypoxia"], "carpeta": ["A", "A", "B", "B"],
                      "preparado": ["a", "a2", "b", "b2"], "tanda": ["x"] * 4, "y": [1.0, 2.0, 3.0, 4.0]})
    r = inf.modelo_mixto(c, "y")
    assert r["ajustado"] is False and "dos animales" in r["error"]


def test_pca_con_hotelling_por_permutacion(cuatro_contra_tres):
    p = inf.analizar(mixto=False, modelo_sholl=False)["pca"]
    assert len(p["animales"]) == 7
    assert set(p["animales"][0]) == {"grupo", "animal", "PC1", "PC2"}
    assert set(p["hotelling"]) == {"t2", "p_perm", "n_asignaciones", "referencia_entregada"}  # sin p paramétrico
    assert p["hotelling"]["n_asignaciones"] == 35


def test_cache_por_huella(cuatro_contra_tres):
    r1 = inf.obtener()
    assert inf.ruta_cache().exists()
    assert inf.obtener() == r1  # sale de la caché
    f = cuatro_contra_tres / "data/processed/26-07-23 hip f1/skeletons/summary.csv"
    f.write_text(f.read_text().replace("6.0", "9.0"))
    r2 = inf.obtener()
    assert r2["procedencia"]["huella_entradas"] != r1["procedencia"]["huella_entradas"]
    assert {a["animal"]: a["valor"] for a in _metrica(r2, "total_branch_length_um")["animales"]}["hip F"] == 9


# ------------------------------------------------------------------ datos reales contra lo entregado

@pytest.fixture(scope="module")
def reales():
    if not (RAIZ_REAL / "data/processed").is_dir():
        pytest.skip("sin data/processed")
    mp = pytest.MonkeyPatch()
    mp.setenv("ASTROCITOS_RAIZ", str(RAIZ_REAL))
    try:
        yield inf.analizar()
    finally:
        mp.undo()


def test_datos_reales_son_4_contra_3_animales(reales):
    n = reales["diseno"]["n"]
    assert (n["CTL"]["animales"], n["Hypoxia"]["animales"]) == (4, 3)
    assert (n["CTL"]["preparados"], n["Hypoxia"]["preparados"]) == (23, 21)
    assert (n["CTL"]["celulas"], n["Hypoxia"]["celulas"]) == (714, 614)
    assert sorted(reales["diseno"]["tandas"]["sin_tanda"]) == ["ctl 2501", "ctl 2501 b"]
    for m in reales["metricas"]:
        assert m["n"]["CTL"]["animales"] == 4 and m["n"]["Hypoxia"]["animales"] == 3
        assert m["permutacion"]["p"] >= 1 / 35 - 1e-12


def test_datos_reales_reproducen_lo_entregado(reales):
    fam = {m["clave"]: m for m in reales["metricas"] if m["familia_holm"]}
    assert set(fam) == set(inf.FAMILIA_HOLM)
    for clave, m in fam.items():
        ref = m["referencia_entregada"]
        assert ref["coincide_salvo_redondeo"], (clave, ref["difieren"])
        if clave != "tortuosity_mean":
            assert ref["coincide"], (clave, ref["difieren"])
    # Única diferencia: el EE de tortuosidad (0,0049 y 0,0050) figura como 0,01 en la tabla entregada.
    assert fam["tortuosity_mean"]["referencia_entregada"]["difieren"] == ["ctl_ee", "hip_ee"]
    assert reales["familia_holm"]["referencia_entregada"]["coincide"]
    assert reales["sholl"]["referencia_entregada"]["coincide"]
    assert reales["pca"]["hotelling"]["referencia_entregada"]["coincide"]
