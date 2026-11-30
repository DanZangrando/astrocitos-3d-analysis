"""Análisis a nivel célula sin pseudorreplicar: piezas con respuesta conocida, proyecto sintético y datos reales."""

import json
import math

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from astrocitos import celulas as cel
from astrocitos import inferencia as inf
from conftest import RAIZ_REAL
from test_inferencia import cuatro_contra_tres  # noqa: F401 (fixture)

V = np.arange(1.0, 102.0)  # 101 valores: el decil q vale 1 + 100·q


def _animales_desplazados():
    ctl = [("CTL", f"C{i}", V + i) for i in range(4)]
    hip = [("Hypoxia", f"H{j}", 2 * V + j) for j in range(3)]
    return ctl + hip


def test_funcion_desplazamiento_resultado_exacto():
    r = cel.funcion_desplazamiento(_animales_desplazados())
    for fila in r["deciles"]:
        q = fila["decil"]
        # CTL: media de (1 + 100q + i), i = 0..3 → 1 + 100q + 1,5; hipoxia: 2(1 + 100q) + 1.
        assert fila["ctl"] == pytest.approx(1 + 100 * q + 1.5)
        assert fila["hip"] == pytest.approx(2 * (1 + 100 * q) + 1)
        assert fila["diferencia"] == pytest.approx(0.5 + 100 * q)
    g = r["test_global"]
    assert g["n_asignaciones"] == 35 and g["p_perm"] == pytest.approx(1 / 35)


def test_morfotipos_con_corte_global_ciego():
    animales = [("CTL", f"C{i}", np.array([1.0, 2, 3, 4]) + i) for i in range(4)] + \
               [("Hypoxia", f"H{j}", np.array([5.0, 6, 7, 8]) + j) for j in range(3)]
    r = cel.morfotipos(animales, percentil=0.75)
    todas = np.concatenate([v for *_, v in animales])
    corte = np.quantile(todas, 0.75)
    assert r["corte"]["valor"] == pytest.approx(corte)
    esperado = [np.mean(v > corte) for *_, v in animales]
    assert [a["proporcion_grandes"] for a in r["animales"]] == pytest.approx(esperado)
    assert r["diferencia"]["estimacion"] == pytest.approx(np.mean(esperado[4:]) - np.mean(esperado[:4]))
    assert r["permutacion"]["n_asignaciones"] == 35


def test_bootstrap_jerarquico_reproducible_y_acotado():
    animales = [("CTL", f"C{i}", np.full(10, float(i))) for i in range(4)] + \
               [("Hypoxia", f"H{j}", np.full(10, 10.0 + j)) for j in range(3)]
    r1 = cel.bootstrap_jerarquico(animales, n_boot=500, semilla=1)
    r2 = cel.bootstrap_jerarquico(animales, n_boot=500, semilla=1)
    assert r1 == r2
    assert r1["estimacion"] == pytest.approx(11 - 1.5)
    # Con células constantes, cada remuestra es media de 3 de {10, 11, 12} menos media de 4 de {0..3}.
    assert 10 - 3 <= r1["ic95_bootstrap"][0] <= r1["ic95_bootstrap"][1] <= 12 - 0
    assert r1["remuestras_de_animales_distintas"] == {"CTL": 35, "Hypoxia": 10}


def test_tabla_de_diseno_contra_la_t():
    # Sólo varianza entre animales (1) y efecto 1: la potencia es la de d = 1 con n por grupo, sin importar las células.
    r = cel.componentes_y_diseno(1.0, 0.0, 0.0, 1.0, animales=[4, 10], celulas=[25, 200])
    pot = {(x["animales_por_grupo"], x["celulas_por_animal"]): x["potencia"] for x in r["tabla"]}
    assert pot[(4, 25)] == pytest.approx(inf.potencia_observada(1.0, 4, 4)) == pytest.approx(pot[(4, 200)])
    assert pot[(10, 25)] > pot[(4, 25)]
    # Sólo varianza entre células: más células sí ayudan.
    r = cel.componentes_y_diseno(0.0, 0.0, 100.0, 1.0, animales=[4], celulas=[25, 200])
    assert r["tabla"][1]["potencia"] > r["tabla"][0]["potencia"]


def test_control_negativo_cuenta_pares_del_mismo_grupo():
    rng = np.random.default_rng(0)
    animales = [("CTL", f"C{i}", rng.normal(10 * i, 1, 50)) for i in range(4)] + \
               [("Hypoxia", f"H{j}", rng.normal(10 * j, 1, 50)) for j in range(3)]
    r = cel.control_negativo(animales)
    assert r["n_pares"] == 6 + 3
    assert all(p["animal_1"][0] == p["animal_2"][0] for p in r["pares"])  # nunca mezcla grupos
    assert r["significativos_mann_whitney"] == 9  # medias separadas por 10 DE: todos "significativos"


def test_relacion_dentro_del_animal():
    rng = np.random.default_rng(1)
    filas = []
    for k, (g, a) in enumerate([("CTL", "A"), ("CTL", "B"), ("CTL", "C"), ("CTL", "D"), ("Hypoxia", "E"), ("Hypoxia", "F"), ("Hypoxia", "G")]):
        x = rng.normal(0, 1, 60)
        for xi, e in zip(x, rng.normal(0, 0.01, 60)):
            filas.append({"grupo": g, "carpeta": a, "x": xi, "y": 2 * xi + 0.0 * k + e})
    r = cel.relacion_dentro_del_animal(pd.DataFrame(filas), "x", "y")
    assert r["media_entre_animales"]["estimacion"] == pytest.approx(1.0, abs=0.02)
    assert r["media_entre_animales"]["gl"] == 6 and r["media_entre_animales"]["animales_con_pendiente_positiva"] == 7
    assert r["diferencia_entre_grupos"]["permutacion"]["n_asignaciones"] == 35


def test_sintetico_serializable_y_cache(cuatro_contra_tres):  # noqa: F811
    r = cel.obtener()
    json.dumps(r, allow_nan=False)
    assert r["p_minimo_entre_grupos"] == pytest.approx(1 / 35)
    assert "1/35" in r["respuesta"]
    assert cel.ruta_cache().exists() and cel.obtener() == r


@pytest.fixture(scope="module")
def reales():
    if not (RAIZ_REAL / "data/processed").is_dir():
        pytest.skip("sin data/processed")
    mp = pytest.MonkeyPatch()
    mp.setenv("ASTROCITOS_RAIZ", str(RAIZ_REAL))
    try:
        yield cel.analizar(n_boot=500)
    finally:
        mp.undo()


def test_reales_control_negativo_y_bootstrap(reales):
    m = {x["clave"]: x for x in reales["metricas"]}
    lon = m["total_branch_length_um"]
    assert lon["n_animales"] == {"CTL": 4, "Hypoxia": 3} and lon["n_celulas"] == 1328
    assert lon["control_negativo"]["significativos_mann_whitney"] >= 7  # de 9 pares del mismo tratamiento
    assert lon["bootstrap_jerarquico"]["ancho_relativo"] < 1  # más angosto que Welch: optimista con 3-4 animales
    assert lon["funcion_desplazamiento"]["test_global"]["p_perm"] >= 1 / 35 - 1e-12
    tab = lon["diseno_proximo"]["d_1"]["tabla"]
    pot = {(x["animales_por_grupo"], x["celulas_por_animal"]): x["potencia"] for x in tab}
    assert pot[(4, 200)] - pot[(4, 25)] < pot[(10, 25)] - pot[(4, 25)]  # más animales ayudan más que más células
