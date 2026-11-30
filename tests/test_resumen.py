"""Resúmenes descriptivos por nivel, con resultados calculados a mano."""

import math

import numpy as np
import pandas as pd
import pytest

from astrocitos import imagenes, resumen
from conftest import escribir_salidas


@pytest.fixture
def datos(proyecto):
    # CTL A: a1 con 3 células (1, 2, 9) y a2 con 1 célula (4). CTL B: b1 con 2 (10, 20). hip C: c1 con 1 (7) y una sin valor.
    escribir_salidas(proyecto, "ctl a1", [{"label": 1, "total_branch_length_um": 1.0}, {"label": 2, "total_branch_length_um": 2.0}, {"label": 3, "total_branch_length_um": 9.0}],
                     sholl=[{"label": 1, "radius_um": r, "intersections": n} for r, n in ((0.0, 2), (0.5, 4))]
                     + [{"label": 2, "radius_um": r, "intersections": n} for r, n in ((0.0, 0), (0.5, 2))],
                     nucleos=[{"label": 1, "nucleus_volume_um3": 100.0, "is_astrocyte_candidate": True},
                              {"label": 2, "nucleus_volume_um3": 200.0, "is_astrocyte_candidate": False},
                              {"label": 5, "nucleus_volume_um3": 999.0, "is_astrocyte_candidate": True}])
    escribir_salidas(proyecto, "ctl a2", [{"label": 1, "total_branch_length_um": 4.0}],
                     sholl=[{"label": 1, "radius_um": r, "intersections": n} for r, n in ((0.0, 6), (0.5, 6))])
    escribir_salidas(proyecto, "ctl b1", [{"label": 1, "total_branch_length_um": 10.0}, {"label": 2, "total_branch_length_um": 20.0}])
    escribir_salidas(proyecto, "hip c1", [{"label": 1, "total_branch_length_um": 7.0}, {"label": 2, "total_branch_length_um": float("nan")}])
    return imagenes.listar_preparados()


def test_carpeta_es_la_carpeta_de_data_raw(datos):
    assert {(p.stem, p.grupo, p.carpeta) for p in datos} == {
        ("ctl a1", "CTL", "CTL A"), ("ctl a2", "CTL", "CTL A"), ("ctl b1", "CTL", "CTL B"), ("hip c1", "Hypoxia", "hip C")}


def test_tabla_celulas_une_solo_candidatos(datos):
    c = resumen.tabla_celulas(datos)
    assert len(c) == 8
    a1 = c[c.preparado == "ctl a1"].set_index("label")
    assert a1.loc[1, "nucleus_volume_um3"] == 100.0
    assert math.isnan(a1.loc[2, "nucleus_volume_um3"])  # no era candidato
    assert 5 not in a1.index  # candidato sin esqueleto: no agrega filas


def test_tres_niveles_con_mediana_y_media_de_medianas(datos):
    r = resumen.resumen_metrica(resumen.tabla_celulas(datos), "total_branch_length_um")
    prep = {p["preparado"]: (p["valor"], p["n_celulas"]) for p in r["preparados"]}
    assert prep == {"ctl a1": (2.0, 3), "ctl a2": (4.0, 1), "ctl b1": (15.0, 2), "hip c1": (7.0, 1)}
    carp = {c["carpeta"]: (c["valor"], c["n_preparados"], c["n_celulas"]) for c in r["carpetas"]}
    # CTL A: media de las medianas (2 y 4), no media de las 4 células (4).
    assert carp == {"CTL A": (3.0, 2, 4), "CTL B": (15.0, 1, 2), "hip C": (7.0, 1, 1)}
    assert r["n"] == {"CTL": {"celulas": 6, "preparados": 3, "carpetas": 2}, "Hypoxia": {"celulas": 1, "preparados": 1, "carpetas": 1}}
    assert set(r) == {"metrica", "n", "celulas", "preparados", "carpetas"}  # sin p-valores ni estadísticos


def test_metrica_ausente_da_niveles_vacios(datos):
    r = resumen.resumen_metrica(resumen.tabla_celulas(datos), "auc")
    assert r["celulas"] == [] and r["preparados"] == [] and r["carpetas"] == []
    assert r["n"]["CTL"] == {"celulas": 0, "preparados": 0, "carpetas": 0}


def test_metrica_desconocida(datos):
    with pytest.raises(KeyError):
        resumen.resumen_metrica(resumen.tabla_celulas(datos), "p_valor")


def test_tablas_por_nivel(datos):
    c = resumen.tabla_celulas(datos)
    prep = resumen.por_preparado(c)
    assert prep.set_index("preparado").loc["hip c1", "n_total_branch_length_um"] == 1
    carp = resumen.por_carpeta(prep)
    assert carp.set_index("carpeta").loc["CTL A", "total_branch_length_um"] == 3.0


def test_curvas_de_sholl_por_preparado_y_carpeta(datos):
    niveles = resumen.sholl_por_nivel(resumen.curvas_sholl(datos))
    prep = niveles["preparados"].set_index(["preparado", "radius_um"])
    assert prep.loc[("ctl a1", 0.5), "intersections"] == 3.0  # (4 + 2) / 2
    assert prep.loc[("ctl a1", 0.5), "n_celulas"] == 2
    carp = niveles["carpetas"].set_index(["carpeta", "radius_um"])
    assert carp.loc[("CTL A", 0.5), "intersections"] == 4.5  # (3 + 6) / 2: cada preparado pesa lo mismo
    assert carp.loc[("CTL A", 0.0), "n_preparados"] == 2


def test_conteo(datos):
    assert resumen.conteo_por_grupo(resumen.tabla_celulas(datos)) == {
        "CTL": {"carpetas": 2, "preparados": 3, "celulas": 6}, "Hypoxia": {"carpetas": 1, "preparados": 1, "celulas": 2}}
