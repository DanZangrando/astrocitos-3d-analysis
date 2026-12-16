"""Validación manual: muestra estratificada y reproducible, decisiones y estimadores con valores publicados."""

import pandas as pd
import pytest

from astrocitos import validacion as v


@pytest.fixture
def pob(monkeypatch, tmp_path):
    t = pd.DataFrame({"grupo": ["CTL"] * 60 + ["Hypoxia"] * 40, "carpeta": ["a"] * 45 + ["b"] * 15 + ["c"] * 40,
                      "preparado": "p", "label": range(100), "centroid_y_um": 1.0, "centroid_x_um": 1.0})
    monkeypatch.setattr(v, "poblacion", lambda: t)
    monkeypatch.setattr(v, "raiz", lambda: tmp_path / "validacion")
    monkeypatch.setattr(v.parametros, "oficiales", lambda: {})
    return t


def test_asignacion_proporcional_suma_n():
    a = v.asignacion_proporcional(pd.Series({"a": 45, "b": 15, "c": 40}), 21)
    # Ideales 9,45 / 3,15 / 8,4: pisos 9, 3, 8 y el punto que falta va al resto mayor (a).
    assert a.to_dict() == {"a": 10, "b": 3, "c": 8}


def test_muestra_estratificada_reproducible_y_ciega(pob):
    p1 = v.crear_muestra(20, 7)
    m1 = v.leer_muestra(p1["muestra"])
    assert len(m1) == 20 and m1.codigo.is_unique and m1.label.is_unique
    assert m1.carpeta.value_counts().to_dict() == {"a": 9, "c": 8, "b": 3}
    with pytest.raises(FileExistsError):
        v.crear_muestra(20, 7)
    # Misma semilla, misma muestra.
    import shutil
    shutil.rmtree(v.carpeta(p1["muestra"]))
    assert v.leer_muestra(v.crear_muestra(20, 7)["muestra"]).equals(m1)
    assert not v.leer_muestra(v.crear_muestra(20, 8)["muestra"]).label.equals(m1.label)


def test_decisiones_ultima_vale_y_siguiente(pob):
    mid = v.crear_muestra(5, 1)["muestra"]
    c = v.leer_muestra(mid).codigo.tolist()
    v.decidir(mid, c[0], "A", "no_astrocito")
    v.decidir(mid, c[0], "A", "astrocito")
    d = v.leer_decisiones(mid)
    assert len(d) == 1 and d.decision.iloc[0] == "astrocito"
    assert v.siguiente(mid, "A") == {"codigo": c[1], "hechas": 1, "total": 5}
    with pytest.raises(ValueError):
        v.decidir(mid, c[1], "A", "quizas")
    with pytest.raises(KeyError):
        v.decidir(mid, "V9999", "A", "astrocito")


def test_clopper_pearson_valores_conocidos():
    lo, hi = v.clopper_pearson(9, 10)
    assert lo == pytest.approx(0.5550, abs=1e-4) and hi == pytest.approx(0.9975, abs=1e-4)
    assert v.clopper_pearson(10, 10)[1] == 1.0 and v.clopper_pearson(0, 10)[0] == 0.0


def test_newcombe_ejemplo_publicado():
    # Newcombe (1998), Stat Med 17:873, tabla II, ejemplo (a): 56/70 contra 48/80, IC 0,0524 a 0,3339.
    d, lo, hi = v.newcombe(56, 70, 48, 80)
    assert d == pytest.approx(0.2) and lo == pytest.approx(0.0524, abs=1e-4) and hi == pytest.approx(0.3339, abs=1e-4)


def test_kappa_y_decision_final():
    a = pd.Series(["astrocito", "astrocito", "no_astrocito", "astrocito"])
    assert v.kappa(a, a) == 1.0
    dec = pd.DataFrame({"codigo": ["V1", "V1", "V2", "V2"], "revisor": ["A", "B", "A", "B"], "decision": ["astrocito", "astrocito", "astrocito", "no_astrocito"]})
    assert v.decision_final(dec).to_dict() == {"V1": "astrocito", "V2": "no_se"}


def test_tamano_muestra():
    assert v.tamano_muestra(1328, 0.9, 0.03) == 299
    assert v.tamano_muestra(10, 0.9, 0.01) == 10
