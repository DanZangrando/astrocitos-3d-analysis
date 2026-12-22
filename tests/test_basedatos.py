"""Base SQLite del proyecto: esquema, carga de la corrida, importación idempotente de validaciones y espejos CSV."""

import json
import sqlite3

import pandas as pd
import pytest

from astrocitos import basedatos as bd
from astrocitos import validacion as v
from conftest import escribir_salidas

DECISIONES_VIEJAS = [
    {"codigo": "V0001", "revisor": "A", "decision": "no_astrocito", "comentario": "", "fecha": "2026-12-16T07:28:27-03:00"},
    {"codigo": "V0002", "revisor": "A", "decision": "astrocito", "comentario": "dudoso, pero sí", "fecha": "2026-12-16T07:28:30-03:00"},
    {"codigo": "V0001", "revisor": "A", "decision": "astrocito", "comentario": "", "fecha": "2026-12-16T07:29:00-03:00"},
]


def leer_decisiones_como_antes(ruta) -> pd.DataFrame:
    """``validacion.leer_decisiones`` antes de la base: el CSV, vale la última de cada revisor y código."""
    d = pd.read_csv(ruta, dtype=str).fillna({"comentario": ""})
    return d.drop_duplicates(["codigo", "revisor"], keep="last").reset_index(drop=True)


def carpeta_vieja(raiz, mid="2026-12-16_n3_s1", decisiones=DECISIONES_VIEJAS):
    """Una carpeta de validación como la escribía el código anterior a la base."""
    d = raiz / mid
    d.mkdir(parents=True)
    pd.DataFrame({"codigo": ["V0001", "V0002", "V0003"], "orden": [1, 2, 3], "grupo": ["CTL", "Hypoxia", "CTL"], "carpeta": ["a", "c", "b"],
                  "preparado": ["p", "p", "q"], "label": [4, 9, 2], "centroid_y_um": [1.5, 2.25, 3.0], "centroid_x_um": [4.0, 5.0, 6.125]}
                 ).to_csv(d / "muestra.csv", index=False)
    pd.DataFrame(decisiones, columns=bd.COLUMNAS_DECISION).to_csv(d / "decisiones.csv", index=False)
    prov = {"version": "1", "muestra": mid, "creada": "2026-12-16T07:28:20-03:00", "semilla": 1, "n": 3, "N": 100, "huella_poblacion": "x",
            "por_animal": {}, "nota": "", "censo": False}
    (d / "procedencia.json").write_text(json.dumps(prov, indent=1, ensure_ascii=False))
    return d


@pytest.fixture
def pob(monkeypatch, tmp_path):
    t = pd.DataFrame({"grupo": ["CTL"] * 6 + ["Hypoxia"] * 4, "carpeta": ["a"] * 6 + ["c"] * 4, "preparado": "p", "label": range(10),
                      "centroid_y_um": 1.0, "centroid_x_um": 1.0})
    monkeypatch.setattr(v, "poblacion", lambda: t)
    monkeypatch.setattr(v, "raiz", lambda: tmp_path / "validacion")
    monkeypatch.setattr(v.parametros, "oficiales", lambda: {})
    return t


def test_esquema_versionado_y_pragmas(tmp_path):
    ruta = tmp_path / "b.sqlite"
    with bd.abrir(ruta) as con:
        assert bd.version(con) == bd.VERSION_ESQUEMA
        assert con.execute("PRAGMA foreign_keys").fetchone()[0] == 1
        assert con.execute("PRAGMA journal_mode").fetchone()[0] == "wal"
        tablas = {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type = 'table'")}
    assert {"esquema", "animales", "preparados", "corridas", "celulas", "sholl", "validaciones", "validacion_celulas",
            "decisiones", "revision_especialista"} <= tablas
    with bd.abrir(ruta) as con:  # reabrir no vuelve a migrar
        assert con.execute("SELECT COUNT(*) FROM esquema").fetchone()[0] == len(bd.MIGRACIONES)


def test_importacion_idempotente_y_trae_lo_agregado_despues(tmp_path):
    d = carpeta_vieja(tmp_path / "validacion")
    with bd.abrir(tmp_path / "b.sqlite") as con:
        r = bd.importar_validacion(con, d)
        assert r == {"validacion": d.name, "muestra": 3, "decisiones_nuevas": 3}
        assert bd.importar_validacion(con, d)["decisiones_nuevas"] == 0
        # El código viejo agrega al final del CSV (la app que sigue corriendo): la próxima importación lo trae.
        nueva = pd.DataFrame([{"codigo": "V0003", "revisor": "PRUEBA", "decision": "no_se", "comentario": "", "fecha": "2026-12-22T10:00:00-03:00"}])
        nueva.to_csv(d / "decisiones.csv", mode="a", header=False, index=False)
        assert bd.importar_validacion(con, d)["decisiones_nuevas"] == 1
        assert bd.importar_validacion(con, d)["decisiones_nuevas"] == 0
        assert con.execute("SELECT COUNT(*) FROM decisiones").fetchone()[0] == 4
        assert con.execute("SELECT n_muestra, n_poblacion FROM validaciones").fetchone() == (3, 100)
        # Las claves foráneas valen: no hay decisiones sobre códigos que no están en la muestra.
        with pytest.raises(sqlite3.IntegrityError):
            with con:
                bd.guardar_decisiones(con, d.name, pd.DataFrame([{"codigo": "V9999", "revisor": "A", "decision": "astrocito", "fecha": "x"}]))


def test_leer_decisiones_igual_que_antes(pob, tmp_path):
    d = carpeta_vieja(tmp_path / "validacion")
    antes = leer_decisiones_como_antes(d / "decisiones.csv")
    assert v.leer_decisiones(d.name).equals(antes)
    m = v.leer_muestra(d.name)
    esperada = pd.read_csv(d / "muestra.csv", dtype={"codigo": str, "carpeta": str, "preparado": str})
    pd.testing.assert_frame_equal(m, esperada)


def test_decidir_queda_en_la_base_y_en_el_espejo(pob, tmp_path):
    d = carpeta_vieja(tmp_path / "validacion")
    v.decidir(d.name, "V0002", "B", "no_astrocito", "  no tiene prolongaciones ")
    with bd.abrir(tmp_path / "astrocitos.sqlite") as con:
        fila = con.execute("SELECT revisor, decision, comentario FROM decisiones WHERE codigo = 'V0002' AND revisor = 'B'").fetchone()
        historial = bd.leer_decisiones(con, d.name)
    assert fila == ("B", "no_astrocito", "no tiene prolongaciones")
    espejo = pd.read_csv(d / "decisiones.csv", dtype=str, keep_default_na=False)
    assert espejo.equals(historial) and len(espejo) == 4
    assert espejo.iloc[:3].to_dict("records") == DECISIONES_VIEJAS  # el espejo conserva el historial viejo, en orden
    assert v.leer_decisiones(d.name).equals(leer_decisiones_como_antes(d / "decisiones.csv"))
    assert v.siguiente(d.name, "B") == {"codigo": "V0001", "hechas": 1, "total": 3}


def test_reescribir_el_espejo_no_pierde_lo_agregado_por_fuera(pob, tmp_path):
    d = carpeta_vieja(tmp_path / "validacion")
    v.leer_decisiones(d.name)  # la base ya incorporó el CSV
    pd.DataFrame([{"codigo": "V0003", "revisor": "A", "decision": "no_se", "comentario": "", "fecha": "2026-12-22T09:00:00-03:00"}]).to_csv(
        d / "decisiones.csv", mode="a", header=False, index=False)
    v.decidir(d.name, "V0002", "A", "no_astrocito")
    espejo = pd.read_csv(d / "decisiones.csv", dtype=str)
    assert len(espejo) == 5 and ((espejo.codigo == "V0003") & (espejo.decision == "no_se")).any()


def test_muestra_nueva_va_a_la_base_y_a_los_espejos(pob, tmp_path):
    prov = v.crear_muestra(4, 3)
    mid = prov["muestra"]
    with bd.abrir(tmp_path / "astrocitos.sqlite") as con:
        assert con.execute("SELECT COUNT(*) FROM validacion_celulas WHERE validacion = ?", (mid,)).fetchone()[0] == 4
    assert json.loads((v.carpeta(mid) / "procedencia.json").read_text()) == prov
    assert len(pd.read_csv(v.carpeta(mid) / "muestra.csv")) == 4
    assert pd.read_csv(v.carpeta(mid) / "decisiones.csv").empty
    assert v.listar()[0]["revisadas"] == 0


def test_cargar_corrida_idempotente_con_ids_estables(proyecto):
    for stem in ("ctl a1", "ctl a2", "ctl b1", "hip c1"):
        escribir_salidas(proyecto, stem, [{"label": 1, "total_branch_length_um": 10.0, "n_branches": 3}, {"label": 2, "total_branch_length_um": 20.0, "n_branches": 5}],
                         sholl=[{"label": 1, "radius_um": r, "intersections": i} for r, i in ((0.0, 1), (0.5, 2), (1.0, 0))])
    ruta = proyecto / "data/astrocitos.sqlite"
    r = bd.actualizar(ruta)
    assert r["conteos"]["animales"] == 3 and r["conteos"]["preparados"] == 4 and r["conteos"]["celulas"] == 8
    assert r["conteos"]["sholl"] == 12 and r["conteos"]["corridas"] == 1
    with bd.abrir(ruta) as con:
        ids = dict(con.execute("SELECT preparado || '#' || label, id FROM celulas"))
        assert con.execute("SELECT grupo FROM animales WHERE id = 'hip C'").fetchone()[0] == "Hypoxia"
    r2 = bd.actualizar(ruta)
    assert r2["conteos"] == r["conteos"]
    # Una célula desaparece de la corrida: queda con vigente = 0 y las demás conservan su id.
    escribir_salidas(proyecto, "hip c1", [{"label": 1, "total_branch_length_um": 11.0, "n_branches": 3}])
    r3 = bd.actualizar(ruta)
    assert r3["conteos"]["celulas"] == 8 and r3["conteos"]["celulas_vigentes"] == 7 and r3["conteos"]["corridas"] == 2
    with bd.abrir(ruta) as con:
        assert dict(con.execute("SELECT preparado || '#' || label, id FROM celulas")) == ids
        assert con.execute("SELECT total_branch_length_um FROM celulas WHERE preparado = 'hip c1' AND label = 1").fetchone()[0] == 11.0


def test_el_espejo_solo_crece_aunque_otro_proceso_agregue_en_medio(pob, tmp_path, monkeypatch):
    """Una fila que otro proceso agrega entre la importación y la escritura del espejo no se pierde."""
    d = carpeta_vieja(tmp_path / "validacion")
    v.leer_decisiones(d.name)
    original = bd.importar_validacion

    def importar_y_otro_proceso_agrega(con, carpeta):
        salida = original(con, carpeta)
        with open(carpeta / "decisiones.csv", "a") as f:
            f.write("V0003,OTRO,astrocito,,2026-12-22T10:00:00-03:00\n")
        return salida

    monkeypatch.setattr(bd, "importar_validacion", importar_y_otro_proceso_agrega)
    v.decidir(d.name, "V0002", "B", "astrocito")
    monkeypatch.setattr(bd, "importar_validacion", original)
    csv = (d / "decisiones.csv").read_text()
    assert "V0003,OTRO" in csv and ",B,astrocito" in csv
    assert {"OTRO", "B"} <= set(v.leer_decisiones(d.name).revisor)
