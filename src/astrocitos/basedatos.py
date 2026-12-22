"""La base del proyecto: ``data/astrocitos.sqlite``, con la biblioteca estándar ``sqlite3`` (sin ORM).

Qué guarda y qué no
-------------------
Las imágenes y las máscaras siguen siendo archivos TIFF; la base guarda la tabla de lo que hay y los números:

- **Derivado** (se rehace con ``actualizar``, desde ``data/raw`` y ``data/processed``): ``animales``, ``preparados``,
  ``corridas``, ``celulas`` y ``sholl``. Las células conservan su ``id`` entero entre recargas (clave única
  ``(preparado, label)``); las que dejan de estar en la corrida quedan con ``vigente = 0`` en lugar de borrarse, para no
  romper las muestras de validación que las nombran.
- **Fuente de verdad** (lo que hizo una persona y no se puede recalcular): ``validaciones``, ``validacion_celulas``,
  ``decisiones`` y ``revision_especialista``.

Las carpetas ``data/validacion/<id>/`` siguen existiendo: ``muestra.csv``, ``decisiones.csv`` y ``procedencia.json`` son la
exportación espejo de la base (diffs legibles en git). Si un espejo cambia por fuera de la base (otra copia de la app, un
``git pull``, una edición a mano), en la próxima lectura se incorpora: las decisiones se suman sin duplicar (clave
``(validación, código, revisor, fecha, decisión)``), nunca se borran; las filas de la muestra se reemplazan por código.

Esquema versionado: la tabla ``esquema`` dice qué migraciones se aplicaron. Cada migración es idempotente.

Uso: ``python -m astrocitos.basedatos actualizar``.
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import json
import os
import sqlite3
import sys
from collections.abc import Iterator
from datetime import datetime
from pathlib import Path

import pandas as pd

from . import __version__, corrida, imagenes, inferencia, parametros, rutas

DECISIONES = ("astrocito", "no_astrocito", "no_se")
COLUMNAS_DECISION = ["codigo", "revisor", "decision", "comentario", "fecha"]
COLUMNAS_MUESTRA = ["codigo", "orden", "grupo", "carpeta", "preparado", "label", "centroid_y_um", "centroid_x_um"]

# Columnas por célula que hoy producen ``inferencia.tablas()`` / ``resumen.tabla_celulas`` (mismos nombres, para que una
# consulta se pueda unir con el resto del código). Las longitudes, áreas y volúmenes llevan la unidad en el nombre.
COLUMNAS_CELULA: dict[str, str] = {
    "centroid_y_um": "REAL", "centroid_x_um": "REAL",
    "skeleton_length_um": "REAL", "skeleton_pixels": "INTEGER", "nuclear_area_um2": "REAL", "territory_area_um2": "REAL",
    "gfap_threshold": "REAL", "n_branches": "INTEGER", "total_branch_length_um": "REAL", "n_endpoints": "INTEGER",
    "n_junctions": "INTEGER", "mean_branch_length_um": "REAL", "tortuosity_mean": "REAL", "tortuosity_max": "REAL",
    "tortuosity_std": "REAL", "ramification_index": "REAL", "termination_index": "REAL", "branch_length_median_um": "REAL",
    "branch_length_p25_um": "REAL", "branch_length_p75_um": "REAL", "branch_length_std_um": "REAL", "branch_length_cv": "REAL",
    "n_connected_components": "INTEGER", "critical_radius_um": "REAL", "peak_intersections": "REAL", "auc": "REAL",
    "nucleus_volume_um3": "REAL", "nucleus_sphericity": "REAL", "shell_gfap_mean": "REAL", "dist_to_border_um": "REAL",
    "is_near_border": "INTEGER", "is_astrocyte_candidate": "INTEGER", "sholl_radio_max_um": "REAL",
}


def _tabla_decisiones(nombre: str) -> str:
    return f"""
CREATE TABLE IF NOT EXISTS {nombre} (
    id          INTEGER PRIMARY KEY AUTOINCREMENT,  -- orden de llegada: vale la última por (validación, código, revisor)
    validacion  TEXT NOT NULL,
    codigo      TEXT NOT NULL,
    revisor     TEXT NOT NULL,
    decision    TEXT NOT NULL CHECK (decision IN ('astrocito', 'no_astrocito', 'no_se')),
    comentario  TEXT NOT NULL DEFAULT '',
    fecha       TEXT NOT NULL DEFAULT '',
    FOREIGN KEY (validacion, codigo) REFERENCES validacion_celulas (validacion, codigo),
    UNIQUE (validacion, codigo, revisor, fecha, decision)
);
CREATE INDEX IF NOT EXISTS {nombre}_por_codigo ON {nombre} (validacion, codigo, revisor);
"""


ESQUEMA_V1 = f"""
CREATE TABLE IF NOT EXISTS animales (
    id     TEXT PRIMARY KEY,                           -- la carpeta data/raw/<grupo>/<id>
    grupo  TEXT NOT NULL CHECK (grupo IN ('CTL', 'Hypoxia'))
);
CREATE TABLE IF NOT EXISTS preparados (
    stem     TEXT PRIMARY KEY,                         -- nombre del archivo crudo sin extensión
    animal   TEXT NOT NULL REFERENCES animales (id),
    imagen   TEXT NOT NULL,                            -- ruta de la imagen cruda, relativa a la raíz del repo
    salidas  TEXT NOT NULL,                            -- carpeta de la corrida oficial, relativa a la raíz
    tanda    TEXT,
    vigente  INTEGER NOT NULL DEFAULT 1                -- 0 si el archivo ya no está en data/raw
);
CREATE TABLE IF NOT EXISTS corridas (
    id               INTEGER PRIMARY KEY AUTOINCREMENT,
    huella_entradas  TEXT NOT NULL UNIQUE,             -- inferencia.huella(): preparados y tablas de entrada
    parametros_json  TEXT NOT NULL,                    -- config/parametros.json en el momento de cargar
    fecha            TEXT NOT NULL,                    -- primera carga con esa huella
    commit_codigo    TEXT,
    version_codigo   TEXT,
    n_celulas        INTEGER
);
CREATE TABLE IF NOT EXISTS celulas (
    id         INTEGER PRIMARY KEY AUTOINCREMENT,      -- estable entre recargas
    preparado  TEXT NOT NULL REFERENCES preparados (stem),
    label      INTEGER NOT NULL,                       -- etiqueta en 04_final_astrocytes_mask.tif
    corrida    INTEGER REFERENCES corridas (id),       -- última corrida en la que apareció
    vigente    INTEGER NOT NULL DEFAULT 1,             -- 0 si ya no está en la corrida oficial
    {", ".join(f"{c} {t}" for c, t in COLUMNAS_CELULA.items())},
    UNIQUE (preparado, label)
);
CREATE TABLE IF NOT EXISTS sholl (
    celula          INTEGER NOT NULL REFERENCES celulas (id) ON DELETE CASCADE,
    radio_um        REAL NOT NULL,
    intersecciones  REAL NOT NULL,
    PRIMARY KEY (celula, radio_um)
) WITHOUT ROWID;
CREATE TABLE IF NOT EXISTS validaciones (
    id                TEXT PRIMARY KEY,                -- la carpeta data/validacion/<id>
    n_muestra         INTEGER NOT NULL,                -- n de procedencia.json: células sorteadas
    n_poblacion       INTEGER NOT NULL,                -- N: astrocitos finales al sortear (SQLite no distingue n de N)
    semilla           INTEGER,
    censo             INTEGER NOT NULL DEFAULT 0,
    huella_poblacion  TEXT,
    creada            TEXT,
    nota              TEXT NOT NULL DEFAULT '',
    procedencia_json  TEXT NOT NULL
);
CREATE TABLE IF NOT EXISTS validacion_celulas (
    validacion     TEXT NOT NULL REFERENCES validaciones (id),
    codigo         TEXT NOT NULL,                      -- código ciego V0001…
    orden          INTEGER NOT NULL,                   -- orden al azar en que se revisa
    celula         INTEGER REFERENCES celulas (id),    -- NULL si la célula ya no está en la base
    -- Copia de la muestra tal como se sorteó: sigue legible aunque se rehaga la corrida.
    grupo          TEXT NOT NULL,
    carpeta        TEXT NOT NULL,
    preparado      TEXT NOT NULL,
    label          INTEGER NOT NULL,
    centroid_y_um  REAL,
    centroid_x_um  REAL,
    PRIMARY KEY (validacion, codigo)
);
CREATE INDEX IF NOT EXISTS validacion_celulas_por_celula ON validacion_celulas (preparado, label);
{_tabla_decisiones("decisiones")}
{_tabla_decisiones("revision_especialista")}
CREATE TABLE IF NOT EXISTS espejos (
    ruta    TEXT PRIMARY KEY,                          -- archivo espejo, relativo a data/
    sha256  TEXT NOT NULL                              -- contenido que la base ya incorporó o escribió
);
CREATE VIEW IF NOT EXISTS decisiones_vigentes AS
    SELECT d.* FROM decisiones d
    WHERE d.id = (SELECT MAX(id) FROM decisiones x WHERE x.validacion = d.validacion AND x.codigo = d.codigo AND x.revisor = d.revisor);
CREATE VIEW IF NOT EXISTS revision_especialista_vigente AS
    SELECT d.* FROM revision_especialista d
    WHERE d.id = (SELECT MAX(id) FROM revision_especialista x WHERE x.validacion = d.validacion AND x.codigo = d.codigo AND x.revisor = d.revisor);
"""

MIGRACIONES: list[tuple[int, str]] = [(1, ESQUEMA_V1)]
VERSION_ESQUEMA = MIGRACIONES[-1][0]


def ruta() -> Path:
    return rutas.raiz() / "data" / "astrocitos.sqlite"


def _ahora() -> str:
    return datetime.now().astimezone().isoformat(timespec="seconds")


def conectar(destino: Path | None = None) -> sqlite3.Connection:
    """Abre (y crea o migra si hace falta) la base. Claves foráneas activas y diario WAL."""
    destino = Path(destino or ruta())
    destino.parent.mkdir(parents=True, exist_ok=True)
    con = sqlite3.connect(destino, timeout=30)
    con.execute("PRAGMA foreign_keys = ON")
    con.execute("PRAGMA journal_mode = WAL")
    con.execute("PRAGMA busy_timeout = 30000")
    _migrar(con)
    return con


@contextlib.contextmanager
def abrir(destino: Path | None = None) -> Iterator[sqlite3.Connection]:
    con = conectar(destino)
    try:
        yield con
    finally:
        con.close()


def version(con: sqlite3.Connection) -> int:
    return int(con.execute("SELECT COALESCE(MAX(version), 0) FROM esquema").fetchone()[0])


def _migrar(con: sqlite3.Connection) -> None:
    con.execute("CREATE TABLE IF NOT EXISTS esquema (version INTEGER PRIMARY KEY, aplicada TEXT NOT NULL)")
    con.commit()
    actual = version(con)
    for v, sql in MIGRACIONES:
        if v > actual:
            # executescript confirma lo pendiente; el BEGIN/COMMIT hace la migración atómica. Todo es IF NOT EXISTS / OR IGNORE:
            # si dos procesos migran a la vez, el segundo no hace nada.
            con.executescript(f"BEGIN;\n{sql}\nINSERT OR IGNORE INTO esquema VALUES ({v}, '{_ahora()}');\nCOMMIT;")


# ----------------------------------------------------------------------------------------------------------------
# Derivado: animales, preparados, corrida, células y Sholl
# ----------------------------------------------------------------------------------------------------------------

def _valor(v):
    if v is None or (isinstance(v, float) and v != v) or v is pd.NA or v is pd.NaT:
        return None
    if hasattr(v, "item"):  # escalares de numpy
        v = v.item()
    if isinstance(v, float) and v != v:
        return None
    return v


def cargar_corrida(con: sqlite3.Connection, preparados: list[imagenes.Preparado] | None = None, forzar: bool = False) -> dict:
    """(Re)carga animales, preparados, la corrida, las células y sus curvas de Sholl desde la corrida oficial.

    Si la huella de las entradas es la de la última corrida cargada, no toca nada (el archivo de la base no cambia y git
    no ve una diferencia), salvo con ``forzar``.
    """
    preparados = list(imagenes.listar_preparados() if preparados is None else preparados)
    huella = inferencia.huella(preparados)
    # La corrida cargada es la de las células vigentes.
    ultima = con.execute("SELECT r.id, r.huella_entradas FROM corridas r WHERE r.id = (SELECT MAX(corrida) FROM celulas WHERE vigente = 1)").fetchone()
    if ultima and ultima[1] == huella and not forzar:
        return {"corrida": ultima[0], "huella": huella, "sin_cambios": True}
    celulas, curvas = inferencia.tablas(preparados)
    raiz = rutas.raiz()
    with con:
        con.executemany("INSERT INTO animales (id, grupo) VALUES (?, ?) ON CONFLICT (id) DO UPDATE SET grupo = excluded.grupo",
                        sorted({(p.carpeta, p.grupo) for p in preparados}))
        con.execute("UPDATE preparados SET vigente = 0")
        con.executemany(
            "INSERT INTO preparados (stem, animal, imagen, salidas, tanda, vigente) VALUES (?, ?, ?, ?, ?, 1) "
            "ON CONFLICT (stem) DO UPDATE SET animal = excluded.animal, imagen = excluded.imagen, salidas = excluded.salidas, "
            "tanda = excluded.tanda, vigente = 1",
            [(p.stem, p.carpeta, p.ruta.relative_to(raiz).as_posix(), corrida.carpeta_oficial(p.stem).relative_to(raiz).as_posix(),
              inferencia.tanda_de(p.stem)) for p in preparados])
        con.execute(
            "INSERT INTO corridas (huella_entradas, parametros_json, fecha, commit_codigo, version_codigo, n_celulas) "
            "VALUES (?, ?, ?, ?, ?, ?) ON CONFLICT (huella_entradas) DO UPDATE SET parametros_json = excluded.parametros_json, "
            "fecha = excluded.fecha, commit_codigo = excluded.commit_codigo, version_codigo = excluded.version_codigo, "
            "n_celulas = excluded.n_celulas",  # al recargar (--forzar) queda registrado el código con que se cargó
            (huella, json.dumps(parametros.oficiales(), ensure_ascii=False, sort_keys=True), _ahora(), corrida._commit(), __version__, len(celulas)))
        id_corrida = con.execute("SELECT id FROM corridas WHERE huella_entradas = ?", (huella,)).fetchone()[0]

        cols = list(COLUMNAS_CELULA)
        presentes = [c for c in cols if c in celulas.columns]
        filas = []
        for r in celulas.itertuples(index=False):
            d = r._asdict()
            filas.append([d["preparado"], int(d["label"]), id_corrida] + [_valor(d[c]) for c in presentes])
        con.execute("UPDATE celulas SET vigente = 0")
        nombres = ", ".join(["preparado", "label", "corrida", "vigente"] + presentes)
        marcas = ", ".join(["?", "?", "?", "1"] + ["?"] * len(presentes))
        actualizar_cols = ", ".join(["corrida = excluded.corrida", "vigente = 1"] + [f"{c} = excluded.{c}" for c in presentes])
        con.executemany(f"INSERT INTO celulas ({nombres}) VALUES ({marcas}) ON CONFLICT (preparado, label) DO UPDATE SET {actualizar_cols}", filas)

        ids = {(p, int(l)): i for i, p, l in con.execute("SELECT id, preparado, label FROM celulas WHERE vigente = 1")}
        con.execute("DELETE FROM sholl WHERE celula IN (SELECT id FROM celulas WHERE vigente = 1)")
        sholl = [(ids[(p, int(l))], float(r), float(n)) for p, l, r, n in
                 curvas[["preparado", "label", "radius_um", "intersections"]].itertuples(index=False) if (p, int(l)) in ids]
        con.executemany("INSERT OR REPLACE INTO sholl (celula, radio_um, intersecciones) VALUES (?, ?, ?)", sholl)
        con.execute("UPDATE validacion_celulas SET celula = (SELECT id FROM celulas c WHERE c.preparado = validacion_celulas.preparado "
                    "AND c.label = validacion_celulas.label)")
    return {"corrida": id_corrida, "huella": huella, "preparados": len(preparados), "celulas": len(filas), "sholl": len(sholl),
            "curvas_sin_celula": int(len(curvas) - len(sholl))}


# ----------------------------------------------------------------------------------------------------------------
# Fuente de verdad: validaciones y decisiones, con sus espejos en data/validacion/<id>/
# ----------------------------------------------------------------------------------------------------------------

def _clave_espejo(archivo: Path) -> str:
    """Ruta del espejo relativa a ``data/`` (la carpeta de la base), para que no dependa de la PC."""
    return f"validacion/{archivo.parent.name}/{archivo.name}"


def _sha(contenido: bytes) -> str:
    return hashlib.sha256(contenido).hexdigest()


def _cambio(con: sqlite3.Connection, archivo: Path) -> bytes | None:
    """El contenido del espejo si no es el que la base ya conoce; None si no cambió o no existe."""
    if not archivo.exists():
        return None
    contenido = archivo.read_bytes()
    fila = con.execute("SELECT sha256 FROM espejos WHERE ruta = ?", (_clave_espejo(archivo),)).fetchone()
    return None if fila and fila[0] == _sha(contenido) else contenido


def _recordar(con: sqlite3.Connection, archivo: Path, contenido: bytes) -> None:
    con.execute("INSERT INTO espejos (ruta, sha256) VALUES (?, ?) ON CONFLICT (ruta) DO UPDATE SET sha256 = excluded.sha256",
                (_clave_espejo(archivo), _sha(contenido)))


def guardar_validacion(con: sqlite3.Connection, prov: dict) -> None:
    con.execute(
        "INSERT INTO validaciones (id, n_muestra, n_poblacion, semilla, censo, huella_poblacion, creada, nota, procedencia_json) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?) "
        "ON CONFLICT (id) DO UPDATE SET n_muestra = excluded.n_muestra, n_poblacion = excluded.n_poblacion, semilla = excluded.semilla, censo = excluded.censo, "
        "huella_poblacion = excluded.huella_poblacion, creada = excluded.creada, nota = excluded.nota, procedencia_json = excluded.procedencia_json",
        (prov["muestra"], int(prov["n"]), int(prov["N"]), prov.get("semilla"), int(bool(prov.get("censo", False))), prov.get("huella_poblacion"),
         prov.get("creada"), prov.get("nota") or "", json.dumps(prov, ensure_ascii=False)))


def guardar_muestra(con: sqlite3.Connection, validacion: str, m: pd.DataFrame) -> None:
    filas = [(validacion, str(r.codigo), int(r.orden), str(r.grupo), str(r.carpeta), str(r.preparado), int(r.label),
              _valor(r.centroid_y_um), _valor(r.centroid_x_um)) for r in m[COLUMNAS_MUESTRA].itertuples(index=False)]
    con.executemany(
        "INSERT INTO validacion_celulas (validacion, codigo, orden, grupo, carpeta, preparado, label, centroid_y_um, centroid_x_um, celula) "
        "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, NULL) ON CONFLICT (validacion, codigo) DO UPDATE SET orden = excluded.orden, grupo = excluded.grupo, "
        "carpeta = excluded.carpeta, preparado = excluded.preparado, label = excluded.label, centroid_y_um = excluded.centroid_y_um, "
        "centroid_x_um = excluded.centroid_x_um", filas)
    con.execute("UPDATE validacion_celulas SET celula = (SELECT id FROM celulas c WHERE c.preparado = validacion_celulas.preparado "
                "AND c.label = validacion_celulas.label) WHERE validacion = ?", (validacion,))


def guardar_decisiones(con: sqlite3.Connection, validacion: str, d: pd.DataFrame, tabla: str = "decisiones") -> int:
    """Agrega las decisiones que falten, en el orden en que vienen. Devuelve cuántas eran nuevas."""
    if tabla not in ("decisiones", "revision_especialista"):
        raise ValueError(tabla)
    d = d.reindex(columns=COLUMNAS_DECISION).fillna("")
    antes = con.total_changes
    con.executemany(
        f"INSERT OR IGNORE INTO {tabla} (validacion, codigo, revisor, decision, comentario, fecha) VALUES (?, ?, ?, ?, ?, ?)",
        [(validacion, str(r.codigo), str(r.revisor).strip(), str(r.decision), str(r.comentario).strip(), str(r.fecha))
         for r in d.itertuples(index=False)])
    return con.total_changes - antes


def leer_muestra(con: sqlite3.Connection, validacion: str) -> pd.DataFrame:
    return pd.read_sql_query(f"SELECT {', '.join(COLUMNAS_MUESTRA)} FROM validacion_celulas WHERE validacion = ? ORDER BY orden",
                             con, params=(validacion,))


def leer_decisiones(con: sqlite3.Connection, validacion: str, tabla: str = "decisiones") -> pd.DataFrame:
    """Todas las decisiones (historial completo), en orden de llegada."""
    if tabla not in ("decisiones", "revision_especialista"):
        raise ValueError(tabla)
    return pd.read_sql_query(f"SELECT {', '.join(COLUMNAS_DECISION)} FROM {tabla} WHERE validacion = ? ORDER BY id", con, params=(validacion,))


def importar_validacion(con: sqlite3.Connection, carpeta: Path) -> dict:
    """Incorpora una carpeta ``data/validacion/<id>/`` si alguno de sus archivos cambió desde la última vez.

    Idempotente: se puede correr las veces que haga falta; nunca borra decisiones ni las duplica.
    """
    vid = carpeta.name
    prov_f, muestra_f, dec_f = carpeta / "procedencia.json", carpeta / "muestra.csv", carpeta / "decisiones.csv"
    salida = {"validacion": vid, "muestra": 0, "decisiones_nuevas": 0}
    with con:
        if (c := _cambio(con, prov_f)) is not None:
            guardar_validacion(con, json.loads(c.decode()))
            _recordar(con, prov_f, c)
        if con.execute("SELECT 1 FROM validaciones WHERE id = ?", (vid,)).fetchone() is None:
            return salida  # sin procedencia no es una muestra
        if (c := _cambio(con, muestra_f)) is not None:
            m = pd.read_csv(muestra_f, dtype={"codigo": str, "carpeta": str, "preparado": str})
            guardar_muestra(con, vid, m)
            salida["muestra"] = len(m)
            _recordar(con, muestra_f, c)
        if (c := _cambio(con, dec_f)) is not None:
            d = pd.read_csv(dec_f, dtype=str, keep_default_na=False)
            salida["decisiones_nuevas"] = guardar_decisiones(con, vid, d)
            _recordar(con, dec_f, c)
    return salida


def _escribir(archivo: Path, contenido: bytes) -> None:
    """Escritura atómica: un archivo temporal al lado y ``os.replace``."""
    tmp = archivo.with_name(f".{archivo.name}.{os.getpid()}.tmp")
    tmp.write_bytes(contenido)
    os.replace(tmp, archivo)


def exportar_decisiones(con: sqlite3.Connection, carpeta: Path) -> None:
    """Pone al día ``decisiones.csv`` con la base, **sólo agregando filas** al final: nunca lo reescribe.

    Antes incorpora lo que el espejo tenga de más. Como el archivo sólo crece, una fila que otro proceso agregue mientras
    tanto no se puede perder (reescribirlo con ``os.replace`` sí podía borrarla).
    """
    archivo = carpeta / "decisiones.csv"
    importar_validacion(con, carpeta)
    base = leer_decisiones(con, carpeta.name)
    if not archivo.exists():
        _escribir(archivo, base.to_csv(index=False).encode())
    else:
        clave = ["codigo", "revisor", "fecha", "decision"]
        hay = pd.read_csv(archivo, dtype=str, keep_default_na=False)
        ya = set(map(tuple, hay.reindex(columns=clave).fillna("").astype(str).values))
        faltan = base[[tuple(map(str, f)) not in ya for f in base.reindex(columns=clave).fillna("").values]]
        if len(faltan):
            faltan.reindex(columns=hay.columns if len(hay.columns) else base.columns).to_csv(archivo, mode="a", header=False, index=False)
    with con:
        _recordar(con, archivo, archivo.read_bytes())


def exportar_validacion(con: sqlite3.Connection, carpeta: Path) -> None:
    """Escribe los tres espejos de una validación desde la base (para una muestra nueva)."""
    carpeta.mkdir(parents=True, exist_ok=True)
    prov = json.loads(con.execute("SELECT procedencia_json FROM validaciones WHERE id = ?", (carpeta.name,)).fetchone()[0])
    archivos = {
        carpeta / "muestra.csv": leer_muestra(con, carpeta.name).to_csv(index=False).encode(),
        carpeta / "decisiones.csv": leer_decisiones(con, carpeta.name).to_csv(index=False).encode(),
        carpeta / "procedencia.json": json.dumps(prov, indent=1, ensure_ascii=False).encode(),
    }
    for archivo, contenido in archivos.items():
        _escribir(archivo, contenido)
    with con:
        for archivo, contenido in archivos.items():
            _recordar(con, archivo, contenido)


def importar_validaciones(con: sqlite3.Connection, raiz_validacion: Path | None = None) -> list[dict]:
    raiz_validacion = raiz_validacion or rutas.raiz() / "data" / "validacion"
    if not raiz_validacion.exists():
        return []
    return [importar_validacion(con, d) for d in sorted(raiz_validacion.iterdir()) if (d / "procedencia.json").exists()]


# ----------------------------------------------------------------------------------------------------------------
# Todo junto
# ----------------------------------------------------------------------------------------------------------------

def conteos(con: sqlite3.Connection) -> dict:
    tablas = ["animales", "preparados", "corridas", "celulas", "sholl", "validaciones", "validacion_celulas", "decisiones", "revision_especialista"]
    salida = {t: int(con.execute(f"SELECT COUNT(*) FROM {t}").fetchone()[0]) for t in tablas}
    salida["celulas_vigentes"] = int(con.execute("SELECT COUNT(*) FROM celulas WHERE vigente = 1").fetchone()[0])
    return salida


def actualizar(destino: Path | None = None, corrida_oficial: bool = True, forzar: bool = False) -> dict:
    """Recarga lo derivado desde ``data/processed`` e incorpora las validaciones de ``data/validacion``. Idempotente."""
    with abrir(destino) as con:
        resultado = {}
        if corrida_oficial:
            resultado["corrida"] = cargar_corrida(con, forzar=forzar)
        resultado["validaciones"] = importar_validaciones(con)
        con.execute("PRAGMA wal_checkpoint(TRUNCATE)")
        resultado["conteos"] = conteos(con)
        resultado["esquema"] = version(con)
    return resultado


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m astrocitos.basedatos", description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="orden", required=True)
    a = sub.add_parser("actualizar", help="recarga células y Sholl e importa las validaciones (idempotente)")
    a.add_argument("--sin-corrida", action="store_true", help="sólo importar las validaciones, sin releer data/processed")
    a.add_argument("--forzar", action="store_true", help="recargar células y Sholl aunque la huella de las entradas no haya cambiado")
    sub.add_parser("conteos", help="cuántas filas tiene cada tabla")
    args = ap.parse_args(argv)
    if args.orden == "actualizar":
        r = actualizar(corrida_oficial=not args.sin_corrida, forzar=args.forzar)
    else:
        with abrir() as con:
            r = {"conteos": conteos(con), "esquema": version(con)}
    json.dump(r, sys.stdout, indent=1, ensure_ascii=False, default=str)
    print()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
