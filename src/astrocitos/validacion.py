"""Validación manual a ciegas de los astrocitos que eligió el pipeline: cuántos de los que el método llama astrocito lo son.

Qué estima y qué no
-------------------
El método selecciona núcleos con GFAP en una cáscara perinuclear (media de GFAP en la cáscara > fondo + k·DE del fondo de la
misma imagen) y lejos del borde. Se revisa a mano una **muestra al azar de los positivos del método** (los astrocitos finales,
los que se miden). Con eso se estima:

- **precisión** o valor predictivo positivo (VPP): P(astrocito verdadero | el método dijo astrocito);
- **tasa de falsos descubrimientos** (FDR): P(no es astrocito | el método dijo astrocito) = 1 − VPP;
- cuántos falsos positivos se esperan entre todos los astrocitos finales, y si la precisión es parecida entre grupos.

No estima la sensibilidad ni el valor predictivo negativo: para eso habría que revisar núcleos que el método descartó, y el
diseño no lo hace a propósito. El objetivo del método no es encontrar todos los astrocitos, sino quedarse con un conjunto de
células que con seguridad lo sean, elegidas igual en todas las imágenes y condiciones, para medir su morfología. Lo que
importa para esa comparación es que los elegidos sean astrocitos (precisión alta) y que la regla sea la misma en los dos
grupos (umbral relativo al fondo de cada imagen, mismo muestreo de campos y preparados por animal).

Diseño de la muestra
--------------------
- Al azar, sin reposición, estratificada por animal en proporción a sus astrocitos finales (resto mayor), con semilla guardada.
- Códigos ciegos (``V0001``…) en un orden al azar: quien revisa no ve grupo, animal ni preparado.
- Cada decisión es ``astrocito``, ``no_astrocito`` o ``no_se``. Las ``no_se`` no entran en la estimación principal y se
  informan aparte, con los dos extremos (todas falsas / todas verdaderas).
- Con dos o más revisores sobre los mismos códigos: kappa de Cohen, y la decisión final es la unánime (si discrepan, ``no_se``).

Intervalos: Clopper-Pearson exacto para cada proporción (conservador; además la muestra es una fracción de la población, lo
que lo vuelve más conservador), y Newcombe (score híbrido) para la diferencia de precisión entre grupos. Las proporciones por
animal se muestran para ver si algún animal se aparta; la comparación entre grupos es descriptiva.

Dónde se guarda
---------------
La fuente de verdad es la base ``data/astrocitos.sqlite`` (``basedatos``): tablas ``validaciones``, ``validacion_celulas`` y
``decisiones``. En ``data/validacion/<id>/`` quedan ``muestra.csv``, ``decisiones.csv`` (todo el historial, reescrito en cada
decisión) y ``procedencia.json`` como espejo legible en git. Si un espejo cambió por fuera de la base, se incorpora en la
próxima lectura: las decisiones se suman sin duplicar y nunca se borran.
"""

from __future__ import annotations

import contextlib
import hashlib
import io
import json
import math
import threading
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from PIL import Image, ImageDraw
from scipy import ndimage as ndi
from scipy import stats
from skimage.segmentation import find_boundaries

from . import basedatos, imagenes, inferencia, parametros, rutas, vistas

VERSION = "1"
DECISIONES = ("astrocito", "no_astrocito", "no_se")
COLUMNAS_MUESTRA = ["codigo", "orden", "grupo", "carpeta", "preparado", "label", "centroid_y_um", "centroid_x_um"]
VERSION_RECORTE = 2  # cambia al cambiar lo que dibuja el recorte (invalida la caché)
VENTANA_UM = 60.0  # lado del recorte para revisar
MARGEN_Z_UM = 3.0  # planos por encima y por debajo del núcleo en la proyección del recorte
_CERROJO = threading.RLock()  # una escritura a la vez sobre la base y los espejos, dentro de este proceso


def raiz() -> Path:
    return rutas.raiz() / "data" / "validacion"


def carpeta(muestra_id: str) -> Path:
    if not muestra_id or "/" in muestra_id or ".." in muestra_id:
        raise ValueError(f"Muestra inválida: {muestra_id!r}")
    return raiz() / muestra_id


# ----------------------------------------------------------------------------------------------------------------
# Población y muestra
# ----------------------------------------------------------------------------------------------------------------

def poblacion() -> pd.DataFrame:
    """Los astrocitos finales, los que se miden (uno por fila), con grupo, animal (``carpeta``), preparado y etiqueta."""
    celulas, _ = inferencia.tablas()
    return celulas[["grupo", "carpeta", "preparado", "label", "centroid_y_um", "centroid_x_um"]].reset_index(drop=True)


def huella(t: pd.DataFrame) -> str:
    return hashlib.sha256(t[["preparado", "label"]].astype(str).to_csv(index=False).encode()).hexdigest()[:12]


def asignacion_proporcional(tamanos: pd.Series, n: int) -> pd.Series:
    """Cuántas células de cada estrato, en proporción a su tamaño, sumando exactamente ``n`` (método del resto mayor)."""
    total = int(tamanos.sum())
    if not 0 < n <= total:
        raise ValueError(f"El tamaño de la muestra tiene que estar entre 1 y {total}")
    ideal = tamanos * n / total
    base = np.floor(ideal).astype(int)
    faltan = n - int(base.sum())
    orden = (ideal - base).sort_values(ascending=False, kind="stable").index[:faltan]
    base.loc[orden] += 1
    return base.clip(upper=tamanos)


def tamano_muestra(N: int, precision_esperada: float = 0.9, semiancho: float = 0.03, confianza: float = 0.95) -> int:
    """n para que el IC de la precisión tenga ± ``semiancho``, con corrección por población finita."""
    z = stats.norm.ppf(0.5 + confianza / 2)
    n0 = z**2 * precision_esperada * (1 - precision_esperada) / semiancho**2
    return int(min(N, math.ceil(n0 / (1 + (n0 - 1) / N))))


def _bd() -> Path:
    """La base del proyecto, al lado de ``data/validacion`` (``data/astrocitos.sqlite``)."""
    return raiz().parent / "astrocitos.sqlite"


@contextlib.contextmanager
def _con(muestra_id: str | None = None):
    """Conexión a la base; con ``muestra_id``, antes incorpora lo que sus espejos tengan de nuevo (otra copia de la app, git)."""
    with basedatos.abrir(_bd()) as con:
        if muestra_id is not None and carpeta(muestra_id).exists():
            basedatos.importar_validacion(con, carpeta(muestra_id))
        yield con


def crear_muestra(n: int, semilla: int, nota: str = "", importar: bool = False) -> dict:
    """Sortea la muestra, la guarda en la base y en ``data/validacion/<id>/`` y devuelve su resumen. No pisa una muestra existente.

    Con ``n`` igual a la población es un censo: todas las células, en un orden al azar y con códigos ciegos. Con ``importar``,
    las decisiones ya tomadas sobre las mismas células en otras muestras se copian a esta (mismo revisor, última decisión).
    """
    pob = poblacion()
    if not 1 <= n <= len(pob):
        raise ValueError(f"El tamaño tiene que estar entre 1 y {len(pob)}")
    tam = pob.groupby("carpeta").size()
    cuantos = asignacion_proporcional(tam, n)
    rng = np.random.default_rng(semilla)
    partes = []
    for animal, k in cuantos.items():
        sub = pob[pob.carpeta == animal]
        partes.append(sub.iloc[np.sort(rng.choice(len(sub), size=int(k), replace=False))])
    m = pd.concat(partes).sample(frac=1, random_state=rng.integers(2**31)).reset_index(drop=True)
    m.insert(0, "orden", range(1, len(m) + 1))
    m.insert(0, "codigo", [f"V{i:04d}" for i in range(1, len(m) + 1)])
    censo = n == len(pob)
    mid = f"{datetime.now():%Y-%m-%d}_{'todas' if censo else f'n{n}'}_s{semilla}"
    destino = carpeta(mid)
    if destino.exists():
        raise FileExistsError(f"Ya existe la muestra {mid}")
    prov = {
        "version": VERSION, "muestra": mid, "creada": datetime.now().astimezone().isoformat(timespec="seconds"), "semilla": semilla,
        "n": n, "N": len(pob), "huella_poblacion": huella(pob), "estratos": "animal (carpeta), asignación proporcional",
        "por_animal": {str(a): {"N": int(tam[a]), "n": int(cuantos[a])} for a in tam.index},
        "parametros_metodo": {k: parametros.oficiales().get(k) for k in ("SHELL_RADIUS_UM", "GFAP_STD_DEV_THRESHOLD", "BORDER_FILTER_UM", "MIN_VOLUME_UM3")},
        "nota": nota, "censo": censo,
    }
    with _CERROJO, _con() as con:
        if con.execute("SELECT 1 FROM validaciones WHERE id = ?", (mid,)).fetchone():
            # La carpeta no está pero la base sí: si ya hay decisiones no se pisan; si no, se reemplaza la muestra vacía.
            if con.execute("SELECT COUNT(*) FROM decisiones WHERE validacion = ?", (mid,)).fetchone()[0]:
                raise FileExistsError(f"La muestra {mid} ya está en la base con decisiones")
            with con:
                con.execute("DELETE FROM validacion_celulas WHERE validacion = ?", (mid,))
                con.execute("DELETE FROM espejos WHERE ruta LIKE ?", (f"validacion/{mid}/%",))
        with con:
            basedatos.guardar_validacion(con, prov)
            basedatos.guardar_muestra(con, mid, m)
        basedatos.exportar_validacion(con, destino)
    if importar:
        prov["importadas"] = importar_decisiones(mid)
        with _CERROJO, _con() as con:
            with con:
                basedatos.guardar_validacion(con, prov)
            basedatos.exportar_validacion(con, destino)
    return prov


def importar_decisiones(destino_id: str) -> int:
    """Copia a ``destino_id`` las decisiones de las otras muestras sobre las mismas células (preparado y etiqueta).

    Por revisor y célula vale la última decisión, por fecha. El comentario dice de qué muestra vino. Las que ese revisor ya
    tomó en ``destino_id`` no se tocan. Devuelve cuántas copió.
    """
    dest = leer_muestra(destino_id)[["codigo", "preparado", "label"]]
    previas = []
    for otra in listar():
        if otra["muestra"] == destino_id:
            continue
        d = leer_decisiones(otra["muestra"])
        if d.empty:
            continue
        m = leer_muestra(otra["muestra"])[["codigo", "preparado", "label"]]
        d = d.merge(m, on="codigo").drop(columns="codigo")
        d["comentario"] = [f"importada de {otra['muestra']}" + (f"; {c}" if c else "") for c in d.comentario]
        previas.append(d)
    if not previas:
        return 0
    d = pd.concat(previas).sort_values("fecha", na_position="first").drop_duplicates(["preparado", "label", "revisor"], keep="last")
    d = d.merge(dest, on=["preparado", "label"])
    hechas = leer_decisiones(destino_id)[["codigo", "revisor"]]
    d = d.merge(hechas, on=["codigo", "revisor"], how="left", indicator=True).query("_merge == 'left_only'")
    if d.empty:
        return 0
    with _CERROJO, _con(destino_id) as con:
        with con:
            k = basedatos.guardar_decisiones(con, destino_id, d[basedatos.COLUMNAS_DECISION])
        basedatos.exportar_decisiones(con, carpeta(destino_id))
    return int(k)


def _procedencia(con, muestra_id: str) -> dict | None:
    fila = con.execute("SELECT procedencia_json FROM validaciones WHERE id = ?", (muestra_id,)).fetchone()
    return json.loads(fila[0]) if fila else None


def listar() -> list[dict]:
    if not raiz().exists():
        return []
    salida = []
    with _con() as con:
        for d in sorted(raiz().iterdir()):
            if (d / "procedencia.json").exists():
                basedatos.importar_validacion(con, d)
                prov = _procedencia(con, d.name)
                dec = _ultimas(basedatos.leer_decisiones(con, d.name))
                salida.append({**prov, "revisadas": int(dec.codigo.nunique()), "revisores": sorted(dec.revisor.dropna().unique().tolist())})
    return salida


def leer_muestra(muestra_id: str) -> pd.DataFrame:
    with _con(muestra_id) as con:
        m = basedatos.leer_muestra(con, muestra_id)
    if m.empty and not (carpeta(muestra_id) / "muestra.csv").exists():
        raise FileNotFoundError(carpeta(muestra_id) / "muestra.csv")
    return m


def _ultimas(d: pd.DataFrame) -> pd.DataFrame:
    # La última decisión de cada revisor sobre cada código es la que vale (se puede corregir).
    return d.fillna({"comentario": ""}).drop_duplicates(["codigo", "revisor"], keep="last").reset_index(drop=True)


def leer_decisiones(muestra_id: str) -> pd.DataFrame:
    with _con(muestra_id) as con:
        return _ultimas(basedatos.leer_decisiones(con, muestra_id))


def decidir(muestra_id: str, codigo: str, revisor: str, decision: str, comentario: str = "") -> None:
    """Guarda la decisión en la base y reescribe el espejo ``decisiones.csv`` (con todo el historial)."""
    if decision not in DECISIONES:
        raise ValueError(f"Decisión inválida: {decision!r}")
    revisor = revisor.strip()
    if not revisor:
        raise ValueError("Falta el revisor")
    if codigo not in set(leer_muestra(muestra_id).codigo):
        raise KeyError(codigo)
    fila = pd.DataFrame([{"codigo": codigo, "revisor": revisor, "decision": decision, "comentario": comentario.strip(), "fecha": datetime.now().astimezone().isoformat(timespec="seconds")}])
    with _CERROJO, _con(muestra_id) as con:
        with con:
            basedatos.guardar_decisiones(con, muestra_id, fila)
        basedatos.exportar_decisiones(con, carpeta(muestra_id))


def siguiente(muestra_id: str, revisor: str) -> dict:
    """El próximo código sin decidir por ese revisor, en el orden al azar de la muestra. Sólo el código: nada del grupo."""
    m = leer_muestra(muestra_id)
    hechas = set(leer_decisiones(muestra_id).query("revisor == @revisor").codigo)
    pend = m[~m.codigo.isin(hechas)]
    return {"codigo": None if pend.empty else str(pend.codigo.iloc[0]), "hechas": len(hechas), "total": len(m)}


# ----------------------------------------------------------------------------------------------------------------
# Recorte para revisar
# ----------------------------------------------------------------------------------------------------------------

def _escala(stem: str) -> tuple[float, float, float]:
    cal = parametros.oficiales()
    return float(cal.get("z", 1.0)), float(cal.get("y", 0.3788)), float(cal.get("x", 0.3788))


def _fila(muestra_id: str, codigo: str) -> pd.Series:
    m = leer_muestra(muestra_id).set_index("codigo")
    if codigo not in m.index:
        raise KeyError(codigo)
    return m.loc[codigo]


def recorte(muestra_id: str, codigo: str, ancho_panel: int = 380) -> bytes:
    """PNG de tres paneles sobre la misma ventana de 60 µm, centrada en el núcleo.

    1. GFAP sola, proyección máxima de los planos del núcleo ± 3 µm, con marcas que señalan el núcleo.
    2. DAPI + GFAP de esos planos, con el contorno del núcleo.
    3. Lo que se midió: la proyección 2D de GFAP que usa el Sholl, el esqueleto de esta célula (amarillo), el contorno del
       núcleo (cian) y los círculos de Sholl cada 5 µm hasta el radio máximo.

    No dibuja la cáscara ni muestra la intensidad medida: quien revisa decide mirando la célula, no la regla de selección.
    """
    cache = carpeta(muestra_id) / "recortes" / f"v{VERSION_RECORTE}" / f"{codigo}.png"
    if cache.exists():
        return cache.read_bytes()
    f = _fila(muestra_id, codigo)
    stem = str(f.preparado)
    etiqueta = int(f.label)
    proc = rutas.procesados() / stem
    vol = vistas.volumen(imagenes.buscar(stem).ruta)
    cal = parametros.oficiales()
    dapi, gfap = int(cal.get("DAPI_CHANNEL_INDEX", 0)), int(cal.get("GFAP_CHANNEL_INDEX", 1))
    dz, dy, dx = _escala(stem)
    final = tifffile.imread(proc / "04_final_astrocytes_mask.tif")
    nucleo = final == etiqueta
    if not nucleo.any():
        raise ValueError(f"La etiqueta {etiqueta} no está en la máscara final de {stem}")
    zs = np.flatnonzero(nucleo.any(axis=(1, 2)))
    mz = int(round(MARGEN_Z_UM / dz))
    z0, z1 = max(0, zs.min() - mz), min(vol.shape[0], zs.max() + mz + 1)
    cy, cx = float(f.centroid_y_um) / dy, float(f.centroid_x_um) / dx
    medio = VENTANA_UM / 2 / dx
    y0, y1 = int(max(0, cy - medio)), int(min(vol.shape[2], cy + medio))
    x0, x1 = int(max(0, cx - medio)), int(min(vol.shape[3], cx + medio))
    g = vistas.gris(vol[z0:z1, gfap, y0:y1, x0:x1].max(axis=0))
    d = vistas.gris(vol[z0:z1, dapi, y0:y1, x0:x1].max(axis=0))
    n2 = nucleo[:, y0:y1, x0:x1].any(axis=0)
    borde = ndi.binary_dilation(find_boundaries(n2, mode="outer"), iterations=1)
    solo = np.stack([g, g, g], axis=-1)
    mezcla = np.clip(np.stack([g * 0.15, g, d], axis=-1), 0, 1)
    mezcla[borde] = (1.0, 0.85, 0.0)
    # Panel 3: la proyección y el esqueleto que se midieron (archivos de la corrida oficial).
    medido = np.zeros_like(solo)
    esq_ruta, proy_ruta = proc / "05_skeleton_labels_2d.tif", proc / "gfap_projection_2d.tif"
    hay_medida = esq_ruta.exists() and proy_ruta.exists()
    if hay_medida:
        p2 = vistas.gris(tifffile.imread(proy_ruta)[y0:y1, x0:x1])
        medido = np.stack([p2, p2, p2], axis=-1) * 0.8
        esq = tifffile.imread(esq_ruta)[y0:y1, x0:x1] == etiqueta
        medido[ndi.binary_dilation(esq, iterations=1)] = (1.0, 0.85, 0.0)
        medido[borde] = (0.0, 0.85, 1.0)
    paneles = []
    for rgb in (solo, mezcla, medido):
        im = Image.fromarray((np.clip(rgb, 0, 1) * 255).astype(np.uint8))
        um_px = dx * im.width / ancho_panel
        im = im.resize((ancho_panel, int(im.height * ancho_panel / im.width)), Image.LANCZOS)
        paneles.append(vistas.barra_escala(im, um_px))
    k = ancho_panel / (x1 - x0)
    px, py = (cx - x0) * k, (cy - y0) * k
    # Marcas en el panel de GFAP sola, fuera del núcleo, para saber cuál mirar sin tapar la señal.
    dib = ImageDraw.Draw(paneles[0])
    for ax, ay, bx, by in ((px - 34, py, px - 20, py), (px + 20, py, px + 34, py), (px, py - 34, px, py - 20), (px, py + 20, px, py + 34)):
        dib.line([(ax, ay), (bx, by)], fill=(255, 200, 0), width=3)
    dib = ImageDraw.Draw(paneles[2])
    if hay_medida:
        centro = _centro_sholl(proc, etiqueta)
        sy, sx = ((centro[0] - y0) * k, (centro[1] - x0) * k) if centro else (py, px)
        rmax = float(cal.get("SHOLL_MAX_RADIUS_UM", 25.0))
        for r_um in np.arange(5.0, rmax + 1e-6, 5.0):
            r = r_um / dx * k
            dib.ellipse([sx - r, sy - r, sx + r, sy + r], outline=(255, 90, 200), width=1)
    else:
        dib.text((10, 10), "Sin esqueleto en la corrida", fill=(255, 255, 255), font=vistas._fuente(14))
    alto = max(p.height for p in paneles)
    lienzo = Image.new("RGB", (ancho_panel * 3 + 16, alto), (0, 0, 0))
    for i, p in enumerate(paneles):
        lienzo.paste(p, (i * (ancho_panel + 8), 0))
    buf = io.BytesIO()
    lienzo.save(buf, format="PNG", optimize=True)
    cache.parent.mkdir(parents=True, exist_ok=True)
    cache.write_bytes(buf.getvalue())
    return buf.getvalue()


def _centro_sholl(proc: Path, etiqueta: int) -> tuple[float, float] | None:
    """Centro (y, x) en píxeles que usó el Sholl de esa célula, de ``sholl_rings.json``."""
    ruta = proc / "sholl_rings.json"
    if not ruta.exists():
        return None
    a = json.loads(ruta.read_text()).get(str(etiqueta))
    return (float(a["center_y_px"]), float(a["center_x_px"])) if a else None


def sholl(muestra_id: str, codigo: str) -> dict:
    """Curva de Sholl y resumen de la célula de ese código. Sin grupo ni animal: se puede mostrar a quien revisa."""
    f = _fila(muestra_id, codigo)
    proc = rutas.procesados() / str(f.preparado)
    etiqueta = int(f.label)
    curva: list[dict] = []
    resumen: dict = {}
    if (proc / "sholl_2d.csv").exists():
        c = pd.read_csv(proc / "sholl_2d.csv")
        c = c[c.label == etiqueta].sort_values("radius_um")
        curva = [{"r": float(r), "n": float(n)} for r, n in zip(c.radius_um, c.intersections)]
    if (proc / "sholl_summary.csv").exists():
        s = pd.read_csv(proc / "sholl_summary.csv")
        s = s[s.label == etiqueta]
        if not s.empty:
            resumen.update({"radio_critico_um": float(s.critical_radius_um.iloc[0]), "maximo": float(s.peak_intersections.iloc[0]), "auc": float(s.auc.iloc[0])})
    if (proc / "skeletons" / "summary.csv").exists():
        e = pd.read_csv(proc / "skeletons" / "summary.csv")
        e = e[e.label == etiqueta]
        if not e.empty:
            resumen.update({"longitud_um": float(e.skeleton_length_um.iloc[0]), "ramas": int(e.n_branches.iloc[0]), "extremos": int(e.n_endpoints.iloc[0])})
    return {"codigo": codigo, "curva": curva, "resumen": resumen}


# ----------------------------------------------------------------------------------------------------------------
# Estimación
# ----------------------------------------------------------------------------------------------------------------

def clopper_pearson(x: int, n: int, confianza: float = 0.95) -> tuple[float | None, float | None]:
    if n == 0:
        return None, None
    a = 1 - confianza
    lo = 0.0 if x == 0 else float(stats.beta.ppf(a / 2, x, n - x + 1))
    hi = 1.0 if x == n else float(stats.beta.ppf(1 - a / 2, x + 1, n - x))
    return lo, hi


def _wilson(x: int, n: int, z: float) -> tuple[float, float]:
    p = x / n
    centro = (p + z**2 / (2 * n)) / (1 + z**2 / n)
    semi = z * math.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / (1 + z**2 / n)
    return centro - semi, centro + semi


def newcombe(x1: int, n1: int, x2: int, n2: int, confianza: float = 0.95) -> tuple[float | None, float | None, float | None]:
    """Diferencia p1 − p2 con el IC de Newcombe (score híbrido, método 10)."""
    if n1 == 0 or n2 == 0:
        return None, None, None
    z = stats.norm.ppf(0.5 + confianza / 2)
    p1, p2 = x1 / n1, x2 / n2
    l1, u1 = _wilson(x1, n1, z)
    l2, u2 = _wilson(x2, n2, z)
    d = p1 - p2
    return d, d - math.sqrt((p1 - l1) ** 2 + (u2 - p2) ** 2), d + math.sqrt((u1 - p1) ** 2 + (p2 - l2) ** 2)


def kappa(a: pd.Series, b: pd.Series) -> float | None:
    if len(a) == 0:
        return None
    cats = sorted(set(a) | set(b))
    po = float((a.to_numpy() == b.to_numpy()).mean())
    pe = sum(float((a == c).mean()) * float((b == c).mean()) for c in cats)
    return None if pe == 1 else (po - pe) / (1 - pe)


def decision_final(dec: pd.DataFrame) -> pd.Series:
    """Una decisión por código: la unánime de quienes lo revisaron; si discrepan, ``no_se``."""
    return dec.groupby("codigo").decision.agg(lambda s: s.iloc[0] if s.nunique() == 1 else "no_se")


def _proporcion(sub: pd.DataFrame) -> dict:
    x = int((sub.final == "astrocito").sum())
    fp = int((sub.final == "no_astrocito").sum())
    ns = int((sub.final == "no_se").sum())
    n = x + fp
    lo, hi = clopper_pearson(x, n)
    return {"revisadas": int(len(sub)), "astrocito": x, "no_astrocito": fp, "no_se": ns, "n": n,
            "precision": x / n if n else None, "ic95": [lo, hi], "fdr": fp / n if n else None,
            "fdr_ic95": [None if hi is None else 1 - hi, None if lo is None else 1 - lo],
            "precision_si_no_se_es_falso": x / (n + ns) if n + ns else None, "precision_si_no_se_es_verdadero": (x + ns) / (n + ns) if n + ns else None}


def tasa_seleccion() -> pd.DataFrame:
    """Por animal: núcleos lejos del borde, cuántos pasaron la cáscara y cuántos quedaron como astrocitos finales. Descriptivo."""
    pob = poblacion()
    filas = []
    for p in imagenes.listar_preparados():
        ruta = rutas.procesados() / p.stem / "03_nucleus_metrics.csv"
        if not ruta.exists():
            continue
        m = pd.read_csv(ruta)
        lejos = m[~m.is_near_border.astype(bool)]
        filas.append({"grupo": p.grupo, "carpeta": p.carpeta, "preparado": p.stem, "nucleos_lejos_del_borde": len(lejos),
                      "pasan_cascara": int(lejos.is_astrocyte_candidate.astype(bool).sum()), "finales": int((pob.preparado == p.stem).sum())})
    t = pd.DataFrame(filas)
    a = t.groupby(["grupo", "carpeta"])[["nucleos_lejos_del_borde", "pasan_cascara", "finales"]].sum().reset_index()
    a["fraccion_finales"] = a.finales / a.nucleos_lejos_del_borde
    return a


def resultados(muestra_id: str, revisor: str | None = None) -> dict:
    """Estimaciones con la decisión final (unánime) de quienes revisaron, o sólo con las de ``revisor``."""
    m = leer_muestra(muestra_id)
    with _con(muestra_id) as con:
        prov = _procedencia(con, muestra_id)
    dec = leer_decisiones(muestra_id)
    if revisor:
        dec = dec[dec.revisor == revisor].reset_index(drop=True)
    revisores = sorted(dec.revisor.unique().tolist())
    acuerdo = []
    for i, r1 in enumerate(revisores):
        for r2 in revisores[i + 1:]:
            a = dec[dec.revisor == r1].set_index("codigo").decision
            b = dec[dec.revisor == r2].set_index("codigo").decision
            comun = a.index.intersection(b.index)
            acuerdo.append({"revisores": [r1, r2], "comunes": int(len(comun)), "acuerdo": float((a[comun] == b[comun]).mean()) if len(comun) else None, "kappa": kappa(a[comun], b[comun])})
    final = decision_final(dec) if len(dec) else pd.Series(dtype=str)
    t = m.merge(final.rename("final"), left_on="codigo", right_index=True, how="inner")
    N = int(prov["N"])
    total = _proporcion(t)
    esperado = None
    if total["precision"] is not None and not prov.get("censo"):  # con todas revisadas se cuentan, no se esperan
        lo, hi = total["ic95"]
        esperado = {"N": N, "falsos": N * (1 - total["precision"]), "ic95": [N * (1 - hi), N * (1 - lo)]}
    grupos = {g: _proporcion(s) for g, s in t.groupby("grupo")}
    gs = sorted(grupos)
    dif = None
    if len(gs) == 2:
        a, b = grupos[gs[0]], grupos[gs[1]]
        d, lo, hi = newcombe(a["astrocito"], a["n"], b["astrocito"], b["n"])
        tabla = [[a["astrocito"], a["no_astrocito"]], [b["astrocito"], b["no_astrocito"]]]
        p_fisher = float(stats.fisher_exact(tabla).pvalue) if a["n"] and b["n"] else None
        dif = {"grupos": gs, "diferencia": d, "ic95": [lo, hi], "p_fisher": p_fisher}
    animales = [{"grupo": g, "carpeta": c, "N": int(prov["por_animal"].get(c, {}).get("N", 0)), **_proporcion(s)} for (g, c), s in t.groupby(["grupo", "carpeta"])]
    return {
        "muestra": prov, "revisores": revisores, "acuerdo": acuerdo, "revisadas": int(len(t)), "total_muestra": int(len(m)),
        "completa": bool(len(t) == len(m)), "censo": bool(prov.get("censo", False)), "total": total, "falsos_esperados": esperado, "por_grupo": grupos,
        "diferencia_grupos": dif, "por_animal": animales,
        "tasa_seleccion": tasa_seleccion().to_dict(orient="records"),
        "tamanos_sugeridos": {f"{s:.2f}": tamano_muestra(N, p, s) for p in (0.9,) for s in (0.05, 0.03, 0.02)},
    }
