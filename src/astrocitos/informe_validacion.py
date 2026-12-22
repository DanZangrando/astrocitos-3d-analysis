"""Informe en PDF de una validación manual: resumen, decisión por código y la imagen de cada célula con su decisión.

Está pensado para que otra persona (la especialista) corrobore la validación: cada célula tiene su código, la decisión de
quien revisó y casillas para marcar si está de acuerdo. El PDF no dice el grupo ni el animal de cada célula; la clave de los
códigos está en ``muestra.csv`` y en el CSV de decisiones de la app.

Uso: ``python -m astrocitos.informe_validacion <muestra> [revisor]``. Escribe ``data/validacion/<muestra>/informe_<revisor>.pdf``.
"""

from __future__ import annotations

import io
import sys
from datetime import datetime
from pathlib import Path

import pandas as pd
from PIL import Image
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import cm
from reportlab.lib.utils import ImageReader
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

from . import validacion

NOMBRE_DECISION = {"astrocito": "Aceptado: astrocito", "no_astrocito": "Rechazado: no es astrocito", "no_se": "No se pudo decidir"}
CORTO = {"astrocito": "Aceptado", "no_astrocito": "Rechazado", "no_se": "No se pudo decidir", None: "Sin revisar"}
COLOR = {"astrocito": colors.HexColor("#166534"), "no_astrocito": colors.HexColor("#b91c1c"), "no_se": colors.HexColor("#92400e"), None: colors.grey}
ANCHO, ALTO = A4
MARGEN = 1.6 * cm
POR_PAGINA = 4  # células por página en el álbum
ANCHO_IMAGEN_PX = 800  # las imágenes se recomprimen en JPEG a este ancho: el PDF de 1328 células queda manejable


def _fuentes() -> tuple[str, str]:
    """DejaVu si está (tiene µ, ≥ y ☐); si no, Helvetica."""
    for normal, negrita in (("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"),):
        if Path(normal).exists() and Path(negrita).exists():
            pdfmetrics.registerFont(TTFont("Texto", normal))
            pdfmetrics.registerFont(TTFont("Negrita", negrita))
            return "Texto", "Negrita"
    return "Helvetica", "Helvetica-Bold"


def num(v: float, d: int = 1) -> str:
    return f"{v:.{d}f}".replace(".", ",")


def pct(v: float | None, d: int = 1) -> str:
    return "—" if v is None else f"{num(v * 100, d)} %"


def ic(par: list | tuple) -> str:
    lo, hi = par
    return "—" if lo is None or hi is None else f"{num(lo * 100)} a {num(hi * 100)} %"


def decisiones_de(muestra_id: str, revisor: str | None) -> tuple[pd.Series, str]:
    """La decisión de cada código: la del revisor pedido; sin revisor, la de la única persona o la unánime si son varias."""
    dec = validacion.leer_decisiones(muestra_id)
    revisores = sorted(dec.revisor.unique())
    if revisor:
        d = dec[dec.revisor == revisor]
        if d.empty:
            raise ValueError(f"{revisor} no revisó ninguna célula de {muestra_id}")
        return d.set_index("codigo").decision, revisor
    if len(revisores) == 1:
        return dec.set_index("codigo").decision, revisores[0]
    return validacion.decision_final(dec), "decisión unánime de " + ", ".join(revisores)


def _tabla(c: canvas.Canvas, x: float, y: float, filas: list[list[str]], anchos: list[float], f: tuple[str, str], tam: float = 8.5) -> float:
    """Dibuja una tabla simple (la primera fila es el encabezado) y devuelve la y de abajo."""
    alto = tam * 1.7
    for i, fila in enumerate(filas):
        c.setFont(f[1] if i == 0 else f[0], tam)
        if i == 0:
            c.setFillColor(colors.HexColor("#f3f4f6"))
            c.rect(x, y - alto + 3, sum(anchos), alto, stroke=0, fill=1)
        c.setFillColor(colors.black)
        xx = x
        for j, (t, w) in enumerate(zip(fila, anchos)):
            if j == 0:
                c.drawString(xx + 3, y - alto + 7, t)
            else:
                c.drawRightString(xx + w - 3, y - alto + 7, t)
            xx += w
        y -= alto
    c.setStrokeColor(colors.HexColor("#d1d5db"))
    c.line(x, y + 3, x + sum(anchos), y + 3)
    return y


def _parrafo(c: canvas.Canvas, x: float, y: float, texto: str, ancho: float, fuente: str, tam: float = 9.5, interlinea: float = 1.35) -> float:
    """Texto con cortes de línea por ancho. Devuelve la y siguiente."""
    for linea_original in texto.split("\n"):
        palabras, linea = linea_original.split(" "), ""
        for p in palabras:
            prueba = (linea + " " + p).strip()
            if pdfmetrics.stringWidth(prueba, fuente, tam) > ancho and linea:
                c.setFont(fuente, tam)
                c.drawString(x, y, linea)
                y -= tam * interlinea
                linea = p
            else:
                linea = prueba
        c.setFont(fuente, tam)
        c.drawString(x, y, linea)
        y -= tam * interlinea
    return y


def _pie(c: canvas.Canvas, f: tuple[str, str], muestra_id: str) -> None:
    c.setFont(f[0], 7.5)
    c.setFillColor(colors.grey)
    c.drawString(MARGEN, 0.9 * cm, f"Validación {muestra_id}")
    c.drawRightString(ANCHO - MARGEN, 0.9 * cm, f"Página {c.getPageNumber()}")
    c.setFillColor(colors.black)


def _jpeg(png: bytes) -> ImageReader:
    im = Image.open(io.BytesIO(png)).convert("RGB")
    if im.width > ANCHO_IMAGEN_PX:
        im = im.resize((ANCHO_IMAGEN_PX, round(im.height * ANCHO_IMAGEN_PX / im.width)), Image.LANCZOS)
    buf = io.BytesIO()
    im.save(buf, format="JPEG", quality=70, optimize=True)
    buf.seek(0)
    return ImageReader(buf)


def generar(muestra_id: str, revisor: str | None = None, destino: Path | None = None) -> Path:
    """Escribe el PDF y devuelve su ruta."""
    f = _fuentes()
    m = validacion.leer_muestra(muestra_id)
    decision, quien = decisiones_de(muestra_id, revisor)
    r = validacion.resultados(muestra_id, revisor)
    prov = r["muestra"]
    m["decision"] = m.codigo.map(decision)
    revisadas = int(m.decision.notna().sum())
    destino = destino or validacion.carpeta(muestra_id) / f"informe_{(revisor or 'final').replace(' ', '_')}.pdf"
    c = canvas.Canvas(str(destino), pagesize=A4)
    c.setTitle(f"Validación manual de astrocitos · {muestra_id}")
    ancho_util = ANCHO - 2 * MARGEN

    # --- Página 1: qué es y el resultado ---
    y = ALTO - MARGEN
    c.setFont(f[1], 16)
    c.drawString(MARGEN, y, "Validación manual de los astrocitos seleccionados")
    y -= 20
    c.setFont(f[0], 9.5)
    c.setFillColor(colors.HexColor("#4b5563"))
    c.drawString(MARGEN, y, f"Validación {muestra_id} · revisó {quien} · informe del {datetime.now():%d/%m/%Y %H:%M}")
    c.setFillColor(colors.black)
    y -= 22
    censo = bool(prov.get("censo"))
    completa = revisadas == len(m)
    if censo:
        alcance = (f"Se revisaron a mano, una por una, todas las células que el método seleccionó ({prov['N']}, el 100 %): no es una muestra."
                   if completa else f"Se revisan a mano, una por una, todas las células que el método seleccionó ({prov['N']}, el 100 %); "
                   f"por ahora van {revisadas}.")
    else:
        alcance = f"Se revisó una muestra al azar de {prov['n']} de las {prov['N']} células que el método seleccionó, estratificada por animal (semilla {prov['semilla']})."
    p = {k: (num(v, 1).replace(',0', '') if isinstance(v, (int, float)) else '—') for k, v in prov.get("parametros_metodo", {}).items()}
    texto = (
        "El método selecciona de forma automática, con la misma regla en todas las imágenes y en los dos grupos, los núcleos "
        f"con GFAP alrededor: la intensidad media de GFAP en una cáscara de {p.get('SHELL_RADIUS_UM', '—')} µm alrededor del núcleo "
        f"tiene que superar la media del fondo de la misma imagen más {p.get('GFAP_STD_DEV_THRESHOLD', '—')} desvíos estándar, el "
        f"centro tiene que estar a {p.get('BORDER_FILTER_UM', '—')} µm o más del borde y el núcleo tiene que medir "
        f"{p.get('MIN_VOLUME_UM3', '—')} µm³ o más. {alcance}\n"
        "Cada célula se mostró con un código, sin grupo ni animal, y se decidió a ojo si es un astrocito. No se revisaron los "
        "núcleos que el método descartó: el objetivo del método no es encontrar todos los astrocitos, sino que los seleccionados, "
        "que son los que se miden, sean astrocitos, elegidos con la misma regla en todo."
    )
    y = _parrafo(c, MARGEN, y, texto, ancho_util, f[0])
    y -= 8
    if not completa:
        c.setFillColor(colors.HexColor("#92400e"))
        c.setFont(f[1], 10)
        c.drawString(MARGEN, y, f"Informe parcial: revisadas {revisadas} de {len(m)} células.")
        c.setFillColor(colors.black)
        y -= 18
    t = r["total"]
    if censo:
        cajas = [
            ("De acuerdo con el método: es astrocito", f"{t['astrocito']} de {t['revisadas']}", f"{pct(t['precision'])} · P(es astrocito | seleccionado)"),
            ("En desacuerdo: no es astrocito", f"{t['no_astrocito']} de {t['revisadas']}", f"{pct(t['fdr'])} · P(no es astrocito | seleccionado)"),
        ]
    else:
        cajas = [
            ("Aciertos: P(es astrocito | el método lo seleccionó)", pct(t["precision"]), f"IC 95 % {ic(t['ic95'])}"),
            ("P(no es astrocito | el método lo seleccionó)", pct(t["fdr"]), f"IC 95 % {ic(t['fdr_ic95'])}"),
        ]
    w = (ancho_util - 12) / 2
    for i, (titulo, valor, sub) in enumerate(cajas):
        x = MARGEN + i * (w + 12)
        c.setStrokeColor(colors.HexColor("#d1d5db"))
        c.roundRect(x, y - 62, w, 62, 6, stroke=1, fill=0)
        c.setFont(f[0], 8.5)
        c.drawString(x + 8, y - 14, titulo)
        c.setFont(f[1], 20)
        c.drawString(x + 8, y - 38, valor)
        c.setFont(f[0], 8.5)
        c.setFillColor(colors.HexColor("#4b5563"))
        c.drawString(x + 8, y - 54, sub)
        c.setFillColor(colors.black)
    y -= 78
    encabezado = ["", "Revisadas", "Aceptadas", "Rechazadas", "Sin decidir", "Aceptadas / decididas"] + ([] if censo else ["IC 95 %"])
    fila = ["Total", str(t["revisadas"]), str(t["astrocito"]), str(t["no_astrocito"]), str(t["no_se"]), pct(t["precision"])] + ([] if censo else [ic(t["ic95"])])
    anchos = [2 * cm, 2.2 * cm, 2.4 * cm, 2.6 * cm, 2.4 * cm, 4 * cm] + ([] if censo else [ancho_util - 15.6 * cm])
    y = _tabla(c, MARGEN, y, [encabezado, fila], anchos, f)
    y -= 14
    notas = [
        "Aceptadas / decididas = aceptadas / (aceptadas + rechazadas). Las que no se pudieron decidir no entran; si todas fueran "
        f"rechazadas, serían {pct(t['precision_si_no_se_es_falso'])}, y si todas fueran astrocitos, {pct(t['precision_si_no_se_es_verdadero'])}.",
        ((("Como se revisaron todas las células seleccionadas, los números describen exactamente el conjunto medido: "
           if completa else "Como se revisan todas las células seleccionadas, al terminar los números describen exactamente el conjunto medido: ")
          + "no hay incertidumbre de muestreo ni intervalos.") if censo else "Intervalos de Clopper-Pearson (exactos)."),
        "Los resultados por grupo y por animal no están en este informe, para que la revisión de la especialista sea a ciegas; "
        "están en la base de datos del proyecto.",
    ]
    for n in notas:
        y = _parrafo(c, MARGEN, y, n, ancho_util, f[0], 8.5) - 3
    y -= 8
    y = _parrafo(c, MARGEN, y, "Para la especialista: cada célula tiene un ID (V0001…) y la decisión de quien revisó. En el álbum hay casillas para marcar "
                 "si está de acuerdo; si no lo está, anote el ID y qué piensa, en la línea de la célula o en la tabla de la última página. "
                 "Las imágenes no dicen el grupo ni el animal.", ancho_util, f[0], 8.5)
    _pie(c, f, muestra_id)
    c.showPage()

    # --- Lista: un código por célula con su decisión ---
    filas_por_col, cols = 56, 3
    col_w = ancho_util / cols
    orden = m.sort_values("orden")
    for inicio in range(0, len(orden), filas_por_col * cols):
        y0 = ALTO - MARGEN
        c.setFont(f[1], 12)
        c.drawString(MARGEN, y0, "Decisión por célula")
        c.setFont(f[0], 8)
        c.setFillColor(colors.HexColor("#4b5563"))
        c.drawString(MARGEN, y0 - 13, "Código y decisión de quien revisó. Las imágenes, en el mismo orden, están después de esta lista.")
        c.setFillColor(colors.black)
        bloque = orden.iloc[inicio:inicio + filas_por_col * cols]
        for k, fila in enumerate(bloque.itertuples()):
            col, fil = divmod(k, filas_por_col)
            x, yy = MARGEN + col * col_w, y0 - 32 - fil * 12.2
            dec = fila.decision if isinstance(fila.decision, str) else None
            c.setFont(f[1], 8)
            c.drawString(x, yy, fila.codigo)
            c.setFont(f[0], 8)
            c.setFillColor(COLOR[dec])
            c.drawString(x + 1.3 * cm, yy, CORTO[dec])
            c.setFillColor(colors.black)
        _pie(c, f, muestra_id)
        c.showPage()

    # --- Álbum: la imagen de cada célula, su decisión y casillas para la especialista ---
    alto_celda = (ALTO - 2 * MARGEN - 0.9 * cm) / POR_PAGINA
    for inicio in range(0, len(orden), POR_PAGINA):
        y = ALTO - MARGEN
        for fila in orden.iloc[inicio:inicio + POR_PAGINA].itertuples():
            dec = fila.decision if isinstance(fila.decision, str) else None
            img = _jpeg(validacion.recorte(muestra_id, fila.codigo))
            iw, ih = img.getSize()
            h_img = alto_celda - 1.45 * cm  # título arriba, casillas abajo
            w_img = min(ancho_util, h_img * iw / ih)
            h_img = w_img * ih / iw
            c.setFont(f[1], 10)
            c.drawString(MARGEN, y - 11, fila.codigo)
            c.setFillColor(COLOR[dec])
            c.drawString(MARGEN + 1.6 * cm, y - 11, NOMBRE_DECISION.get(dec, "Sin revisar"))
            c.setFillColor(colors.black)
            s = validacion.sholl(muestra_id, fila.codigo)["resumen"]
            if s:
                c.setFont(f[0], 7.5)
                c.setFillColor(colors.HexColor("#4b5563"))
                c.drawRightString(ANCHO - MARGEN, y - 11, f"Sholl: máx. {num(s.get('maximo', 0), 0)} cruces · AUC {num(s.get('auc', 0))} · esqueleto {num(s.get('longitud_um', 0), 0)} µm")
                c.setFillColor(colors.black)
            c.drawImage(img, MARGEN, y - 16 - h_img, w_img, h_img)
            yb = y - 16 - h_img - 13
            c.setFont(f[0], 8.5)
            c.drawString(MARGEN, yb, "Especialista:   ☐ De acuerdo     ☐ En desacuerdo     Comentario:")
            c.setStrokeColor(colors.HexColor("#9ca3af"))
            c.line(MARGEN + 10.6 * cm, yb - 2, ANCHO - MARGEN, yb - 2)
            y -= alto_celda
        c.setFont(f[0], 7)
        c.setFillColor(colors.HexColor("#4b5563"))
        c.drawString(MARGEN, 1.65 * cm, "1: GFAP, planos del núcleo ± 3 µm; las marcas señalan el núcleo. 2: DAPI (azul) y GFAP (verde), contorno del núcleo.")
        c.drawString(MARGEN, 1.3 * cm, "3: lo que se midió: proyección de GFAP, esqueleto de la célula (amarillo), núcleo (cian) y círculos de Sholl cada 5 µm.")
        c.setFillColor(colors.black)
        _pie(c, f, muestra_id)
        c.showPage()
    # --- Última página: tabla para que la especialista anote sus desacuerdos ---
    y = ALTO - MARGEN
    c.setFont(f[1], 12)
    c.drawString(MARGEN, y, "Desacuerdos de la especialista")
    y = _parrafo(c, MARGEN, y - 16, "ID de la célula, qué decisión tomaría y por qué. Si está de acuerdo con todas, firme abajo.", ancho_util, f[0], 8.5)
    filas_y = y - 6
    c.setFont(f[1], 8.5)
    c.drawString(MARGEN, filas_y, "ID")
    c.drawString(MARGEN + 2.2 * cm, filas_y, "Su decisión")
    c.drawString(MARGEN + 5.4 * cm, filas_y, "Comentario")
    c.setStrokeColor(colors.HexColor("#9ca3af"))
    yy = filas_y - 4
    while yy > 4.2 * cm:
        c.line(MARGEN, yy, ANCHO - MARGEN, yy)
        yy -= 0.75 * cm
    c.setFont(f[0], 9)
    c.drawString(MARGEN, 3 * cm, "Revisado por: ______________________________     Fecha: ______________     Firma: ______________________")
    _pie(c, f, muestra_id)
    c.showPage()
    c.save()
    return destino


if __name__ == "__main__":
    print(generar(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None))
