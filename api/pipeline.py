"""La página del pipeline, armada desde ``pipeline.yaml``: herramientas en orden de dependencias, con lo que reciben y entregan.

``EN_LA_APP`` dice dónde se ve cada herramienta en esta app. Una herramienta que no figura ahí se muestra como
"sin página en la app", así un paso nuevo del YAML no queda escondido.
"""

from __future__ import annotations

from graphlib import CycleError, TopologicalSorter

EN_LA_APP: dict[str, dict[str, str]] = {
    "t_calib": {"pagina": "/calibracion/", "nota": "Calibración y visualización"},
    "t_otsu": {"pagina": "/nucleos/", "nota": "Otsu y Cellpose"},
    "t_cellpose": {"pagina": "/nucleos/", "nota": "Otsu y Cellpose"},
    "t_filtro": {"pagina": "/filtrado/", "nota": "Filtrado de núcleos"},
    "t_tamano": {"pagina": "/filtrado/", "nota": "Filtrado de núcleos"},
    "t_voronoi": {"pagina": "/esqueleto/", "nota": "Esqueleto y Sholl 2D"},
    "t_esqueleto": {"pagina": "/esqueleto/", "nota": "Esqueleto y Sholl 2D"},
    "t_skan": {"pagina": "/esqueleto/", "nota": "Esqueleto y Sholl 2D"},
    "t_sholl": {"pagina": "/esqueleto/", "nota": "Esqueleto y Sholl 2D"},
    "t_basedatos": {"pagina": "", "nota": "Fuera de la app: python -m astrocitos.basedatos actualizar (data/astrocitos.sqlite)"},
    "t_validacion": {"pagina": "/validacion/", "nota": "Validación: revisión a ciegas del 100 % de las células seleccionadas"},
    "t_especialista": {"pagina": "/validacion/", "nota": "Informe PDF para la especialista; su revisión se carga en la base"},
    "t_union": {"pagina": "/comparacion/", "nota": "Comparación descriptiva: la tabla por célula y sus resúmenes"},
    "t_test": {"pagina": "/comparacion/", "nota": "No se portó: la comparación es descriptiva, sin p-valores, mientras se revisa la unidad experimental"},
    "t_curvas": {"pagina": "/comparacion/", "nota": "No se portó la prueba punto a punto ni el LME: sólo curvas medias por carpeta"},
    "t_pca": {"pagina": "", "nota": "No se portó: el PCA con T² y p queda fuera hasta que termine la revisión estadística"},
    "t_zsel": {"pagina": "", "nota": "Fuera de la app: scripts/preprocess_z_stacks.py"},
}


def armar(d: dict) -> dict:
    nodos = {n["id"]: n for n in (d.get("graph") or {}).get("nodes", [])}
    aristas = (d.get("graph") or {}).get("edges", [])
    previos: dict[str, set[str]] = {k: set() for k in nodos}
    for a in aristas:
        if a.get("to") in previos and a.get("from") in nodos:
            previos[a["to"]].add(a["from"])
    try:
        orden = list(TopologicalSorter(previos).static_order())
    except CycleError:
        orden = list(nodos)
    # A igual profundidad, el orden del YAML.
    posicion = {k: i for i, k in enumerate(nodos)}
    nivel: dict[str, int] = {}
    for k in orden:
        nivel[k] = 1 + max((nivel[p] for p in previos[k]), default=-1)
    orden.sort(key=lambda k: (nivel[k], posicion[k]))

    def ref(k: str) -> dict[str, str]:
        n = nodos[k]
        return {"id": k, "label": str(n.get("label", k)), "type": str(n.get("type", ""))}

    pasos = []
    for k in orden:
        n = nodos[k]
        if n.get("type") != "herramienta":
            continue
        pasos.append({
            "id": k,
            "label": str(n.get("label", k)),
            "detail": str(n.get("detail", "")).strip(),
            "agent": n.get("agent"),
            "skills": [str(s) for s in n.get("skills") or []],
            "params": [str(p) for p in n.get("params") or []],
            "needs": [str(p) for p in n.get("needs") or []],
            "control": n.get("control"),
            "recibe": [ref(p) for p in sorted(previos[k], key=posicion.get)],
            "entrega": [ref(a["to"]) for a in aristas if a.get("from") == k and a.get("to") in nodos],
            "app": EN_LA_APP.get(k),
        })
    return {
        "disponible": True,
        "titulo": d.get("title"),
        "pregunta": d.get("question"),
        "muestra": d.get("sample"),
        "replicas": d.get("replicates"),
        "grupos": d.get("groups") or [],
        "canales": d.get("channels") or [],
        "notas_canales": d.get("channel_notes"),
        "metadatos": d.get("metadata"),
        "pasos": pasos,
        "medidas": d.get("measures") or [],
        "supervision": d.get("oversight") or [],
        "controles_faltantes": [str(x) for x in d.get("missing_controls") or []],
    }
