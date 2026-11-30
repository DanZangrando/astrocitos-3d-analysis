---
name: skan
description: "Skan 0.13.1 para medir esqueletos 3D (longitud de ramas, uniones, tortuosidad) con espaciado anisotrópico. Usar al trabajar con esta herramienta. No trae datos de ningún proyecto: la calibración sale siempre de la imagen."
---

# Skan

## Versión y fuentes
- `pinned: skan==0.13.1`
- Documentación: https://skeleton-analysis.org/stable/ (no hay sitio por versión). Código en el tag:
  https://github.com/jni/skan/tree/v0.13.1
- Código instalado, que es la referencia: `.venv/lib/python3.12/site-packages/skan/csr.py`

## API usada
- `Skeleton(skeleton_image, spacing=(dz, dy, dx))`: las distancias salen en µm. El espaciado sale de los metadatos de la imagen (skill `image-metadata`).
- `summarize(skel, separator="-")` devuelve un DataFrame por rama con, entre otras, las columnas `skeleton-id`,
  `node-id-src`, `node-id-dst`, `branch-distance` (µm, a lo largo de la rama), `euclidean-distance` (µm),
  `branch-type`, y `coord-src-*`/`coord-dst-*` (µm). Con `separator="_"`, los mismos nombres llevan guion bajo.
- `branch_type`: 0 = extremo–extremo, 1 = unión–extremo, 2 = unión–unión, 3 = ciclo.
- Sin `separator`, Skan 0.13.1 instalado devolvió `branch-distance`, con guion: comprobado el 2026-11-05. Pasalo siempre explícito, y comprobá la columna, porque cambió entre versiones.

## Uniones
- `Skeleton.degrees` es el grado **de cada píxel** del grafo de píxeles, no de cada unión. Contá
  uniones como píxeles con grado ≥ 3.
- En 0.13, `skeleton_to_csgraph` pasa el grafo por `_mst_junctions` (en `.venv/lib/python3.12/site-packages/skan/csr.py`): los píxeles de unión pegados
  se reemplazan por su árbol de expansión mínima, así que una unión gruesa queda, en general, con un solo píxel de
  grado ≥ 3. Conviene testearlo con una "T" y una cruz 3D de centro engrosado.
- El MST **no garantiza** un píxel por unión en todas las geometrías (dos uniones a 1–2 vóxeles pueden quedar
  como dos). Para un conteo independiente: nodos que aparecen en ≥ 3 ramas en los nodos de origen y destino de
  `summarize`. Si actualizás Skan, verificá que `_mst_junctions` siga existiendo.
- Nunca uses un espaciado medio como respaldo si Skan falla: con vóxel anisotrópico da longitudes falsas.

## Interpretación
- El esqueleto sale de `skimage.morphology.skeletonize` sobre la grilla de vóxeles (ver skill `scikit-image-3d`).
  Las longitudes por debajo de unos 2 vóxeles en Z son dudosas: calculalo con el vóxel de cada imagen.
- Al aflojar la máscara, ramas y uniones pueden subir más que la longitud, y bajar la longitud media por rama: parte son bucles y escaleras, no procesos nuevos. Compará las tres antes de leerlo como más ramificación.
