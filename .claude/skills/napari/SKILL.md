---
name: napari
description: "napari 0.9.2 como visor 3D — capas de imagen y etiquetas con escala física, renderizado volumétrico y lanzamiento desde una app. Usar al trabajar con esta herramienta. No trae datos de ningún proyecto: la calibración sale siempre de la imagen."
---

# napari

## Versión y fuentes
- `pinned: napari==0.9.2`
- Documentación de la versión: https://napari.org/0.9.2/
- Código instalado: `.venv/lib/python3.12/site-packages/napari/`

## Cómo usarlo
- Lanzalo como proceso aparte desde la app, con `NAPARI_DISABLE_PLUGIN_AUTOLOAD=1`.
- Escala: siempre `scale=(dz, dy, dx)` en `add_image` y `add_labels`, con el vóxel de la imagen, para que todo quede alineado.
- Un territorio 2D (`yx`) se alinea con los ejes finales de `zyx`, y se ve en todos los planos.
- Para comprobar una asignación, usá la misma etiqueta en objetos y territorios: el color coincide.

## Volúmenes grandes
Con imágenes que no entran en memoria, usá la skill `ome-zarr-napari`. En 3D, napari muestra el nivel más grueso de una pirámide: para ver detalle, abrí un recorte nativo.

## Cuidado
- Un volumen grande en float32 ocupa varios GB en memoria de video y RAM. Para inspección rápida,
  usá un recorte.
- El visor sólo muestra: las mediciones se hacen en el paquete de análisis.
