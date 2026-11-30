---
name: scikit-image-3d
description: "scikit-image 0.26.0 aplicado a volúmenes 3D anisotrópicos — regionprops con spacing, tensor de inercia y ejes 3D, label y conectividad, expand_labels, umbrales y esqueletización. Usar al trabajar con esta herramienta. No trae datos de ningún proyecto: la calibración sale siempre de la imagen."
---

# scikit-image en volúmenes 3D anisotrópicos

## Versión y fuentes
- `pinned: scikit-image==0.26.0`
- Código instalado: `.venv/lib/python3.12/site-packages/skimage/` (en particular `measure/_regionprops.py` y `measure/_moments.py`)

## Espaciado físico
- El espaciado **nunca es un valor fijo**: sale de los metadatos de cada imagen (skill `image-metadata`) y se pasa como argumento, sin valor por defecto. Puede cambiar entre series del mismo experimento.
- Orden de ejes **(Z, Y, X)**: `spacing=(dz, dy, dx)`.
- `regionprops(label, spacing=...)` y `regionprops_table(..., spacing=...)`:
  - `area` = número de vóxeles × producto del espaciado, o sea **µm³ en 3D**. `num_pixels` = número de vóxeles.
  - `centroid` y `coords_scaled` en µm; `coords` en índices.
  - Momentos e `inertia_tensor` también en unidades físicas.

## Tensor de inercia y ejes
- En 3D, `inertia_tensor_eigvals` son los autovalores del **tensor de inercia físico**, no de la covarianza. Para un
  elipsoide de semiejes a ≥ b ≥ c: λ = ((a²+b²)/5, (a²+c²)/5, (b²+c²)/5).
- Diámetros, como en `_regionprops.py` 0.26:
  `axis_major_length = sqrt(10·(λ0+λ1−λ2))`, `axis_minor_length = sqrt(10·(−λ0+λ1+λ2))`;
  el intermedio es `sqrt(10·(λ0−λ1+λ2))`.
- La fórmula `2·sqrt(5·λ)` **sólo vale en 2D o para la covarianza**. No la uses en 3D.

## Etiquetado y conectividad
- `measure.label(binary, connectivity=k)`: en 3D, `k=1` → 6 vecinos, `k=2` → 18, `k=3` (o `None`, el default) → 26.
- Nellie usa 26 vecinos: si comparás conteos entre motores con otra conectividad, tenelo en cuenta.

## `segmentation.expand_labels(label, distance, spacing)`
- Asigna a cada vóxel de fondo la etiqueta más cercana dentro de `distance`, sin pisar otras etiquetas. Con
  `spacing`, la distancia es **física** (µm).
- Hace una transformada de distancia sobre todo el volumen: en un campo grande son varios GB. Usala por
  recorte o por célula.

## `segmentation.watershed(..., compactness=c)`
- Con `compactness > 0` usa cuencas compactas: la prioridad suma `c ×` distancia al marcador **en píxeles**. Para que
  el parámetro sea físico, conviene fijarlo por µm y lo multiplica por el tamaño de píxel. Sin compacidad, en una meseta de la imagen el borde depende
  del orden de inundación.
- Las cuencas sobre el brillo siguen al brillo: una célula brillante absorbe a una vecina tenue pegada
  Si importa, usá una imagen que no dependa de la intensidad, como la densidad de ocupación.

## Umbrales y esqueleto
- `filters.threshold_otsu`, `threshold_li`, `threshold_yen` calculan un único umbral global sobre el array que
  reciben (el de Li es iterativo). Documentá sobre qué subconjunto se calcula: Nellie usa `[:, ::2, ::2]`.
- **`skeletonize` en 3D puede borrar objetos enteros sin avisar:** en 0.26, un prisma de sección par o un cubo dan esqueleto vacío, y en blobs aleatorios se perdió de 5 a 15 % de los objetos (hipótesis de un proyecto). Contá objetos antes y después.
- `morphology.skeletonize(volume)` en 3D usa el método de Lee y adelgaza sobre la **grilla de vóxeles**, sin
  considerar la anisotropía. Las longitudes se miden después con Skan usando el `spacing` (skill `skan`).

- Bajar el umbral bajo de una histéresis (`filters.apply_hysteresis_threshold` o equivalente) agrega longitud y también bucles. Medí bucles por longitud (ramas − nodos + objetos en el grafo de Skan, contra los huecos de fondo con conectividad 4), compará con un fantoma de bucles conocidos, y calculá a cuántas DE del fondo queda ese umbral en cada imagen. Un filtro de longitud después de la histéresis no es monótono: un objeto que engorda puede tener un esqueleto más corto y caer.

## Antes de afirmar algo
Escribí un test con un fantoma de geometría conocida (por ejemplo elipsoide, tubo y "T").

## Proyecciones
- Una proyección máxima sirve para ver estructura, no para medir intensidad: su valor sube con el grosor del stack. Para intensidad, usá media o suma de una losa de grosor fijo, menos el fondo medido.
- Si el stack tiene recorte en 0 (muchos vóxeles en 0), la intensidad sólo es un índice relativo.
- Un umbral automático por campo puede caer al ruido. Compará varios métodos y mirá el espectro.
- Esqueletizá antes de recortar por una ROI, o quitá su borde: un contorno recortado se vuelve la rama más larga.
