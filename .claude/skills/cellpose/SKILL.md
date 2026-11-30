---
name: cellpose
description: "Cellpose 4.2.1.1 (Cellpose-SAM) para segmentar núcleos y células en 3D. Usar al trabajar con esta herramienta. No trae datos de ningún proyecto: la calibración sale siempre de la imagen."
---

# Cellpose 4

## Versión y fuentes
- `pinned: cellpose==4.2.1.1` (PyTorch `torch==2.14.1`)
- Documentación: https://cellpose.readthedocs.io/en/latest/ (no hay documentación de 4.2.1.1 en readthedocs).
  Código en el tag: https://github.com/MouseLand/cellpose/tree/v4.2.1.1
- Código instalado, que es la referencia: `.venv/lib/python3.12/site-packages/cellpose/models.py`

## API de Cellpose 4 (leída del código instalado)
- **No existe `models.Cellpose`** ni `model_type="nuclei"`: eso era la API de Cellpose ≤ 3.
- Modelo: `models.CellposeModel(gpu=True, pretrained_model="cpsam_v2")`, un modelo generalista (Cellpose-SAM).
- `CellposeModel.eval(x, channel_axis=None, z_axis=None, do_3D=False, anisotropy=None, diameter=None,
  flow_threshold=0.4, cellprob_threshold=0.0, flow3D_smooth=0, stitch_threshold=0.0, min_size=15,
  normalize=True, batch_size=8, ...)`
  - `channels=` sigue en la firma, pero no es la forma de indicar canales en 4.x. Usá `channel_axis` y `z_axis` explícitos.
  - 3D: `do_3D=True`, `z_axis=0`, `anisotropy = dz / dxy`, con el vóxel de cada imagen (skill `image-metadata`).
  - `flow3D_smooth > 0` ayuda si hay fragmentación en Z.
  - `min_size` está en vóxeles.


## Comprobar siempre
- Mirá las máscaras: núcleos partidos o dos núcleos en uno.
- Un núcleo o una célula tiene otro tamaño en cada muestra: el diámetro en píxeles sale del tamaño físico y del vóxel de esa imagen.
- Con un marcador filamentoso, sin citoplasma lleno, Cellpose-SAM puede contornear los huecos oscuros entre procesos como si fueran células. Medí el marcador del interior contra el del contorno, y usá un fantoma y una imagen sin objetos, antes de contar detecciones.
- Un núcleo segmentado no dice de qué célula es: si otro paso lo usa de origen de una célula, medí cuántos tienen el marcador de esa célula alrededor y mirá los que no.
- Bajar `cellprob_threshold` no siempre da más objetos: en imágenes ralas puede fundir máscaras y dar menos. Medilo.
- Cellpose puede no abarcar células muy extendidas en campos densos: comparalo con otro método antes de usarlo para territorios.
