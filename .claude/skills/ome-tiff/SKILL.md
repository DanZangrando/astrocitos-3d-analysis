---
name: ome-tiff
description: "Lectura y escritura de OME-TIFF con tifffile 2026.10.15 (ejes, PhysicalSize, excitación por canal, escritura de máscaras) y el .lif de Leica con liffile 2026.10.14 (cabecera y exportación). Usar al trabajar con esta herramienta. No trae datos de ningún proyecto: la calibración sale siempre de la imagen."
---

# OME-TIFF y metadatos de adquisición

## Versión y fuentes
- `pinned: tifffile==2026.10.15`
- `pinned: liffile==2026.10.14` (lector del .lif, mismo autor que tifffile): https://github.com/cgohlke/liffile ;
  código instalado: `.venv/lib/python3.12/site-packages/liffile/liffile.py`
- Código instalado: `.venv/lib/python3.12/site-packages/tifffile/tifffile.py` (un solo archivo grande; buscá la función por nombre)
- Esquema OME: https://www.openmicroscopy.org/Schemas/OME/2016-06

## Lectura
- La calibración y los canales se leen con la skill `image-metadata`: nunca se asumen.
- El rol de un canal sale de su excitación o nombre, no de su posición.
- Para metadatos, leé la cabecera sin cargar píxeles.
- Los archivos deconvolucionados pueden ser float32 y no estar normalizados; no asumas el dtype.
- Los OME de Huygens **no se pueden mapear en memoria**: `tif.series[0].dataoffset` es `None` (páginas sin
  compresión, pero la serie no es contigua en el archivo). `tif.asarray()` lee todo. Para inspeccionar, leé páginas sueltas con `tif.pages[i].asarray()`; en la app, cacheá
  con límite de entradas.

## Escritura
- `tifffile.imwrite(path, data, metadata={"axes": "ZYX", "PhysicalSizeX": dx, "PhysicalSizeY": dy, "PhysicalSizeZ": dz})`:
  con extensión `.ome.tif`, escribe OME-XML.
- Arrays de forma (3, N, M) o (4, N, M) se interpretan como RGB/RGBA salvo que se pase `photometric="minisblack"`
  (avisa con un DeprecationWarning). Con pocos planos, en tests y recortes, pasá `photometric="minisblack"`.
- Guardá las etiquetas como `int32`.

## El .lif (Leica)
- `liffile.LifFile` abre el archivo; cada imagen tiene sus dimensiones y una cabecera XML con láseres, bandas, ganancias y promediado.
- Una pista puede sumar un detector de luz transmitida: descartá canales por lo que son, no por su posición.
- Las series de un solo plano pierden la Z al escribirlas: comprobá la forma al releer.
- Un control sirve para medir cruce sólo si se adquirió con los mismos láseres que las muestras.
