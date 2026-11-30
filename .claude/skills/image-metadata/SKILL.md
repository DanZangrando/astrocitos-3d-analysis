---
name: image-metadata
description: "Cómo extraer de cada imagen la calibración, los canales y la adquisición, y cómo entregárselos al resto del pipeline. Usar antes de cualquier medición. La calibración nunca se asume."
---

# Metadatos de imagen: la fuente única de la calibración

## La regla
**Ninguna escala, canal o unidad se escribe a mano ni se copia de otro proyecto.** Sale de los metadatos de cada archivo, y puede cambiar entre series del mismo experimento.

## Qué extraer, por archivo
| Dato | Por qué importa |
|---|---|
| Tamaño de vóxel X, Y, Z y su unidad | Volumen, longitud y distancia |
| Ejes y forma, incluida una Z de tamaño 1 | Una imagen de un solo plano no admite medidas 3D |
| Número de planos y grosor del stack | La señal de una proyección máxima sube con el grosor: si difiere entre grupos, confunde la comparación |
| Offset y % de píxeles en 0 y en el máximo | Con recorte, la intensidad sólo sirve como índice relativo |
| Canales: láser, banda, detector, nombre | Identidad de cada canal; el orden puede cambiar |
| Dtype y fracción saturada | Intensidades comparables |
| Ganancia, potencia, promediado, pinhole, zoom | Si dos series se pueden comparar |
| Crudo, deconvolucionado o derivado | No se mezclan |
| Hash del archivo | Saber qué se analizó |

Marcador, anticuerpo y condición no suelen estar en el archivo: vienen del laboratorio y se registran como tales.

## Qué entregar
`metadata/image_metadata.json`, por archivo, escrito por `imaging-qc`:

```json
{"archivo.ome.tiff": {"sha256": "…", "axes": "CZYX", "shape": [3, 21, 2048, 2048],
  "voxel_um": {"x": null, "y": null, "z": null}, "voxel_source": "OME PhysicalSize",
  "channels": [{"index": 0, "role": "…", "laser_nm": null, "band_nm": null}],
  "status": "ok | falta | a confirmar", "notes": ""}}
```

## Cómo se usa
- Las funciones reciben el espaciado como argumento, **sin valor por defecto**.
- Si falta un dato o no tiene unidad: el análisis se detiene y se pregunta. Nunca se usa un valor "típico".
- Herramientas: `spacing` en scikit-image y Skan, `scale` en Napari, `anisotropy = dz/dxy` en Cellpose, y los metadatos OME en Nellie.
- Cada salida guarda en su procedencia de qué metadatos salió.

## El .lif (Leica), en la práctica
- Recorré **todas** las series con `liffile`, cada una en su propio `try`: una sola serie puede fallar (por ejemplo, `stride % bytes_inc != 0` en snapshots RGB) sin que falle el archivo.
- `image.dims`, `image.shape` y `image.coords` dan la forma y la escala. Las coordenadas están en metros: el vóxel es la diferencia entre dos consecutivas, y hay que multiplicar por 1e6.
- Distinguí stacks de snapshots: los snapshots tienen eje `S` (RGB), otro tamaño de píxel, y no se analizan.
- La cabecera XML (`xml_element`) trae láseres, bandas, ganancias, potencia, offset, pinhole, promediado, zoom y hora. Un archivo viejo o exportado puede no traerla: registralo como `falta`.
- El nombre de un colorante en la cabecera (`Leica/ALEXA 546`) es un preset del microscopio: no confirma el secundario.
- El objetivo puede figurar como `Dummy3`: buscá la NA en `FilterSetting` (`CTurret`) antes de darla por faltante.
- Las listas de ajustes: usá `LDM_Block_Sequential_List`, no `_Master`, que puede tener otros valores. `InDimension` puede estar desactualizado. Las series no secuenciales se leen de `FilterSetting`, y un canal se une a su secuencia por la LUT.
- Un snapshot ilegible se clasifica por el XML (`Unit="Pixel"`), porque no tiene `dims`.

## Qué mirar en Z
- **Paso Z por serie:** dentro de un mismo archivo puede cambiar. **Sentido de la Z:** una serie puede ir al revés, así que el índice de plano no siempre es la misma profundidad.
- **Definí el grosor:** N × dz o (N − 1) × dz.
- **Planos y grosor por grupo:** resumilos antes de analizar. Si difieren entre condiciones, una proyección máxima queda confundida con la condición.
- **Planos efectivos:** de qué planos sale el 1 % más brillante de la proyección. Indica si el stack entero aporta señal.
- **Correlación de grosor contra señal:** graficala, sin inferencia, antes de comparar grupos.
- **Series de un plano:** sin proyección ni medida 3D, y no se mezclan con stacks.
- **Hora de adquisición:** si las condiciones se intercalaron o se adquirieron por bloques. En bloques, el momento de la sesión queda confundido con la condición.
- **Corte del stack:** si el primer o el último plano aportan mucho de lo más brillante, el stack puede estar cortando la señal.

## Auditar las entradas de una corrida
- Un TIFF exportado puede tener varios canales: elegí el índice. Sin eso, parece desalineado.
- **Saturación:** un % bajo de 255 en la ROI puede ser una fracción grande de la máscara, y pesar mucho en una densidad integrada, que además queda como cota inferior.
- **Prueba de censura:** recortar la imagen a un valor menor es una prueba de sensibilidad, no el efecto real de la saturación. Otsu depende de la cola brillante.
- **Saturación en DAPI:** medir su efecto sobre los núcleos exige repetir la segmentación.
- **Z:** una máscara de núcleos salida de la proyección de una losa asegura algo de señal en la losa, no el pico. Medí el perfil en el stack completo.
