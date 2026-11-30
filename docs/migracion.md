# Migración de Streamlit a Next.js + FastAPI

Rama `claude/streamlit-to-nextjs-migration-02eb6d`. La app pasó a tres capas:

| Capa | Dónde | Qué tiene |
|---|---|---|
| Ciencia | `src/astrocitos/` | Los cálculos de `streamlit/ui/`, sin interfaz y con tests |
| API | `api/` | FastAPI: rutas finas que llaman al paquete, lanzan tareas y sirven vistas PNG |
| Interfaz | `web/` | Next.js 16 (App Router, `output: "export"`), Tailwind 4, estilo de la cátedra |

`./run_app.sh` levanta todo en `http://127.0.0.1:8766`. El entorno de Python se instala con `uv sync --locked` desde `uv.lock`. La app Streamlit se retiró: su código queda en la historia de git (la versión original está en el commit `3a69fbe` de `master`). Las rutas `streamlit/...` que se citan acá y en los docstrings de `src/astrocitos/` remiten a esa versión.

## La ciencia no cambió

- `segmentacion.py` (pasos 01 a 03) y `esqueleto_sholl.py` (paso 04) son copias de `streamlit/ui/pipeline.py` y
  `streamlit/ui/pipeline_2d_unified.py`: mismos algoritmos, mismos valores por defecto y mismos nombres de archivo.
  Único cambio: Cellpose se importa al usarlo, para que la app arranque sin él.
- `corrida.correr_preparado` es `runner.run_pipeline_for` con la carpeta de salida como argumento y un aviso de avance.
- Las versiones científicas de `pyproject.toml` son las de `requirements.txt` (numpy 2.2.6, scipy 1.16.1, scikit-image 0.25.2,
  skan 0.13.0, tifffile 2023.2.28, pandas 2.3.2, cellpose 4.0.6, torch 2.8.0).
- **Comprobado:** con el paquete, el paso 03 y el 04 sobre `Inmuno 26-07-23-CTL-1-2a` dan las mismas máscaras (igualdad
  exacta de los TIFF) y las mismas tablas (`03_nucleus_metrics.csv`, `skeletons/summary.csv`, `sholl_2d.csv`, `sholl_summary.csv`)
  que `data/processed`. El paso 04 está en `tests/test_ciencia.py`; el 03 tarda unos 3 minutos y corre con `ASTROCITOS_TEST_LENTO=1`.
  Cellpose (paso 02) no se volvió a correr: su salida depende de la GPU y de la versión del modelo.
- `streamlit/calibration.json` se copió a `config/parametros.json`, que es ahora el archivo de parámetros oficiales. Al retirar Streamlit quedó como único archivo de parámetros.
- El esquema de parámetros (`src/astrocitos/parametros.py`) usa las mismas claves que ese archivo, con los rangos de los controles de Streamlit.
  La interfaz se dibuja desde el esquema.

## Qué cambió en el uso

- **Calibrar no pisa la corrida oficial.** Una calibración corre sobre un preparado y escribe en `data/calibracion/<tarea>/<preparado>/`,
  tomando como entrada las salidas oficiales de los pasos anteriores. Antes, cada botón de Streamlit guardaba los parámetros en
  `calibration.json` y sobrescribía `data/processed`.
- **Guardar parámetros oficiales** es un botón aparte, con confirmación. La corrida oficial se recalcula desde la página Corrida.
- **Tareas largas fuera de la petición:** un proceso por tarea, con estado en `data/tareas/<id>.json`, de a una por vez (candado de archivo, por la GPU).
  Sobreviven a recargar la página; si el proceso muere, la tarea figura como interrumpida.
- **Procedencia:** cada salida nueva deja `procedencia.json` (parámetros, commit, hash de la imagen, versiones). Las salidas actuales de `data/processed` no la tienen.
- **Comparación entre grupos:** inferencia con el animal como unidad (`astrocitos.inferencia`). Ver abajo.

## Páginas

| Streamlit | App nueva | Notas |
|---|---|---|
| `Home.py` | `/` Inicio | Descripción, biomarcadores, estado por preparado. El inspector de `calibration.json` pasó a la página Corrida |
| `01_ Calibración y Visualización` | `/calibracion/` | Vóxel detectado contra el oficial, canales, vista por plano o proyección, Napari 3D |
| `02_ Umbral de Otsu y Segmentación con Cellpose` | `/nucleos/` | Máscaras sobre DAPI, calibración desde el paso 01 (necesita Cellpose) |
| `03_ Filtrado de Nucleos de Astrocitos` | `/filtrado/` | Embudo, histogramas de volumen y circularidad, tabla por núcleo, calibración desde el 03 |
| `04_ Esqueletización y Análisis Sholl 2D` | `/esqueleto/` | Esqueleto sobre la proyección, curvas de Sholl por célula, tablas, calibración desde el 04, Napari 2D con anillos |
| `05_ Análisis por Preparado` | `/preparado/` | Las seis capas sobre el mismo campo y plano, conteos, tablas, Napari 3D y 2D |
| `06_ Comparación entre Grupos` | `/comparacion/` | Inferencia por animal, sin tests sobre células (ver abajo) |
| "Recalcular por ámbito" (02 y 03) | `/corrida/` | Lotes por preparado, grupo o todos, con los parámetros oficiales |
| — | `/pipeline/` | Generada de `pipeline.yaml` (lo escribe `pipeline-architect`) |
| — | `/celulas/` | Qué se puede aprender de las 1328 células sin tomarlas como réplicas (`astrocitos.celulas`, ver abajo) |
| `ui/sidebar.py` | — | La barra lateral editaba la calibración con 0,38 µm por defecto en los tres ejes; no se portó (la escala se edita en Calibración) |

### Comparación entre grupos

El usuario confirmó el 2026-11-30 que cada carpeta `data/raw/<grupo>/<carpeta>` es un animal: 4 CTL y 3 hipoxia.
La página usa la inferencia por animal de `src/astrocitos/inferencia.py` (escrita por `biostatistics`, métodos en
`docs/estadistica/metodos.md` y auditoría en `docs/estadistica/auditoria.md`). Sale de `data/processed` sin reprocesar, y
reproduce la tabla entregada a la investigadora el 2026-11-30. La API la sirve en `GET /api/inferencia` (con
`?recalcular=true` ignora la caché `data/resultados/inferencia.json`). Ni la API ni Next calculan nada: muestran el dict.

La página muestra:

- **Diseño:** n de animales, preparados y células por grupo, preparados por tanda, los avisos del módulo y la procedencia (fecha, commit, huella de entradas).
- **Tabla de la familia de Holm (8 métricas):** media ± EE por grupo (n = animales), diferencia estimada con IC 95 % y en %, g de Hedges con IC,
  p de Welch, p de Holm, p de permutación exacta (35 asignaciones; mínimo 1/35) y si coincide con lo entregado el 30/11.
  Longitud total y AUC de Sholl figuran como principales propuestas, a posteriori y sin preregistro. Sin estrellas ni colores de significación.
- **Otras métricas:** descriptivas, con diferencia e IC, sin p.
- **Un punto por animal** sobre las células en gris, con la media del grupo ± EE entre animales. El módulo no da un IC por grupo
  (sólo el de la diferencia), así que la barra es ± EE y así se rotula.
- **Sholl:** curva de cada animal, media del grupo con su rango, y el modelo con curva aleatoria por animal (Wald χ², gl y p por permutación,
  df 4 y df 3). El p asintótico no se muestra.
- **PCA** descriptivo con los preparados de fondo, las cargas y el p de permutación de Hotelling.
- **Potencia:** d mínimo detectable con 4 contra 3 y animales por grupo para el efecto estimado.
- **Sensibilidad** (desplegable): mediana por preparado y modelo mixto con tanda, con sus advertencias de convergencia.
- **Métodos:** el texto de `docs/estadistica/metodos.md`, servido por `GET /api/documentos/metodos` (no hay copia).
- **Descargas:** el JSON completo, la tabla principal en CSV (`/api/inferencia/tabla.csv`) y las tablas por célula y preparado.

Los resúmenes descriptivos por nivel de la primera versión (`src/astrocitos/resumen.py`) siguen en la API y alimentan las células del gráfico
por animal. No se portaron de la página 06 la elección automática entre t, Welch y Mann-Whitney sobre células, la prueba punto a punto de
Sholl con FDR ni el PCA con T² paramétrico.

### Células

`src/astrocitos/celulas.py` (de `biostatistics`, `docs/estadistica/auditoria.md` §11) responde qué se puede hacer con las células
sin pseudorreplicar. La API lo sirve en `GET /api/celulas` (caché `data/resultados/celulas.json`, `?recalcular=true` la ignora) y
`GET /api/celulas/puntos?x=&y=` devuelve los valores crudos por célula de cada relación para dibujarlos. La página `/celulas/` muestra,
en este orden: la respuesta corta del módulo; el control negativo (pares de animales del mismo grupo comparados por células: 8 de 9
con p < 0,05 en longitud, contra 0,45 esperados); la función de desplazamiento por deciles (absoluta con IC o en %, y los deciles de
cada animal); los morfotipos con el corte declarado a ciegas; los componentes de varianza y el mapa de potencia animales × células
(efecto observado y d = 1); el bootstrap jerárquico como nota metodológica plegada; las relaciones dentro del animal; y la nota bayesiana.

Dos cosas que el módulo no da y la página no calcula: el IC de la diferencia en % por decil (sólo se muestra el de la diferencia absoluta)
y la ordenada al origen de cada animal en las relaciones, así que la recta de cada animal se informa como pendiente en una tabla y no
se dibuja sobre la dispersión.

En los gráficos por animal (Comparación y Células) cada animal tiene su nombre visible, al lado del punto o a la derecha de su curva,
y se resalta al pasar el cursor o al tocarlo. Así se ve, por ejemplo, que CTL 1-2 cae entre los hipóxicos y CTL 10-08 queda muy arriba.

## Posibles errores científicos encontrados (no se corrigieron)

1. **Parámetros sin efecto en la página 04.** `NUCLEUS_CONTACT_RADIUS_UM` y `PRUNING_MIN_VOXELS` se mostraban y guardaban, pero el paso 04 vigente
   (`pipeline_2d_unified.py`) no los lee: sólo los usaba `run_skeleton_2d_native_skan`, que ya no se llama. No hay poda de ramas cortas.
   `MAX_DILATION_ITERATIONS` y `GFAP_INTENSITY_THRESHOLD` de `calibration.json` tampoco los lee nadie. La app nueva los lista como "sin efecto".
2. **Uniones contadas como píxeles.** `n_junctions = sum(degrees > 2)` cuenta píxeles de grado mayor que 2, no uniones: un cruce suele ocupar varios
   píxeles. Infla `n_junctions` y desvía `ramification_index` (ramas / uniones) y `termination_index`, y depende de la resolución.
3. **Paso de Sholl menor que la diagonal del píxel.** Con `SHOLL_STEP_UM = 0,5` y píxel de 0,3788 µm (diagonal 0,536 µm), Skan avisa que su Sholl puede
   no ser exacto ("may not be accurate if the spacing between shells is smaller than the (diagonal) voxel spacing").
4. **La exclusión entre territorios no actúa.** `TERRITORY_EXCLUSION_UM = 0,1` se convierte en `int(0,1 / 0,3788) = 0` píxeles: no hay banda.
   Con un valor mayor, `binary_erosion` también erosionaría los territorios desde el borde de la imagen, no sólo entre vecinos.
5. **Dos proyecciones 2D de etiquetas distintas.** `03_gfap_filtered_mask_2d.tif` toma la etiqueta más frecuente en Z; `04_final_astrocytes_mask_2d.tif`
   pinta cada etiqueta entera y la de número mayor pisa a la menor donde se superponen. Un núcleo tapado queda recortado, y su centroide (centro del Sholl) se corre.
6. **Esqueletos no conectados al núcleo.** `filter_skeleton_by_nucleus_connectivity` devuelve el esqueleto entero si tiene una sola componente, aunque no
   toque el núcleo, y si ninguna lo toca se queda con la más cercana. Se pueden medir procesos que no salen del soma.
7. **Fondo de GFAP con señal.** El umbral del filtrado es media + N·desvío de GFAP fuera de la máscara de Otsu de DAPI, que incluye los procesos GFAP+.
   La referencia "fondo" sube con la densidad de GFAP del campo, que puede depender de la condición.
8. **Escala tecleada.** Los TIFF no traen tamaño de vóxel (ImageJ sin `spacing` ni unidad, sin OME). La escala oficial (z 1,0071 µm; y, x 0,3788 µm) es un
   valor escrito a mano para los 44 preparados, a confirmar contra los .lif (`imaging-qc`).
9. **Valores por defecto del código distintos de los oficiales.** Si falta una clave en el archivo de parámetros, el código usa otro valor sin avisar:
   `SHOLL_MIN_RADIUS_UM` 5 (oficial 0), `SHOLL_MAX_RADIUS_UM` y `MAX_RADIUS_FROM_NUCLEUS_UM` 100 (oficial 25), `GFAP_STD_DEV_THRESHOLD` 3 (0,6),
   `SHELL_RADIUS_UM` 2 (3), `MIN_VOLUME_UM3` 75 (40), `BORDER_FILTER_UM` 0 (40), `NUCLEUS_DIAMETER` 30 (40), `TERRITORY_EXCLUSION_UM` 1 (0,1), y `y`/`x` 0,3 o 1,0 según la función.
10. **Cellpose sin anisotropía.** El vóxel es 2,7 veces más largo en Z que en XY y no se pasa `anisotropy` a Cellpose 3D.
11. **"Esfericidad" es circularidad 2D** de la proyección del núcleo (`nucleus_sphericity`), con tope en 1.
12. **Radio crítico muestreado:** `critical_radius_um` es el primer radio del máximo de la curva cruda, sin ajuste; con paso 0,5 µm toma valores discretos.
13. (Interfaz) La página 05 abría el visor 3D pasando la máscara **2D** final como `--final`. El visor nuevo abre la máscara 3D.

## Pendientes después de retirar Streamlit

- Que alguien que usa la app recorra las páginas nuevas y apruebe el reemplazo.
- Que la investigadora revise la página de comparación contra lo que se le entregó el 30/11 (la app marca métrica por métrica si coincide).
- Correr un paso 02 (Cellpose) desde la app con GPU y revisar las máscaras (en esta migración sólo se comprobó que Cellpose 4.0.6 y torch se instalan y ven la GPU).
- Probar el botón "Abrir en Napari" con una persona mirando la pantalla (no se abrió una ventana en esta migración).
- Probar desde un clon limpio (`git clone` + `./run_app.sh`).
- Hecho: se borraron `streamlit/`, `requirements.txt` (reemplazado por `pyproject.toml` y `uv.lock`), `generate_report.py` y `test_pca.py` (scripts sueltos que importaban la app anterior y usaban el preparado como réplica).

## Otras notas

- Next quedó en 16.4.6 y no en la 16.4.4 de la skill `nextjs-fastapi`: con la 16.4.4, `next build` a veces termina con `SecurityFatalError`
  por avisos de seguridad de Next (de funciones de servidor que esta app, exportada estática, no usa). Con 16.4.6 compila y `npm audit` no marca nada.
- Tipos de TypeScript: `.venv/bin/python -m scripts.exportar_openapi && cd web && npm run tipos` regenera `web/src/lib/api-tipos.ts` desde el OpenAPI.
