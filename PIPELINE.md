# Pipeline: Morfología de astrocitos GFAP+ en hipoxia contra control

Generado desde `pipeline.yaml`, que manda. Cada paso depende de lo que recibe: los que no dependen entre sí pueden correr en paralelo.

## Pasos, en orden
1. **Recorte a 10 planos contiguos por GFAP** (agente `segmentation`): Stacks originales (fuera del repo) → TIFF de 10 planos (data/raw/{CTL,hip}/<carpeta>/*.tif)
   - scripts/preprocess_z_stacks.py, fuera de la app. Suma GFAP (índice 1, fijo) por plano y se queda con la ventana de 10 planos contiguos de mayor suma; si el stack ya tiene 10, sólo corrige los colores; si tiene menos, lo guarda igual. Recorta a 2 canales y escribe TIFF ImageJ ZCYX sin calibración. Su salida por defecto es data/raw_z_corrected: que haya reemplazado a data/raw se deduce de que los 44 TIFF tienen 10 planos, a confirmar.
   - Skills: scikit-image-3d, image-metadata
   - Se calibra: ventana (10 planos, fija en el código), canal para elegir (GFAP, índice 1, fijo)
   - Control (sin control): Elige los planos por la señal que después se mide, y el grosor queda en 10 planos sin importar el paso Z. No guarda qué planos eligió ni la calibración.
2. **Calibración global manual (página 01)** (agente `imaging-qc`): TIFF de 10 planos (data/raw/{CTL,hip}/<carpeta>/*.tif) → calibration.json
   - read_calibration_from_tiff lee OME-XML, el spacing ImageJ y las etiquetas de resolución de la imagen elegida, sólo como sugerencia. La persona escribe z, y y x a mano, y se guardan en config/parametros.json (antes streamlit/calibration.json), que usan todos los pasos y todos los preparados. La barra lateral también lo edita, con 0,38 µm por defecto en los tres ejes.
   - Skills: image-metadata, ome-tiff
   - Se calibra: z (1,0071 µm; por defecto 1,0 en el código), y y x (0,3788 µm; por defecto 0,3 en el código), DAPI_CHANNEL_INDEX (0), GFAP_CHANNEL_INDEX (1)
   - Control (sin control): Un valor tecleado para los 44, sin comparar contra la cabecera de cada .lif. La página avisa si Y o X valen 1,0, nada más.
3. **Proyección de GFAP (10 planos)**: GFAP → Máscara de GFAP y esqueleto por dominio (paso 04)
   - PROJECTION_2D_METHOD = max (la página 04 ofrece mean y sum). GFAP crudo, sin restar fondo. Escribe gfap_projection_2d.tif (float32).
4. **Otsu global en DAPI 3D (paso 01)** (agente `segmentation`): DAPI + calibration.json → 01_otsu_mask.tif
   - pipeline.run_otsu_and_save. threshold_otsu sobre todo el volumen DAPI del preparado; DAPI > umbral. Se usa para enmascarar la entrada de Cellpose y para definir el fondo de GFAP en el paso 03.
   - Skills: scikit-image-3d
   - Lee de los metadatos: canales
   - Control (sin control): La página 02 muestra la fracción de vóxeles sobre el umbral. Sin otra comprobación.
5. **Cellpose 3D en DAPI (paso 02)** (agente `segmentation`): DAPI + 01_otsu_mask.tif + calibration.json → 02_cellpose_mask.tif
   - pipeline.run_cellpose_and_save. DAPI con 0 fuera de la máscara de Otsu; CellposeModel con el modelo por defecto de la versión instalada (requirements dice cellpose 4.0.6), do_3D=True, z_axis=0, diameter=NUCLEUS_DIAMETER. No pasa anisotropía: Z (1,0071 µm) y XY (0,3788 µm) se tratan igual. Si falla la GPU, usa CPU.
   - Skills: cellpose
   - Lee de los metadatos: canales
   - Se calibra: NUCLEUS_DIAMETER (40 en calibration.json; 30 por defecto; la UI lo rotula en px), CELLPOSE_USE_GPU (true)
   - Control (sin control): Sin verdad de núcleos ni revisión. La página 02 informa el máximo label como número de núcleos.
6. **Filtro de candidatos por GFAP perinuclear y borde (paso 03a)** (agente `segmentation`): 02_cellpose_mask.tif + GFAP + 01_otsu_mask.tif + calibration.json → 03_gfap_filtered_mask.tif + 03_nucleus_metrics.csv
   - pipeline.run_filter_and_save. Fondo de GFAP = media y DE de los vóxeles de GFAP fuera de la máscara de Otsu de DAPI, por preparado. Umbral = media + k·DE. Por núcleo, cáscara = dilatación con un elipsoide de SHELL_RADIUS_UM (3, 8 y 8 vóxeles en Z, Y y X con la calibración actual) menos el núcleo, en 3D; incluye lo que haya alrededor, otros núcleos también. Es candidato si la media de GFAP en la cáscara supera el umbral y el centroide está a BORDER_FILTER_UM o más de los bordes XY. Los excluidos no se guardan como máscara, sólo como fila en el CSV.
   - Skills: scikit-image-3d
   - Lee de los metadatos: voxel, canales
   - Se calibra: SHELL_RADIUS_UM (3 µm usado; 2 por defecto), GFAP_STD_DEV_THRESHOLD (0,6 DE usado; 3 por defecto), BORDER_FILTER_UM (40 µm usado; 0 por defecto en el código, SHOLL_MAX_RADIUS_UM o 40 en la UI), PROJECTION_2D_METHOD (max, para la vista 2D)
   - Control (sin control): Sin revisión de candidatos ni ciego a la condición. En los CSV de data/processed (sin params.json que diga con qué corrió): 14116 núcleos y 1636 candidatos en 44 preparados; el candidato más cercano a un borde está a 40,01 µm, coherente con 40.
7. **Filtro por volumen nuclear (paso 03b)** (agente `segmentation`): 03_gfap_filtered_mask.tif + calibration.json → 04_final_astrocytes_mask.tif
   - pipeline.run_size_filter_and_save. Quedan los candidatos con vóxeles × z·y·x ≥ MIN_VOLUME_UM3 (unos 277 vóxeles con la calibración actual).
   - Skills: scikit-image-3d
   - Lee de los metadatos: voxel
   - Se calibra: MIN_VOLUME_UM3 (40 µm³ usado; 75 por defecto)
   - Control (sin control): En los CSV actuales, 308 de los 1636 candidatos tienen menos de 40 µm³ y 1328 quedan; el menor volumen con esqueleto es 40,3 µm³, coherente con 40.
8. **Proyección de la máscara final a 2D**: 04_final_astrocytes_mask.tif → 04_final_astrocytes_mask_2d.tif
   - pipeline_2d_unified.project_mask_labels_2d. Cada label ocupa los píxeles donde aparece en algún plano; si dos se superponen, gana el último label. Escribe 04_final_astrocytes_mask_2d.tif.
9. **Territorios Voronoi 2D y radio máximo (paso 04)** (agente `quantification`): 04_final_astrocytes_mask_2d.tif + calibration.json → Dominio por célula (en memoria)
   - compute_voronoi_territories_2d. Cada píxel va al centroide nuclear más cercano, en µm, entre los astrocitos finales: los núcleos excluidos no limitan territorios. La separación se aplica como erosión de int(TERRITORY_EXCLUSION_UM / 0,3788) píxeles, que con 0,1 µm es 0: no hay separación. Con una sola célula, el territorio es toda la imagen. El dominio es el territorio ∩ un círculo de MAX_RADIUS_FROM_NUCLEUS_UM alrededor del centroide. No se guarda.
   - Skills: scikit-image-3d, scipy-stats-y-espacial
   - Lee de los metadatos: voxel
   - Se calibra: TERRITORY_EXCLUSION_UM (0,1 µm usado; 1 por defecto), MAX_RADIUS_FROM_NUCLEUS_UM (25 µm usado; 100 por defecto)
   - Control (sin control): Sin comprobación.
10. **Máscara de GFAP y esqueleto por dominio (paso 04)** (agente `quantification`): Dominio por célula (en memoria) + Proyección de GFAP (10 planos) + 04_final_astrocytes_mask_2d.tif + calibration.json → 05_skeleton_labels_2d.tif
   - run_unified_2d_skeleton_and_sholl. GFAP proyectado dentro del dominio; Otsu sobre los píxeles del dominio (percentil 75 si falla; la célula se salta si la DE es 0). Si CONNECT_SKELETON_FRAGMENTS, dilatación y cierre con un disco de int(CONNECTION_RADIUS_UM / 0,3788) píxeles (1 con 0,5 µm) y vuelta al dominio. skeletonize 2D. Quedan los componentes (conectividad 8) que tocan el núcleo; si ninguno lo toca, el más cercano al centroide. No hay poda: NUCLEUS_CONTACT_RADIUS_UM y PRUNING_MIN_VOXELS se guardan desde la página 04 pero sólo los lee run_skeleton_2d_native_skan, que el runner no llama.
   - Skills: skan, scikit-image-3d
   - Lee de los metadatos: voxel
   - Se calibra: CONNECT_SKELETON_FRAGMENTS (true), CONNECTION_RADIUS_UM (0,5 µm), umbral (Otsu por dominio, fijo en el código)
   - Control (sin control): Sin fantoma ni trazado manual. La página 04 abre napari con la proyección y los esqueletos para mirarlos.
11. **Métricas del esqueleto con Skan (paso 04)** (agente `quantification`): 05_skeleton_labels_2d.tif + 04_final_astrocytes_mask_2d.tif + Dominio por célula (en memoria) + calibration.json → skeletons/summary.csv
   - skan.Skeleton con spacing (y, x) y summarize por célula. n_endpoints cuenta píxeles de grado 1 y n_junctions píxeles de grado mayor que 2 (un cruce puede sumar varios). Tortuosidad por rama = branch-distance / euclidean-distance. skeleton_length_um es píxeles × √(y·x), aproximada; total_branch_length_um es la de Skan. Escribe skeletons/summary.csv.
   - Skills: skan
   - Lee de los metadatos: voxel
   - Control (sin control): Sin caso analítico. En los CSV actuales, 135 de 1328 células tienen más de un componente (n_connected_components de 2 a 4).
12. **Sholl 2D con Skan (paso 04)** (agente `quantification`): 05_skeleton_labels_2d.tif + 04_final_astrocytes_mask_2d.tif + calibration.json → sholl_2d_native.csv + sholl_summary.csv
   - skan.sholl_analysis centrado en el centroide del núcleo 2D, con radios de SHOLL_MIN_RADIUS_UM a SHOLL_MAX_RADIUS_UM cada SHOLL_STEP_UM (0 a 25 cada 0,5: 51 radios, incluido 0). Escribe sholl_2d.csv y una copia idéntica, sholl_2d_native.csv, que es la que lee la página 06. Después, por célula, sholl_summary.csv: critical_radius_um es el radio del máximo muestreado (el primero si hay empate), peak_intersections ese máximo y auc la integral trapezoidal de 0 a 25. Guarda sholl_rings.json (y una copia) para dibujar los anillos.
   - Skills: sholl-analysis, skan
   - Lee de los metadatos: voxel
   - Se calibra: SHOLL_MIN_RADIUS_UM (0 µm usado; 5 por defecto), SHOLL_MAX_RADIUS_UM (25 µm usado; 100 por defecto), SHOLL_STEP_UM (0,5 µm usado; 2 por defecto)
   - Control (sin control): Sin comparación con SNT ni con el plugin de Fiji. Los radios de los CSV actuales (0 a 25 cada 0,5) coinciden con calibration.json. El dominio corta en 25 µm, el mismo radio máximo de Sholl.
13. **Curvas de Sholl, punto a punto, LME y AUC (página 06)** (agente `biostatistics`): sholl_2d_native.csv → Resultados de curvas (en pantalla)
   - Tres análisis sobre sholl_2d_native.csv. Punto a punto: por radio, con el nivel del selector (carpeta, media de sus células en ese radio; o célula), Shapiro en cada grupo y Welch si ambos son normales, si no Mann-Whitney; se saltan los radios con menos de 3 por grupo o sin varianza; FDR de Benjamini-Hochberg sobre los radios probados. LME: statsmodels mixedlm intersections ~ group * radius_um, con intercepto aleatorio por carpeta, siempre sobre todas las filas célula × radio, sin importar el selector; el radio entra lineal y ni el preparado ni la célula tienen término propio. AUC: con carpeta, la integral trapezoidal de la curva media de cada carpeta (n = 4 contra 3); con célula, la de cada célula; después, el mismo test que el nodo anterior.
   - Skills: scipy-stats-y-espacial, sholl-analysis
   - Se calibra: nivel (carpeta o célula; carpeta por defecto), alfa (0,05, fijo)
   - Control (sin control): Sin auditar. Lo revisa biostatistics.
14. **Fusión por célula y media por carpeta (página 06)** (agente `biostatistics`): skeletons/summary.csv + sholl_summary.csv + 03_nucleus_metrics.csv → Tabla por célula (df_plot) + Tabla por carpeta (df_stats)
   - load_all_metrics. Por cada TIFF: group por la ruta, prepared = grupo-stem e individual = nombre de la carpeta padre. Une summary.csv con sholl_summary.csv y con las filas de candidatos de 03_nucleus_metrics.csv, por label, prepared, group e individual (left join): df_plot, una fila por célula. df_stats es la media de todas las células de cada carpeta, sin pasar por el preparado, en 21 columnas: 7 filas, 4 CTL y 3 hipoxia. En los CSV actuales hay 714 células CTL y 614 de hipoxia. generate_report.py, fuera de la app, agrega distinto (mediana por preparado) y no es este nodo.
   - Skills: scipy-stats-y-espacial
   - Control (sin control): Sin tests. Las tablas se descargan como metricas_por_celula y metricas_por_individuo.
15. **Test por métrica, CTL contra hipoxia (página 06)** (agente `biostatistics`): Tabla por célula (df_plot) + Tabla por carpeta (df_stats) → Resultado por métrica (en pantalla)
   - run_comparison_test sobre la métrica elegida entre 13 (Sholl, topología, volumen nuclear). El nivel lo elige un selector. Con "Por Individuo (Animal)", por defecto, cada carpeta es una observación (4 contra 3). Con "Por Célula (Individual)", cada célula es una observación (714 contra 614). El preparado no se ofrece como nivel. Pide al menos 3 por grupo. Shapiro-Wilk en cada grupo (α 0,05); si los dos son normales, Levene y t de Student o de Welch; si no, U de Mann-Whitney a dos colas. Siempre calcula también el t de Student como referencia. Sin corrección entre métricas.
   - Skills: scipy-stats-y-espacial
   - Se calibra: nivel (carpeta o célula; carpeta por defecto), métrica, alfa (0,05, fijo)
   - Control (sin control): Sin auditar. Lo revisa biostatistics.
16. **PCA y T² de Hotelling (página 06)** (agente `biostatistics`): Tabla por célula (df_plot) + Tabla por carpeta (df_stats) → PCA (en pantalla)
   - StandardScaler y PCA de 2 componentes, ajustado con los dos grupos juntos, sobre la tabla por carpeta (7 filas, por defecto) o por célula. Variables por defecto: total_branch_length_um, n_endpoints, mean_branch_length_um, tortuosity_mean, critical_radius_um, peak_intersections y nucleus_volume_um3; descarta filas con NaN. pingouin.multivariate_ttest compara PC1 y PC2 entre grupos, con al menos 3 por grupo. Dibuja elipses del 95 % y las cargas.
   - Skills: scipy-stats-y-espacial
   - Se calibra: nivel (carpeta o célula; carpeta por defecto), variables
   - Control (sin control): Sin auditar. Lo revisa biostatistics.

## Medidas

| Medida | Se obtiene de | Descripción |
|---|---|---|
| Volumen nuclear | 02_cellpose_mask.tif + 03_nucleus_metrics.csv | nucleus_volume_um3: vóxeles de Cellpose × z·y·x, en µm³ |
| Circularidad nuclear | 03_nucleus_metrics.csv | nucleus_sphericity: 4π·área/perímetro² de la MIP del núcleo, en 2D y tope 1, aunque se llame esfericidad |
| GFAP en la cáscara perinuclear | GFAP + 03_nucleus_metrics.csv | shell_gfap_mean: media cruda de GFAP en la cáscara 3D; decide el candidato y no se compara entre grupos |
| Longitud total del esqueleto | 05_skeleton_labels_2d.tif + skeletons/summary.csv | total_branch_length_um: suma de branch-distance de Skan, en µm. skeleton_length_um es la aproximación por píxeles |
| Número de ramas | skeletons/summary.csv | n_branches: filas de summarize |
| Número de extremos | skeletons/summary.csv | n_endpoints: píxeles de grado 1 |
| Número de uniones | skeletons/summary.csv | n_junctions: píxeles de grado mayor que 2 |
| Longitud media de rama | skeletons/summary.csv | mean_branch_length_um: longitud total / ramas. También mediana, cuartiles, DE y CV de las ramas |
| Tortuosidad | skeletons/summary.csv | tortuosity_mean, _max y _std de branch-distance / euclidean-distance por rama |
| Índices de ramificación y terminación | skeletons/summary.csv | ramification_index = ramas / max(uniones, 1); termination_index = extremos / uniones |
| Componentes del esqueleto | skeletons/summary.csv | n_connected_components: skeleton-id distintos tras el filtro de conexión al núcleo |
| Área nuclear y del territorio | 04_final_astrocytes_mask_2d.tif + Dominio por célula (en memoria) + skeletons/summary.csv | nuclear_area_um2 en 2D y territory_area_um2 del Voronoi sin el círculo; no se comparan en la página 06 |
| Perfil de Sholl | sholl_2d_native.csv | Intersecciones N(r) de 0 a 25 µm cada 0,5, centradas en el núcleo 2D |
| Pico de intersecciones | sholl_summary.csv | peak_intersections: máximo muestreado de N(r) |
| Radio del pico | sholl_summary.csv | critical_radius_um: r del máximo muestreado, sin ajuste de polinomio |
| Área bajo la curva de Sholl | sholl_summary.csv | auc: integral trapezoidal de N(r) de 0 a 25 µm. En la página 06 también se recalcula por carpeta sobre la curva media |

## Supervisión
- `pipeline-architect`, al diseñar o cambiar el método: Pasos, agentes y controles que faltan
- `methods-evidence-reviewer`, antes de ejecutar y al cambiar un método: Que cada paso sea riguroso según la literatura, con fuentes verificadas
- `protocol-auditor`, en cada entrega entre pasos: Que se siga el pipeline, con escalas de los metadatos y controles primero
- `scientific-reviewer`, antes de aceptar una conclusión: Si la conclusión se sostiene, con cifras recalculadas
