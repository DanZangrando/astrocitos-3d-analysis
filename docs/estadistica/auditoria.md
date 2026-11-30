# Auditoría estadística: comparación CTL contra hipoxia

Fecha: 2026-11-30. Alcance: `streamlit/pages/06_ Comparación entre Grupos.py`, `generate_report.py`,
`informe_resultados.md`, `paper/results/results.md` y `paper/methodology/methodology.md`, contra las tablas de
`data/processed` (corrida del commit `e6f7b98`, 2026-03-20, la última que tocó `data/processed`).
Todas las cifras de este documento se recalcularon con los scripts de `docs/estadistica/scripts/` (salidas en
`scripts/salidas/`). No se modificó la app.

**Conclusión breve.** Hubo pseudorreplicación. Con las tablas actuales, ninguna diferencia entre grupos es
estadísticamente distinguible si la unidad de réplica es la carpeta (4 contra 3). La dirección del efecto es
consistente: en hipoxia hay menos longitud, menos AUC de Sholl, menor radio crítico y menos nodos, alrededor de un 30 %
menos. Pero los IC 95 % incluyen el cero y el diseño no tiene potencia para afirmarlo. Los p < 0,05 del informe salen de
tratar 44 imágenes como 44 animales. Los del paper salen además de una tabla con 23 imágenes duplicadas.

> **Actualización 2026-11-30: unidad experimental confirmada.** El usuario confirmó que **cada carpeta de `data/raw` es
> un animal**: n = 4 CTL contra 3 hipoxia. Preparados y células son submuestras. La pregunta abierta de §6 queda resuelta
> en la lectura A. Donde este documento dice "carpeta", léase "animal".
>
> La inferencia correcta está implementada en `src/astrocitos/inferencia.py`, con tests en `tests/test_inferencia.py`,
> y reproduce el análisis por animal que se entregó a la investigadora el 2026-11-30. Los resultados están en §9, la
> concordancia con lo entregado en §10 y el texto de métodos en `docs/estadistica/metodos.md`.
>
> La agregación principal es ahora **la media de todas las células de cada animal**, la del análisis entregado. La
> mediana por preparado → media por animal, que se usó en §3, queda como sensibilidad (§10).

---

## 1. Jerarquía de los datos

```
grupo (CTL, Hipoxia)
└── carpeta  data/raw/{CTL,hip}/<carpeta>/   ← ¿animal o camada? (sin resolver, ver §6)
    ├── tanda de inmunomarcación (26-07-23 / 01-08-23), CRUZADA con la carpeta
    └── preparado = una imagen .tif (letras a-d dentro de cada tanda)
        └── célula (astrocito con esqueleto y Sholl)
            └── radio de Sholl (51 radios, 0-25 µm cada 0,5 µm)
```

| Nivel | CTL | Hipoxia | Fuente |
|---|---|---|---|
| Carpetas | 4 | 3 | `data/raw` |
| Preparados (imágenes) | 23 | 21 | `data/raw`, todos con salida en `data/processed` |
| Células con esqueleto y Sholl | 714 | 614 | `skeletons/summary.csv` ⋈ `sholl_summary.csv` (1328/1328 cruzan por `label`) |
| Filas célula × radio | 36 414 | 31 314 | `sholl_2d_native.csv` (67 728 filas en total) |
| Núcleos candidatos a astrocito | 1636 en total | | `03_nucleus_metrics.csv`; 308 no llegan a esqueleto, por el filtro de bordes |

Preparados por carpeta y tanda (células entre paréntesis):

| Grupo | Carpeta | 26-07-23 | 01-08-23 | sin tanda | Total prep. | Células |
|---|---|---|---|---|---|---|
| CTL | CTL 1-2 | 4 (169) | 3 (113) | – | 7 | 282 |
| CTL | CTL 10-08 | 2 (70) | 2 (69) | – | 4 | 139 |
| CTL | CTL 25-1 | 3 (84) | – | 2 (17) | 5 | 101 |
| CTL | CTL 27-04 | 3 (93) | 4 (99) | – | 7 | 192 |
| Hip | hip 21-09 | 3 (72) | 4 (87) | – | 7 | 159 |
| Hip | hip 27-07 | 4 (145) | 2 (75) | – | 6 | 220 |
| Hip | hip 4-8 | 4 (152) | 4 (83) | – | 8 | 235 |

- Hay entre 5 y 84 células por preparado, con mediana de 30 en CTL y 28 en hipoxia.
- `ctl 2501` y `ctl 2501 b` no traen la tanda en el nombre: son la única celda "sin tanda" y tienen pocas células (12 y 5).
- La tanda **no** es un nivel por encima de la carpeta. Está cruzada con ella: seis de las siete carpetas tienen imágenes
  de las dos tandas, y por grupo el reparto es parejo (CTL 12/9/2, hipoxia 11/10/0). Por eso no confunde al grupo,
  pero sí agrega variación dentro de la carpeta (§3).
- Hay letras que se repiten entre tandas (por ejemplo, `CTL-10-8b` del 26-07 y `ctl 1008 b` del 01-08). Los archivos
  no son idénticos byte a byte (verificado con md5), pero no se puede saber desde los datos si son el mismo corte
  remarcado, otro corte del mismo animal u otro campo.

## 2. Problemas encontrados

| # | Dónde | Problema | Consecuencia |
|---|---|---|---|
| P1 | `informe_resultados.md` l. 51, 61; `paper/methodology/methodology.md` l. 155; `generate_report.py` l. 94 | El preparado (imagen) se trata como animal: "Preparado Individual (Animal) … N=23 (Control) y N=21 (Hipoxia)". | Las 44 imágenes provienen de 7 carpetas, y los gl y los p se calculan con 42 gl en vez de 5. Todos los p del informe son anticonservadores (tabla §3). |
| P2 | `paper/results/results.md` l. 10, 23; `generate_report.py` l. 151-160 | El paper usa N=37/29 preparados y F(1,63). La tabla salió del commit `37b8c0e` (2026-01-14), antes de `91b877e`/`e8008ae`, donde se "borraron duplicados". En `37b8c0e` había 66 imágenes con **23 pares idénticos byte a byte** (mismo blob de git, por ejemplo `Inmuno 26-07-23-hip-4-8d.tif` y `Inmuno 26-07-23.lif - hip 4-8 d.tif`): 43 imágenes distintas contadas como 66. | Las cifras del paper no son reproducibles con los datos actuales y combinan duplicación con pseudorreplicación. El pipeline cambió después (Sholl en `4137eca`, `87a02d6` y `e6f7b98`). |
| P3 | Página 06, l. 375, 383, 395, 403 (`individual = p.parent.name`); l. 506, 589, 606-614 | La carpeta se rotula "Individuo (Animal)". Si la hipoxia perinatal se aplicó a la madre o a la camada, la unidad experimental sería la camada, y eso no se puede ver desde los datos. | La etiqueta da por resuelta una pregunta de diseño abierta (§6). |
| P4 | Página 06, l. 606-614, 626-628, 705-715, 963-971 | Cada análisis ofrece la opción "Por Célula (Individual)" y corre el test con n = 714/614. | Con células como réplicas, 17 de 21 métricas dan p < 0,05 (17 siguen tras BH). Con carpeta como unidad, ninguna. |
| P5 | Página 06, l. 296-312, 795-804 | `mixedlm("intersections ~ group * radius_um", groups=individual)` se ajusta siempre sobre células × radio (l. 804 pasa `df_sholl_curves` sin importar el nivel elegido). Tiene sólo intercepto aleatorio por carpeta, sin preparado ni célula anidados, sin pendiente aleatoria y con radio lineal. El texto lo llama "estándar de oro" que "corrige la pseudoreplicación" (l. 798). | La interacción se contrasta contra 67 728 residuos supuestamente independientes: SE = 0,003 y p < 0,001. Si se respeta la jerarquía, el mismo término da p = 0,30 (§4). Las 51 mediciones de una misma célula están correlacionadas, y la pendiente varía entre preparados y carpetas. |
| P6 | Página 06, l. 223-293, 724 | Test punto a punto + FDR. "Por célula" trata cada célula como réplica en cada radio. | 49 de 49 radios salen significativos por célula y 0 de 49 por carpeta. La FDR corrige multiplicidad, no pseudorreplicación. |
| P7 | Página 06, l. 36-121, 245-272; `generate_report.py` l. 102-114; informe l. 52-55 | El test se elige con Shapiro/Levene previos ("pretest"). Con n = 3-4 Shapiro no tiene potencia; con n = 700 rechaza siempre. | El procedimiento en dos pasos no controla el error tipo I. Además, el test cambia de métrica a métrica (Student, Welch o MW), y con 4 contra 3 cae en Student con varianzas "iguales" casi siempre. |
| P8 | Página 06, l. 457-480 (21 métricas); informe §5 | Hay 21 métricas, más el Sholl, el AUC y el PCA, sin corrección múltiple ni métrica principal declarada. El informe además lee 0,05 < p < 0,10 como "tendencia" (l. 55). | A nivel preparado hay 8 de 21 métricas con p < 0,05 y **0 tras BH**. |
| P9 | Página 06, l. 480 | El nivel "Por Individuo" promedia **células** por carpeta, así que pesa más a los preparados con más células (5 a 84). | Las estimaciones cambian respecto de la media de medianas por preparado: por ejemplo, la longitud de CTL da 97,8 contra 79,2 µm. Con este nivel aparecen 2 "significativas" espurias (`n_connected_components` p = 0,002 y `branch_length_cv` p = 0,034, con Student y 4 contra 3) que desaparecen con medianas por preparado (p = 1,00 y 0,25). |
| P10 | Página 06, l. 1049-1062, 1159; informe l. 56, 97 | Hotelling T² sobre PC1 y PC2 con preparados como réplicas, presentado como "segregación global sólida". | Se reproduce el informe exacto (T² = 7,58, p = 0,033, n = 23/21). Por carpeta da F(2,4) = 2,17, p = 0,23. Además, PC1 explica entre el 92 y el 98 %: las cuatro variables son prácticamente una sola (tamaño), así que no hay evidencia "multivariada" adicional. |
| P11 | Informe l. 79 | El AUC del informe dice "Mediana" pero es la **media** de células por preparado (se reproduce exacto: 53,50/40,43, t = 2,576). La mediana por preparado da 48,25/30,75, t = 2,460, p = 0,019. | La agregación es inconsistente con la declarada en l. 51. |
| P12 | Paper l. 9-10; `generate_report.py` l. 154 | La ANOVA mixta con radio como factor de 51 niveles informa la interacción sin corrección de esfericidad. Con los datos actuales ε de GG vale 0,044 (sujeto = preparado). | Interacción: p sin corregir 1,7·10⁻⁸ → p GG = 0,077 aun con preparados como réplicas. Con sujeto = carpeta: p GG = 0,27. |
| P13 | `skeletons/summary.csv` (`n_connected_components`) contra informe l. 37 | El informe dice que se conserva "únicamente" la componente conectada al núcleo, pero hay células con `n_connected_components` > 1 (media de 1,09 en CTL). | Es una inconsistencia del pipeline, no de la estadística. Hay que revisarla antes de usar esa métrica. |

## 3. Cifras recalculadas por nivel

La diferencia es Hipoxia − CTL en unidades de la métrica, con IC 95 %. El % es relativo a CTL en ese mismo nivel.

- **Célula**: todas las células como réplicas. El test es el que elige la app (MW en todos estos casos) y el IC es de Welch.
- **Preparado**: mediana por imagen, 23 contra 21, con la lógica de `generate_report.py`/informe.
- **Carpeta**: media de las medianas por preparado, 4 contra 3. Para p se usan Welch y la permutación exacta (35 asignaciones posibles).
- **Mixto**: modelo por célula `y ~ grupo + tanda`, con intercepto aleatorio por carpeta y preparado anidado como
  componente de varianza (REML). El IC y el p usan *t* con 5 gl (7 carpetas − 2), porque el *z* de statsmodels es
  anticonservador con 7 conglomerados.

| Métrica | Célula (714/614) | Preparado (23/21) | Carpeta (4/3) | Mixto anidado + tanda |
|---|---|---|---|---|
| Longitud total (µm) | −27,0 [−34,1; −19,8], −30 %, p = 2·10⁻¹⁰ | −21,7 [−39,3; −4,0], −29 %, **p = 0,018** (informe: t = 2,497, p = 0,018 ✓) | −26,3 [−68,8; +16,2], −33 %, Welch p = 0,17, perm. p = 0,17 | −35,0 [−81,7; +11,8], p = 0,11 |
| AUC de Sholl | −18,1 [−22,7; −13,5], −30 %, p = 1·10⁻¹¹ | −14,8 [−27,0; −2,6], −29 %, **p = 0,019** (informe con medias: p = 0,014) | −17,9 [−47,0; +11,1], −34 %, Welch p = 0,17, perm. p = 0,17 | −23,3 [−54,1; +7,4], p = 0,11 |
| Radio crítico (µm) | −1,26 [−1,70; −0,81], −19 %, p = 3·10⁻⁵ | −1,31 [−2,38; −0,24], −22 %, MW p = 0,066 (informe ✓) | −1,57 [−4,08; +0,94], −25 %, Welch p = 0,15, perm. p = 0,11 | −1,79 [−3,96; +0,38], p = 0,087 |
| Índice de ramificación | +0,039 [−0,006; +0,084], +2 %, p = 2·10⁻⁵ | +0,059 [−0,038; +0,155], +3 %, **MW p = 0,044** (informe ✓) | +0,064 [−0,124; +0,251], +3 %, Welch p = 0,42, perm. p = 0,34 | +0,079 [−0,099; +0,257], p = 0,31 |
| N.º de nodos (`n_junctions`) | −4,0 [−5,2; −2,8], −31 %, p = 2·10⁻⁷ | −2,9 [−5,5; −0,3], −30 %, **p = 0,031** (informe ✓) | −3,5 [−9,6; +2,6], −34 %, Welch p = 0,18, perm. p = 0,23 | −5,3 [−14,0; +3,3], p = 0,17 |
| N.º de ramas | −6,7 [−8,8; −4,6], p = 6·10⁻⁷ | −5,1 [−9,9; −0,4], MW p = 0,088 (informe ✓) | −6,3 [−17,1; +4,6], perm. p = 0,20 | −9,0 [−22,6; +4,7], p = 0,15 |
| Tortuosidad media | +0,005 [−0,006; +0,017], p = 0,89 | −0,002 [−0,006; +0,003], p = 0,54 (informe ✓) | −0,001 [−0,014; +0,012], perm. p = 0,89 | +0,006 [−0,012; +0,025], p = 0,44 |

Correlación intraclase del modelo mixto (proporción de la varianza entre células):

| Métrica | Entre carpetas | Entre preparados dentro de carpeta |
|---|---|---|
| Longitud | 0,10 | 0,11 |
| AUC | 0,10 | 0,11 |
| Radio crítico | 0,05 | 0,05 |
| Índice de ramificación | 0,04 | 0,02 |
| Nodos | 0,12 | 0,11 |

Con unas 30 células por preparado y un ICC de preparado ≈ 0,11, cada preparado aporta del orden de 7 células
"efectivas", no 30. Además, las células no informan sobre la variación entre carpetas, que es la que importa para el grupo.

**La tanda pesa.** Dentro de la carpeta, las imágenes de la tanda 26-07-23 tienen +18,6 µm de longitud respecto de la
01-08-23 (p = 0,02), +12,9 de AUC (p = 0,014) y +1,0 µm de radio crítico (p = 0,009). Las dos imágenes "sin tanda" de
CTL 25-1 son muy bajas (−52 µm). Como las tandas están repartidas de forma pareja entre grupos, no fabrican el
efecto de grupo. Pero hay que modelarlas: al incluirlas, la estimación del grupo crece un poco y el p baja algo,
sin cruzar 0,05 con gl honestos. Con 5 gl, el mixto queda prácticamente igual que la comparación por carpeta.

Medias por carpeta (media de las medianas por preparado):

| Carpeta | Longitud (µm) | AUC | Radio crítico | Índ. ramif. | Nodos |
|---|---|---|---|---|---|
| CTL 1-2 | 58,4 | 38,3 | 4,82 | 2,00 | 7,4 |
| CTL 10-08 | 120,3 | 80,9 | 8,63 | 1,88 | 16,3 |
| CTL 25-1 | 64,5 | 43,1 | 5,85 | 2,14 | 8,2 |
| CTL 27-04 | 73,5 | 49,4 | 5,86 | 2,02 | 9,7 |
| hip 21-09 | 40,2 | 26,7 | 4,29 | 2,17 | 5,1 |
| hip 27-07 | 54,1 | 35,5 | 4,96 | 2,02 | 7,2 |
| hip 4-8 | 64,4 | 42,9 | 4,91 | 2,03 | 8,3 |

Los grupos se superponen: hip 4-8 (64,4) es igual a CTL 25-1 (64,5) y mayor que CTL 1-2 (58,4). Buena parte de la
diferencia de medias la aporta una sola carpeta, CTL 10-08.

### Multiplicidad (21 métricas de la página 06)

| Nivel | p < 0,05 | Tras BH |
|---|---|---|
| Célula | 17 | 17 |
| Preparado | 8 | **0** |
| Carpeta (app: media de células) | 2 (`n_connected_components`, `branch_length_cv`) | 1 |
| Carpeta (media de medianas) | 0 | 0 |

### Qué se puede inferir con 4 contra 3

- **Mann-Whitney exacto**: hay C(7,3) = 35 asignaciones posibles. El p bilateral mínimo es 2/35 = **0,057**, que se
  obtiene sólo si las 4 carpetas CTL quedan por encima de las 3 de hipoxia. Con α = 0,05, su potencia es 0 para
  cualquier efecto.
- **Permutación exacta de |diferencia de medias|** (la de `inferencia.py` y del análisis entregado): el p mínimo es
  **1/35 ≈ 0,029**, no 2/35. Con 4 contra 3, el complemento de una asignación (4 tratados) no es otra asignación
  posible, así que la asignación más extrema puede ser única. Si los datos son simétricos, dos asignaciones pueden
  empatar y el p observado mínimo es 2/35 (por ejemplo, con los valores 1 a 7). Una versión anterior de este documento
  decía que la permutación tenía el mismo piso que Mann-Whitney: era un error. Los p de permutación de §3 ya usaban
  |diferencia|.
- **t de dos colas, α = 0,05**: el efecto detectable con 80 % de potencia es d ≈ **2,7** DE entre carpetas. Para los
  efectos observados (d ≈ 1,1-1,2 en longitud, AUC y radio crítico) la potencia es de ~0,23-0,26. Si un resultado así
  diera "significativo", sobrestimaría el efecto real (maldición del ganador).
- Para detectar d = 1,0 con 80 % hacen falta ~17 unidades experimentales por grupo; para d = 1,5, ~9.
- Lo que sí se puede decir: estimaciones con IC por carpeta, y la dirección y la consistencia del efecto entre carpetas.
  Lo que no: que la hipoxia "reduce significativamente" algo, ni conclusiones sobre la forma de la curva de Sholl.

## 4. Perfil de Sholl: ¿sobrevive la interacción grupo × radio?

| Modelo | Interacción grupo × radio | p |
|---|---|---|
| App: `intersections ~ group * radius_um`, intercepto aleatorio por carpeta, 67 728 filas célula × radio | −0,012 intersecc./µm (SE 0,003) | **1·10⁻⁵** |
| Curvas medias por preparado, sólo intercepto por carpeta (2244 filas) | −0,015 por µm (SE 0,0075) | 0,048 |
| Curvas por preparado; intercepto **y pendiente** aleatorios por carpeta; intercepto y pendiente de preparado como componentes de varianza | −0,013 por µm [−0,046; +0,020] | z: 0,30; t₅: 0,35 |
| Dos etapas: pendiente OLS por célula → mediana por preparado → media por carpeta, 4 contra 3 | −0,001 [−0,035; +0,032] | Welch 0,91; perm. 0,91 |
| Ídem, sólo la rama descendente (r ≥ 5 µm) | +0,031 [−0,090; +0,152] | Welch 0,51; perm. 0,80 |
| ANOVA mixta (paper), sujeto = preparado, con datos actuales | F(50,2100) = 2,57 | sin corregir 2·10⁻⁸; **GG 0,077** |
| ANOVA mixta, sujeto = carpeta | F(50,250) = 1,54 | sin corregir 0,017; **GG 0,27** |
| Punto a punto + FDR (app) | por célula: 49/49 radios significativos; por carpeta: 0/49 | p crudo mínimo por carpeta 0,0023 |

**La interacción no sobrevive.** Su significancia depende de tratar como independientes las 51 mediciones de cada
célula y las células de un mismo preparado. Cuando se deja que la pendiente varíe entre preparados y carpetas, la
pendiente varía entre preparados con DE ≈ 0,30 intersecc. por 10 µm (varianza 0,091), más del doble del término de
interacción (−0,13 por 10 µm).

El efecto principal de grupo en el modelo de la app tampoco es significativo (p = 0,12): lo único "fuerte" era la
interacción. Además, el radio lineal no describe una curva de Sholl, que sube hasta ~5 µm y después decae. La
interacción lineal mide una diferencia de pendiente media, no un cambio de forma. El paper la interpreta como "caída
abrupta en la arborización distal", y eso no se sostiene.

## 5. Qué conclusiones publicadas no se sostienen

**`informe_resultados.md`** (se reproduce exactamente con las tablas actuales: la procedencia está bien, el error es de unidad):

- §4.1 "N efectivo … N=23 (Control) y N=21 (Hipoxia)" como animales. No es cierto: son 4 y 3 carpetas.
- §5.1 "disminución muy significativa" de la longitud (p = 0,018). Por carpeta: −26 µm [−69; +16], p = 0,17.
- §5.1 nodos (p = 0,031). Por carpeta: p = 0,18-0,23.
- §5.1 índice de ramificación "incremento estadísticamente significativo" (p = 0,044). Por carpeta: +0,06 [−0,12; +0,25],
  p = 0,34-0,42. Es la conclusión más frágil: el efecto es de un 3 %, el ICC es bajo y no pasa BH ni siquiera por preparado.
- §5.1 número de ramas y §5.2 radio crítico como "tendencias" (p = 0,088 y 0,066). Leer 0,05-0,10 como tendencia no es
  válido, y por carpeta dan p = 0,20 y 0,11.
- §5.2 AUC "pérdida altamente significativa" (p = 0,014). Por carpeta: −18 [−47; +11], p = 0,17. Además declara
  medianas y usa medias.
- §5.2 la curva "permaneció invariablemente deprimida": es descripción de medias de células, sin inferencia válida.
- §5.3 Hotelling p = 0,033 y "colapso sistémico y orquestado". Por carpeta: p = 0,23. PC1 ≈ 92-98 % muestra que las
  cuatro variables miden lo mismo; eso no es evidencia de un fenotipo multivariado.
- §4.3 "el Teorema del Límite Central permite asumir … normalidad multivariante": no se aplica con n = 3-4 por grupo.

Lo que se puede rescatar: la **dirección** es consistente (−25 a −35 % en longitud, AUC, radio crítico y nodos, en los
cuatro niveles). La tortuosidad no cambia (IC estrecho alrededor de 0 en todos los niveles).

**`paper/results/results.md`**:

- Todo el documento sale de una tabla de 66 preparados con 23 duplicados exactos, procesada con un pipeline anterior.
  Ninguna cifra (F(1,63), η²p, medias ± SEM, p) es reproducible ni defendible.
- "Interacción altamente significativa (p < 0,001)": con datos actuales, corregida por esfericidad, da p = 0,077
  (preparados) y 0,27 (carpetas). Con modelos jerárquicos da p = 0,30-0,91.
- "Efecto de Grupo F(1,63) = 8,53, p = 0,005": con datos actuales y sujeto = preparado da F(1,42) = 6,32, p = 0,016. Con
  sujeto = carpeta da F(1,5) = 3,52, p = 0,12.
- La tabla de biomarcadores (índice de ramificación p = 0,004, longitud p = 0,027, radio crítico p = 0,010) no se sostiene.
- La conclusión sobre "clasmatodendrosis incipiente" o "hiper-ramificación proximal" se apoya en el índice de
  ramificación y en la interacción. Ninguno de los dos sobrevive.

## 6. ¿La carpeta es un animal o una camada? (resuelta: animal, confirmado por el usuario el 2026-11-30)

Los nombres (`CTL 1-2`, `CTL 10-08`, `hip 21-09`, `hip 27-07`, `hip 4-8`, etc.) parecen fechas. No se puede resolver
desde los datos. Hay que preguntarle al laboratorio cómo se aplicó la hipoxia y de dónde salen los cortes.

| Lectura | Unidad experimental | n | Qué cambia |
|---|---|---|---|
| A. Cada carpeta es **un animal**, y animales de distintas camadas (o una camada por animal) | carpeta | 4 contra 3 | Es lo que se analizó en §3-§4. Ninguna diferencia es distinguible y la potencia es baja. |
| B. Cada carpeta es **una camada** (fecha de nacimiento o de la hipoxia), con uno o más crías dentro | camada = carpeta | 4 contra 3 camadas | El n sigue siendo 4 contra 3, aunque haya varias crías. Las crías y los preparados son submuestras de la camada, porque la hipoxia perinatal se aplica a la madre o a la camada entera. Si dentro de cada carpeta hubiera crías distintas, convendría etiquetarlas (nivel cría entre camada y preparado) para estimar su varianza, pero eso no suma réplicas. |
| C. Varias carpetas comparten camada (por ejemplo, si la fecha es de sacrificio) | camada | < 4 contra < 3 | Peor: el n real sería menor que 7 y podría llegar a 1 contra 1, sin inferencia posible. |

En ninguna lectura el preparado ni la célula son réplicas. Lo que hay que averiguar es: qué representa la fecha del
nombre de la carpeta; cuántas crías hay por carpeta y de qué camada vienen; si "a, b, c, d" son cortes distintos o
campos de un mismo corte; y si las imágenes de las dos tandas son cortes distintos del mismo animal.

## 7. Propuesta para la página de comparación de la app nueva

1. **Declarar la unidad experimental en la configuración** (por ejemplo, `unidad: carpeta`, con `cria` y `camada`
   opcionales). La UI no debe ofrecer "Por célula" como nivel de inferencia. Las células sólo se muestran como
   distribución descriptiva, con el n de cada nivel visible: "7 carpetas · 44 imágenes · 1328 células".
2. **Agregación fija y declarada**: célula → mediana por preparado → media por carpeta, la misma para todas las
   métricas. El gráfico principal muestra un punto por carpeta, coloreado por grupo, con los preparados como puntos
   chicos detrás y las células como fondo opcional.
3. **Estimación antes que p**: diferencia Hipoxia − CTL con IC 95 % (Welch sobre carpetas, o bootstrap estratificado
   de carpetas si se prefiere) y también en %. Sin estrellas ni semáforos.
4. **Test, si se muestra, único y fijo**: permutación exacta sobre carpetas. Con 4 contra 3 la UI debe avisar que
   p ≥ 0,057 siempre y que ningún resultado puede ser "significativo" a 0,05. Nada de Shapiro, Levene ni elección
   automática de test.
5. **Modelo mixto opcional**, sólo como estimación: `y ~ grupo + tanda`, con carpeta aleatoria y preparado anidado,
   IC con gl = n_carpetas − 2, ICC de carpeta y de preparado a la vista. No es "el estándar de oro que corrige la
   pseudoreplicación": con 7 carpetas el modelo da lo mismo que la comparación por carpeta.
6. **Sholl**: curvas medias por carpeta (media ± rango de las carpetas, no SEM de células) y resúmenes por célula
   llevados a carpeta: AUC, radio crítico, pico y radio máximo alcanzado. Eliminar el test punto a punto por célula y
   el `mixedlm` de radio lineal. Si se quiere un modelo de forma: spline de radio con pendientes aleatorias por
   carpeta y preparado, presentado como descriptivo.
7. **Multiplicidad**: una métrica principal fijada antes de mirar (propuesta: longitud total por célula, o AUC, que
   están casi perfectamente correlacionadas) y el resto como exploratorias, con BH sobre la familia, rotuladas así.
8. **PCA**: sólo descriptivo. Sin Hotelling por preparado ni por célula. Si PC1 explica más del 90 %, decirlo como
   "las variables miden lo mismo".
9. **Tanda**: mostrarla (color o facetas) y modelarla. Las imágenes "sin tanda" (`ctl 2501`, `ctl 2501 b`) necesitan
   que se asigne su tanda.
10. **Diseño futuro**: para un efecto d ≈ 1 entre unidades experimentales hacen falta ~17 por grupo (~9 para d = 1,5).
    Agregar más imágenes o células por animal no mejora la potencia de la comparación entre grupos.

## 8. Cómo rehacer

```bash
cd docs/estadistica/scripts
ROOT=$(git rev-parse --show-toplevel)
ENV="--python 3.12 --with pandas==2.3.2 --with scipy==1.16.1 --with statsmodels==0.14.5 --with numpy==2.2.6"
uv run $ENV python 01_jerarquia.py "$ROOT"
uv run $ENV python 02_niveles.py "$ROOT"        # escribe tablas intermedias en ./out/
uv run $ENV --with pingouin==0.5.5 python 03_sholl.py "$ROOT"
uv run $ENV python 04_chequeos.py "$ROOT"
uv run $ENV python 05_pca_hotelling.py "$ROOT"
```

Las versiones son las de `requirements.txt` del proyecto. Las salidas de la corrida de esta auditoría están en
`scripts/salidas/`. Los análisis son deterministas: no hay remuestreo aleatorio, y las permutaciones son exactas.
La verificación de duplicados del paper se hizo con
`git ls-tree -r 37b8c0e data/raw` (blobs repetidos: 23 pares, 66 → 43 imágenes distintas).

## 9. Resultados finales del módulo `inferencia.py` (animal como unidad)

**Corrida y entradas**

- Corrida del 2026-11-30 con `astrocitos.inferencia.obtener()`, versión de cálculo 2.
- Huella de entradas `ca3ef20ff76a225fbcbb46496863413a281c89c9298a92d4489df74128cf4bee`, sobre `skeletons/summary.csv`,
  `sholl_summary.csv`, `03_nucleus_metrics.csv` y `sholl_2d_native.csv` de los 44 preparados.
- Diseño: 4 animales CTL (23 preparados, 714 células) y 3 de hipoxia (21 preparados, 614 células).
- **Agregación principal: la media de todas las células de cada animal.**

**Columnas de la tabla**

- CTL e hipoxia: media ± EE entre animales.
- Diferencia: hipoxia − CTL, con IC 95 % de Welch.
- %: relativo a la media CTL, sin propagar su incertidumbre.
- g: g de Hedges con IC 95 % (t no central).
- p Welch: t de Welch sobre los animales.
- p Holm: Holm sobre las 8 métricas de la familia entregada, con los p de Welch.
- p perm.: permutación exacta de |diferencia de medias| sobre las 35 asignaciones. Su mínimo es 1/35 ≈ 0,029.
- Potencia: potencia de la t (no central) para el g observado con 4 contra 3.
- n/grupo: animales por grupo para 80 % de potencia con ese g.

| Métrica | CTL | Hipoxia | Diferencia [IC 95 %] | % [IC 95 %] | g [IC 95 %] | p Welch | p Holm | p perm. | Potencia | n/grupo |
|---|---|---|---|---|---|---|---|---|---|---|
| **Longitud total (µm)** ★ | 97,8 ± 15,0 | 62,0 ± 9,5 | −35,8 [−82,2; +10,6] | −37 [−84; +11] | −1,18 [−2,59; +0,31] | 0,103 | 0,725 | 0,143 | 0,24 | 13 |
| Uniones (`n_junctions`) | 13,9 ± 2,5 | 8,5 ± 1,6 | −5,4 [−13,2; +2,4] | −39 [−95; +17] | −1,07 [−2,45; +0,39] | 0,130 | 0,725 | 0,143 | 0,21 | 15 |
| Ramas | 25,8 ± 4,4 | 16,6 ± 2,6 | −9,2 [−22,7; +4,3] | −36 [−88; +17] | −1,04 [−2,41; +0,41] | 0,138 | 0,725 | 0,143 | 0,20 | 16 |
| Índice de ramificación | 2,045 ± 0,048 | 2,112 ± 0,038 | +0,067 [−0,090; +0,224] | +3 [−4; +11] | +0,67 [−0,69; +1,96] | 0,321 | 0,725 | 0,400 | 0,11 | 37 |
| Tortuosidad media | 1,111 ± 0,005 | 1,121 ± 0,005 | +0,010 [−0,009; +0,028] | +1 [−1; +3] | +0,87 [−0,53; +2,21] | 0,226 | 0,725 | 0,286 | 0,16 | 22 |
| **AUC de Sholl** ★ | 64,7 ± 9,9 | 40,7 ± 6,2 | −24,0 [−54,5; +6,5] | −37 [−84; +10] | −1,21 [−2,62; +0,29] | 0,098 | 0,725 | 0,143 | 0,25 | 12 |
| Radio crítico (µm) | 7,17 ± 0,71 | 5,45 ± 0,28 | −1,71 [−3,86; +0,44] | −24 [−54; +6] | −1,26 [−2,69; +0,25] | 0,091 | 0,725 | 0,114 | 0,27 | 11 |
| Intersecciones máximas | 7,69 ± 0,74 | 6,34 ± 0,39 | −1,36 [−3,61; +0,89] | −18 [−47; +12] | −0,93 [−2,27; +0,49] | 0,175 | 0,725 | 0,200 | 0,17 | 20 |

★ Principales propuestas a posteriori, sin preregistro.

**Métricas fuera de la familia de Holm.** Son descriptivas y su p no se ajusta.

| Métrica | Diferencia [IC 95 %] | p Welch | p perm. |
|---|---|---|---|
| Radio máximo con intersecciones (µm) | −3,05 [−6,71; +0,61] | 0,085 | 0,114 |
| Terminaciones | −2,09 [−5,85; +1,68] | 0,202 | 0,286 |
| Desvío de longitud de rama (µm) | −0,25 [−0,56; +0,07] | 0,103 | 0,114 |
| Longitud media de rama (µm) | −0,24 [−1,27; +0,78] | 0,509 | 1,000 |
| P75 de longitud de rama (µm) | −0,31 [−1,42; +0,80] | 0,439 | 0,886 |
| Desvío de tortuosidad | −0,011 [−0,046; +0,024] | 0,429 | 0,486 |
| Volumen nuclear (µm³) | +11,7 [−58,1; +81,5] | 0,656 | 0,743 |

**Curva de Sholl.** Se ajustó un modelo mixto sobre la curva media de cada animal (7 × 51 filas), con curva aleatoria
por animal: intercepto más un coeficiente por base spline, como componentes de varianza.

| Spline | Términos de grupo | Wald χ² (gl) | p asintótico | p perm. (35) |
|---|---|---|---|---|
| cr, df = 4 (principal) | total | 11,65 (5) | 0,040 | **0,143** |
| | interacción (forma) | 8,13 (4) | 0,087 | 0,143 |
| cr, df = 3 | total | 9,35 (4) | 0,053 | 0,143 |
| | interacción (forma) | 5,83 (3) | 0,120 | 0,171 |

El p asintótico del Wald es anticonservador con 7 animales. El que vale es el de permutación. El ajuste observado convergió con
lbfgs, y no hubo ajustes fallidos en las 35 permutaciones.

**PCA.** Sobre los valores por animal de longitud, intersecciones máximas, AUC y radio crítico, estandarizados. PC1
explica el 98,0 % y PC2 el 1,7 %. El T² de Hotelling sobre las 4 variables es 6,80, con p por permutación de animales
de **0,657**. No se informa el p paramétrico.

**Potencia.** El efecto mínimo detectable con 80 % es d = 2,68. Con los g observados (alrededor de 1,2), harían falta
11 a 20 animales por grupo.

**Modelo mixto escalar con tanda (sensibilidad).** Es igual al de la versión anterior, porque no depende de la
agregación. Da longitud −35,0 [−81,7; +11,8] con p (t₅) = 0,112, y AUC −23,3 [−54,1; +7,4] con p = 0,109. La
tortuosidad media sólo convergió con el optimizador `nm`; las advertencias quedan en
`sensibilidad_mixto_tanda.advertencias`.

## 10. Concordancia con el análisis entregado el 2026-11-30

**Qué se comparó.** El análisis por animal entregado a la investigadora se hizo en otra PC. Sus scripts y exportes no
están en esta máquina. La comparación se hace contra la tabla del resumen `RESUMEN_ESTADISTICA_PARA_AGENTE.md`, §1, que
está copiada en `inferencia.REFERENCIA_ENTREGADA`. El módulo pone cada cifra junto a la entregada en
`metricas[*].referencia_entregada`. Un valor coincide si el recalculado, redondeado a los decimales publicados, es igual.

| Métrica | Entregado: CTL / Hip (± EE), cambio, p Welch, p perm. | Recalculado | ¿Coincide? |
|---|---|---|---|
| Longitud total | 97,8 ± 15,0 / 62,0 ± 9,5; −37 %; 0,103; 0,143 | 97,83 ± 15,00 / 62,02 ± 9,53; −36,6 %; 0,103; 0,143 | Sí |
| Nodos | 13,9 ± 2,5 / 8,5 ± 1,6; −39 %; 0,130; 0,143 | 13,88 ± 2,53 / 8,45 ± 1,56; −39,1 %; 0,130; 0,143 | Sí |
| Ramas | 25,8 ± 4,4 / 16,6 ± 2,6; −36 %; 0,138; 0,143 | 25,81 ± 4,42 / 16,61 ± 2,64; −35,6 %; 0,138; 0,143 | Sí |
| Índice de ramificación | 2,04 ± 0,05 / 2,11 ± 0,04; +3 %; 0,321; 0,400 | 2,045 ± 0,048 / 2,112 ± 0,038; +3,3 %; 0,321; 0,400 | Sí |
| Tortuosidad | 1,11 ± 0,01 / 1,12 ± 0,01; +1 %; 0,226; 0,286 | 1,111 ± 0,0049 / 1,121 ± 0,0050; +0,9 %; 0,226; 0,286 | Sí, salvo redondeo del EE (0,0049 y 0,0050 publicados como 0,01) |
| AUC Sholl | 64,7 ± 9,9 / 40,7 ± 6,2; −37 %; 0,098; 0,143 | 64,66 ± 9,89 / 40,66 ± 6,18; −37,1 %; 0,098; 0,143 | Sí |
| Radio crítico | 7,17 ± 0,71 / 5,45 ± 0,28; −24 %; 0,091; 0,114 | 7,166 ± 0,711 / 5,452 ± 0,281; −23,9 %; 0,091; 0,114 | Sí |
| Intersecciones máx. | 7,69 ± 0,74 / 6,34 ± 0,39; −18 %; 0,175; 0,200 | 7,693 ± 0,742 / 6,337 ± 0,394; −17,6 %; 0,175; 0,200 | Sí |
| Holm sobre las 8 | todos 0,725 | todos 0,725 (8 × 0,0906 del radio crítico) | Sí |
| Curva de Sholl (LMM con curva aleatoria) | p perm. 0,143 | 0,143 (df 4 y df 3, efecto total de grupo) | Sí |
| PCA (Hotelling T², perm.) | 0,657 | 0,657 (T² sobre las 4 variables) | Sí |
| p mínimo de la permutación | 0,029 | 1/35 = 0,0286 | Sí |
| g de Hedges, n necesario | g ≈ 1,2; 11–20 animales por grupo | g de −0,93 a −1,26 en las 6 métricas con cambio de más del 10 %; 11 a 20 animales | Sí |

**Detalles de la concordancia**

- **Hotelling y curva:** el T² entregado se calculó sobre las 4 variables, no sobre PC1 y PC2. Sobre las dos componentes
  daría p perm. = 0,229. El p perm. de la curva coincide con spline de df 3 o de df 4.
- **Agregación:** la tabla entregada usa la **media de todas las células de cada animal**, así que cada preparado pesa
  según cuántas células aporta (de 5 a 84). La que usé en §3 pesa igual a cada preparado y es robusta a la asimetría
  de las células. Con la longitud total:

  | Agregación | CTL | Hipoxia | Diferencia | p Welch | p perm. |
  |---|---|---|---|---|---|
  | Media de células por animal (**principal, entregada**) | 97,8 | 62,0 | −35,8 | 0,103 | 0,143 |
  | Media de las medias por preparado | 93,4 | 63,3 | −30,1 | n/c | n/c |
  | Mediana por preparado → media por animal (sensibilidad) | 79,2 | 52,9 | −26,3 | 0,165 | 0,171 |

  La segunda fila sólo se muestra para explicar valores que pueden aparecer en otras notas, como CTL 1-2 = 68,7 o
  CTL 10-08 = 134,1: son medias de medias por preparado, no medianas. El módulo no la calcula.
- **Efecto de cambiar la agregación:** la dirección y la conclusión no cambian. Con la mediana por preparado las
  diferencias se achican entre un 8 % (radio crítico) y un 35 % (nodos), y ningún p baja de 0,11. La media de células da cambios más grandes en longitud,
  nodos y ramas, porque la distribución por célula es asimétrica a la derecha.
- **Por qué se adopta la media de células como principal:** porque es lo que ya recibió la investigadora. Sigue siendo
  "un valor por animal", y no cambia la unidad experimental.
- **Corrección a P9 de §2.** La media de células por animal no es en sí un error. El problema de la página 06 era
  combinarla con la elección automática de test y sin corrección por multiplicidad. Con Welch y Holm,
  `n_connected_components` y `branch_length_cv` ya no aparecen como diferencias.
- **Redacción.** El resumen entregado propone presentar el resultado como "tendencia descriptiva". Aquí se evita la
  palabra "tendencia" (ver `metodos.md`). Se sugiere describir la dirección y la magnitud con su IC, y decir que el
  diseño no permite distinguir el efecto del azar.

## 11. ¿Hay algún test que aproveche que medimos muchísimas células?

**Respuesta corta: para el efecto de la hipoxia, no.** La hipoxia se asignó a los animales, así que la unidad es el
animal (4 contra 3). Ninguna prueba válida del efecto de grupo puede dar un p menor que 1/35 ≈ 0,029, por más células
que se midan. Las células sirven para otras preguntas, que implementa `src/astrocitos/celulas.py`. Los resultados
siguientes son de la corrida del 2026-11-30, con 2000 remuestras bootstrap y semilla 20261130.

**Control negativo: la prueba por células mide animales.** Se compararon por células los pares de animales que
recibieron el **mismo** tratamiento: 6 pares CTL y 3 de hipoxia, 9 en total.

| Métrica | Pares con p < 0,05 (Mann-Whitney / t) | Mediana del p (MW / t) |
|---|---|---|
| Longitud total | 8 / 8 de 9 | 2,5·10⁻⁵ / 3,6·10⁻⁵ |
| AUC de Sholl | 8 / 8 de 9 | 2,8·10⁻⁵ / 1,7·10⁻⁵ |
| Radio crítico | 7 / 5 de 9 | 7,4·10⁻⁴ / 5,1·10⁻³ |

Si las células fueran réplicas del tratamiento, se esperarían 0,45 pares "significativos". Hay 8. El caso más extremo
es CTL 1-2 contra CTL 10-08, con p = 10⁻²¹. Un test por células entre CTL e hipoxia mide, sobre todo, esta variación
entre animales.

**Función de desplazamiento (deciles por animal, comparados entre animales).**

- Longitud: la diferencia va de −8 µm en el decil 1 a −74 µm en el decil 9, pero en términos relativos es casi
  constante (−32 % a −41 %). El test global (max |t| sobre 9 deciles, 35 permutaciones) da p = 0,14.
- AUC: −38 % a −42 % relativo, con p global de 0,086.
- Radio crítico: −8 % a −32 % relativo, con p global de 0,14.
- Lectura: si el efecto existe, es compatible con un achicamiento **proporcional de todas las células**, no sólo de la
  cola de las grandes. Con 7 animales no se puede afirmar.

**Morfotipos a ciegas.** El corte es el percentil 75 de todas las células, sin mirar el grupo: 104,9 µm de longitud,
67,6 de AUC y 8,0 µm de radio crítico.

| Métrica | Proporción de "grandes" CTL / hipoxia | Diferencia [IC 95 %] | p perm. |
|---|---|---|---|
| Longitud | 0,365 / 0,154 | −0,21 [−0,49; +0,07] | 0,114 |
| AUC | 0,368 / 0,152 | −0,22 [−0,50; +0,07] | 0,114 |
| Radio crítico | 0,358 / 0,161 | −0,20 [−0,43; +0,03] | 0,114 |

**Bootstrap jerárquico contra Welch (diferencia de medias por animal).**

| Métrica | Bootstrap: IC 95 % (EE) | Welch: IC 95 % (EE) | Ancho del bootstrap respecto de Welch |
|---|---|---|---|
| Longitud | [−66,8; −6,7] (15,5) | [−82,2; +10,6] (17,8) | 0,65 |
| AUC | [−44,4; −4,8] (10,2) | [−54,5; +6,5] (11,7) | 0,65 |
| Radio crítico | [−3,06; −0,32] (0,70) | [−3,86; +0,44] (0,76) | 0,64 |

El IC bootstrap excluye el cero y el de Welch no, pero **el bootstrap no es más preciso: es optimista.**

- Con 4 y 3 animales sólo hay 35 y 10 remuestras distintas de animales.
- El bootstrap subestima la varianza entre animales en un factor (n − 1)/n.
- Además, el percentil no tiene la corrección de la t con 5 gl.
- Saravanan et al. lo recomiendan con más unidades de nivel superior. Aquí no se usa para inferir.

**Componentes de varianza y diseño del próximo experimento.**

| Métrica | Varianza entre animales | Entre preparados | Entre células | ICC animal / preparado | Células efectivas por animal (de ~190) |
|---|---|---|---|---|---|
| Longitud | 454 | 496 | 3644 | 0,10 / 0,11 | 4,7 |
| AUC | 198 | 211 | 1500 | 0,10 / 0,11 | 4,6 |
| Radio crítico | 0,96 | 0,89 | 15,8 | 0,05 / 0,05 | 9,1 |

Potencia de la t entre animales para la longitud, con 6 preparados por animal, para el efecto observado (−35,8 µm) y
para d = 1:

| Animales por grupo | 25 células | 50 | 100 | 200 | d = 1: 25 células | d = 1: 200 células |
|---|---|---|---|---|---|---|
| 4 | 0,37 | 0,41 | 0,43 | 0,44 | 0,19 | 0,22 |
| 6 | 0,57 | 0,62 | 0,65 | 0,66 | 0,29 | 0,35 |
| 8 | 0,72 | 0,77 | 0,79 | 0,81 | 0,39 | 0,46 |
| 10 | 0,83 | 0,87 | 0,89 | 0,89 | 0,48 | 0,56 |
| 15 | 0,95 | 0,97 | 0,98 | 0,98 | 0,67 | 0,75 |
| 20 | 0,99 | 0,99 | 1,00 | 1,00 | 0,79 | 0,87 |

- **Más células casi no ayudan:** pasar de 25 a 200 células por animal suma entre 0,01 y 0,09 de potencia.
- **Más animales sí:** pasar de 4 a 10 animales suma 0,45.
- Con 100 células por animal, la varianza entre células ya es sólo el 6 % de la varianza de la media del animal. El
  resto es varianza entre animales y entre preparados, que sólo se reduce con más animales (y más preparados).
- Para el efecto observado alcanzan unos 8–10 animales por grupo con 50–100 células cada uno.
- Esta cuenta toma como ciertas las varianzas estimadas con 7 animales, que son muy imprecisas.

**Relaciones dentro del animal.** Acá la célula sí es una réplica válida dentro de cada animal, porque la pregunta no
es el grupo. Las pendientes están en DE de y por DE de x.

- **Longitud contra intersecciones máximas:**
  - Pendiente media entre animales: 0,80 [0,65; 0,95], positiva en los 7 animales.
  - Modelo mixto con pendiente aleatoria: 0,81 [0,66; 0,96]. El DE de la pendiente entre animales es 0,16.
  - Por grupo, las pendientes no se distinguen (p perm. = 0,34).
- **Longitud contra volumen nuclear:**
  - Pendiente media: 0,04 [−0,03; +0,10], positiva en 6 de 7 animales.
  - Es una relación muy débil.
  - Las pendientes no difieren entre grupos (p perm. = 0,23).

**Bayesiano:** no se incluyó. Daría intervalos creíbles parecidos a los del modelo mixto, pero la información sobre el
grupo sigue viniendo de 7 animales, depende del prior de la varianza entre animales y agrega dependencias pesadas.
