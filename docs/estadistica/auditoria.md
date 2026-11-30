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
> en la lectura A. La inferencia correcta está implementada en `src/astrocitos/inferencia.py`, con tests en
> `tests/test_inferencia.py`. Sus resultados están en §9 y el texto de métodos en `docs/estadistica/metodos.md`. Donde
> este documento dice "carpeta", léase "animal".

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
  cualquier efecto. La permutación exacta de la diferencia de medias tiene el mismo piso si su p bilateral se define
  como el doble de la cola menor, que es como lo hace `inferencia.py`. Con |diferencia| como estadístico, el piso
  podría ser 1/35, porque con 4 contra 3 las colas no son simétricas. Los p de permutación de §3 usan |diferencia|;
  los de §9 usan el doble de la cola menor.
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

- **Corrida:** 2026-11-30, con `astrocitos.inferencia.obtener()`, versión de cálculo 1.
- **Huella de entradas:** `3aed527b7a76c2eda2df6de79fdc67fd7f139d1b84810478eecb254cab4e3fe8`.
- **Tablas de entrada:** `skeletons/summary.csv`, `sholl_summary.csv`, `03_nucleus_metrics.csv` y `sholl_2d_native.csv` de los 44 preparados.
- **Base de código:** commit `529fce6` + este cambio.
- **Diseño:** 4 animales CTL (23 preparados, 714 células) y 3 de hipoxia (21 preparados, 614 células).
- **Agregación:** célula → mediana por preparado → media por animal.
- **Columnas de la tabla:**
  - **Diferencia:** Hipoxia − CTL con IC 95 % de Welch sobre animales.
  - **%:** relativo a la media CTL, sin propagar la incertidumbre de esa media.
  - **g:** g de Hedges con IC 95 % (t no central).
  - **p perm.:** permutación exacta sobre las 35 asignaciones. El p bilateral es el doble de la cola menor, así que su mínimo es 2/35 = 0,057.
  - **p ajust.:** Holm sobre las 2 principales propuestas y Benjamini-Hochberg sobre las 13 exploratorias.
  - **Mixto:** `y ~ grupo + tanda` con animal y preparado anidado aleatorios (REML), IC y p con t de 5 gl.
  - **n/grupo 80 %:** animales por grupo para detectar el |g| observado con t bilateral, α = 0,05 y potencia de 80 %.

| Métrica | Rol | CTL | Hipoxia | Diferencia [IC 95 %] | % [IC 95 %] | g [IC 95 %] | p perm. | p ajust. | Mixto: diferencia [IC 95 %], p | ICC animal / prep. | n/grupo 80 % |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Longitud total (µm) | principal propuesta | 79,2 | 52,9 | −26,3 [−68,8; +16,2] | −33 [−87; +21] | −0,96 [−2,31; +0,47] | 0,114 | 0,229 | −35,0 [−81,7; +11,8], 0,112 | 0,10 / 0,11 | 19 |
| AUC de Sholl | principal propuesta | 52,9 | 35,0 | −17,9 [−47,0; +11,1] | −34 [−89; +21] | −0,96 [−2,31; +0,47] | 0,114 | 0,229 | −23,3 [−54,1; +7,4], 0,109 | 0,10 / 0,11 | 19 |
| Radio crítico (µm) | exploratoria | 6,29 | 4,72 | −1,57 [−4,08; +0,94] | −25 [−65; +15] | −1,03 [−2,39; +0,42] | 0,171 | 0,557 | −1,79 [−3,96; +0,38], 0,087 | 0,05 / 0,05 | 16 |
| Radio máximo con intersecciones (µm) | exploratoria | 16,8 | 13,3 | −3,49 [−7,38; +0,39] | −21 [−44; +2] | −1,38 [−2,85; +0,17] | 0,114 | 0,557 | −3,11 [−6,85; +0,63], 0,085 | 0,07 / 0,11 | 10 |
| Intersecciones máximas | exploratoria | 6,91 | 5,95 | −0,96 [−3,73; +1,81] | −14 [−54; +26] | −0,60 [−1,88; +0,74] | 0,514 | 0,743 | −1,37 [−3,90; +1,17], 0,224 | 0,12 / 0,05 | 45 |
| Ramas | exploratoria | 20,2 | 13,9 | −6,27 [−17,1; +4,6] | −31 [−85; +23] | −0,91 [−2,25; +0,50] | 0,114 | 0,557 | −8,97 [−22,6; +4,7], 0,151 | 0,10 / 0,10 | 20 |
| Uniones (`n_junctions`) | exploratoria | 10,4 | 6,85 | −3,53 [−9,62; +2,56] | −34 [−93; +25] | −0,91 [−2,24; +0,50] | 0,171 | 0,557 | −5,34 [−14,0; +3,3], 0,173 | 0,12 / 0,11 | 21 |
| Terminaciones | exploratoria | 8,37 | 7,22 | −1,15 [−3,93; +1,63] | −14 [−47; +19] | −0,67 [−1,96; +0,69] | 0,400 | 0,650 | −1,94 [−5,69; +1,81], 0,241 | 0,09 / 0,09 | 37 |
| Índice de ramificación | exploratoria | 2,007 | 2,071 | +0,064 [−0,124; +0,251] | +3 [−6; +13] | +0,54 [−0,78; +1,82] | 0,343 | 0,637 | +0,079 [−0,099; +0,257], 0,306 (*) | 0,04 / 0,02 | 55 |
| Longitud media de rama (µm) | exploratoria | 3,92 | 3,87 | −0,05 [−0,58; +0,48] | −1 [−15; +12] | −0,16 [−1,41; +1,12] | 0,857 | 0,857 | −0,30 [−1,24; +0,65], 0,460 | 0,03 / 0,04 | 644 |
| Desvío de longitud de rama (µm) | exploratoria | 2,64 | 2,50 | −0,14 [−0,42; +0,14] | −5 [−16; +5] | −0,89 [−2,22; +0,52] | 0,229 | 0,594 | −0,27 [−0,61; +0,07], 0,093 | 0,01 / 0,02 | 21 |
| P75 de longitud de rama (µm) | exploratoria | 5,13 | 4,97 | −0,16 [−0,68; +0,36] | −3 [−13; +7] | −0,48 [−1,75; +0,84] | 0,686 | 0,857 | −0,37 [−1,40; +0,66], 0,397 | 0,03 / 0,04 | 70 |
| Tortuosidad media | exploratoria | 1,097 | 1,096 | −0,001 [−0,014; +0,012] | 0 [−1; +1] | −0,13 [−1,39; +1,14] | 0,857 | 0,857 | +0,006 [−0,012; +0,025], 0,437 (*) | 0,00 / 0,00 | 904 |
| Desvío de tortuosidad | exploratoria | 0,094 | 0,088 | −0,007 [−0,033; +0,020] | −7 [−35; +21] | −0,41 [−1,67; +0,89] | 0,743 | 0,857 | −0,019 [−0,067; +0,028], 0,349 (*) | 0,00 / 0,02 | 95 |
| Volumen nuclear (µm³) | exploratoria | 174 | 194 | +19,6 [−28,2; +67,5] | +11 [−16; +39] | +0,66 [−0,69; +1,95] | 0,343 | 0,637 | +7,8 [−75,0; +90,7], 0,818 | 0,12 / 0,03 | 37 |

(*) Avisos del ajuste mixto, que el módulo informa en `mixto.advertencias`:
- **Índice de ramificación:** la varianza de algún nivel quedó en el borde, cerca de 0.
- **Tortuosidad media:** L-BFGS no convergió; convergió con Powell y la varianza de animal quedó en el borde.
- **Desvío de tortuosidad:** el Hessiano no es definido positivo.

En los tres casos la estimación de efectos fijos es utilizable como descripción, pero los componentes de varianza no son fiables.

**Potencia (t bilateral, α = 0,05, 4 contra 3):**
- El efecto mínimo detectable con 80 % es d = 2,68.
- La potencia es 0,08 para d = 0,5; 0,19 para d = 1; 0,36 para d = 1,5 y 0,56 para d = 2.
- Con la permutación exacta, la potencia a α = 0,05 es 0.

**PCA descriptivo sobre animales:** usa 8 variables (longitud, AUC, radio crítico, pico, ramas, índice de
ramificación, tortuosidad y longitud media de rama). PC1 explica el 72 % y PC2 el 19 %.

**Lectura:**
- Ninguna métrica es distinguible entre grupos con este diseño, y ninguna podría serlo a α = 0,05.
- En las dos principales propuestas, la hipoxia tiene alrededor de un tercio menos de longitud y de AUC por animal. El IC va de una reducción de ~87–89 % a un aumento de ~21 %.
- Los datos son compatibles con efectos grandes en cualquiera de los dos sentidos, aunque más con reducción.
- Para que un efecto de g ≈ 1 fuera detectable con 80 % harían falta unos 19 animales por grupo.
- Nota de interpretación: `n_junctions` cuenta píxeles de grado > 2, no uniones (`docs/migracion.md`, error 2). Eso afecta también al índice de ramificación.
