# Resultados del Análisis Morfológico

## 1. Diseño y alcance

La condición experimental (hipoxia) se asigna al animal, así que el animal es la unidad experimental: **4 animales control (CTL) y 3 con hipoxia**. De ellos se analizaron 44 preparados (23 CTL y 21 hipoxia) y 1328 astrocitos (714 y 614). Las células y los preparados describen a cada animal, pero no son réplicas independientes del tratamiento.

Cada animal se resume con la media de todas sus células. Los grupos se comparan entre animales con la t de Welch, con una permutación exacta de las etiquetas de grupo como confirmación (35 asignaciones posibles). Los métodos completos están en `docs/estadistica/metodos.md`.

Con un N tan bajo, este análisis es **descriptivo** y aporta al trabajo principal. Criterio de lectura: p < 0,10 se informa como tendencia no significativa, y p < 0,15 se menciona.

## 2. Análisis de Sholl

Las curvas de Sholl de los animales con hipoxia quedan por debajo de las de los controles, sobre todo entre 5 y 20 µm del núcleo. La variación entre animales es grande: la curva de un control (CTL 10-08) queda muy por encima del resto, y otro control (CTL 1-2) cae entre los animales con hipoxia.

Con un modelo mixto con curva aleatoria por animal, la diferencia entre grupos **no es significativa** (efecto total de grupo: p = 0,14 por permutación de animales; forma de la curva: p = 0,14).

| Medida de Sholl | CTL (media ± EE) | Hipoxia (media ± EE) | Cambio | p | Lectura |
| :--- | :--- | :--- | :--- | :--- | :--- |
| Radio crítico (µm) | 7,17 ± 0,71 | 5,45 ± 0,28 | −24 % | 0,091 | Tendencia, no significativa |
| Área bajo la curva | 64,7 ± 9,9 | 40,7 ± 6,2 | −37 % | 0,098 | Tendencia, no significativa |
| Intersecciones máximas | 7,69 ± 0,74 | 6,34 ± 0,39 | −18 % | 0,18 | Sin diferencia |

## 3. Métricas del esqueleto

| Métrica | CTL (media ± EE) | Hipoxia (media ± EE) | Cambio | p | Lectura |
| :--- | :--- | :--- | :--- | :--- | :--- |
| Longitud total (µm) | 97,8 ± 15,0 | 62,0 ± 9,5 | −37 % | 0,10 | Menor en hipoxia, no significativa |
| Nodos | 13,9 ± 2,5 | 8,5 ± 1,6 | −39 % | 0,13 | Menor en hipoxia, no significativa |
| Ramas | 25,8 ± 4,4 | 16,6 ± 2,6 | −36 % | 0,14 | Menor en hipoxia, no significativa |
| Terminaciones | 9,9 ± 1,3 | 7,8 ± 0,6 | −21 % | 0,20 | Sin diferencia |
| Índice de ramificación | 2,04 ± 0,05 | 2,11 ± 0,04 | +3 % | 0,32 | Sin diferencia |
| Tortuosidad media | 1,11 ± 0,005 | 1,12 ± 0,005 | +1 % | 0,23 | Sin diferencia |

*n = 4 animales CTL y 3 hipoxia. p: t de Welch entre animales. Con permutación exacta, los p son iguales o algo mayores (de 0,11 a 0,14 en las métricas con p < 0,15). Corregidos por haber mirado 8 métricas (Holm), todos dan 0,73.*

## 4. Comparación con los resultados anteriores

| Resultado | Antes | Ahora |
| :--- | :--- | :--- |
| Curva de Sholl, grupo | p = 0,005 | p = 0,14 |
| Curva de Sholl, interacción grupo × radio | p < 0,001 | p = 0,14 |
| Radio crítico | p = 0,010 | p = 0,091 |
| Longitud total | p = 0,027 | p = 0,10 |
| Índice de ramificación | p = 0,004 (aumento) | p = 0,32 |
| Terminaciones | p = 0,37 | p = 0,20 |

**Por qué cambian.** El análisis anterior trataba como réplicas independientes los preparados (N = 37 contra 29) o, en el Sholl, cada célula en cada radio. La hipoxia se aplica al animal, así que esas observaciones no son independientes: varias imágenes y cientos de células de un mismo animal comparten todo lo que distingue a ese animal. Contarlas como réplicas achica los p mucho más de lo que el diseño permite. Como prueba, comparar por células dos animales que recibieron el mismo tratamiento da "significativo" en 8 de 9 pares. La tabla anterior, además, salía de una versión de los datos con imágenes duplicadas y de una versión anterior del pipeline.

**Qué se mantiene.** La dirección. En todas las medidas de tamaño y complejidad, los astrocitos de los animales con hipoxia son menores: alrededor de un 35 % menos de longitud total, área bajo la curva de Sholl, nodos y ramas, y un radio crítico menor. Es la misma dirección que el resultado anterior. Lo que cambia es el grado de certeza: con 4 contra 3 animales, la diferencia no se distingue de la variación entre animales.

**Qué ya no se sostiene.** El aumento del índice de ramificación (ahora +3 %, p = 0,32), y con él la interpretación de compensación o hiper-ramificación proximal y de clasmatodendrosis incipiente. Tampoco la separación de los grupos en el análisis de componentes principales (antes p = 0,033, ahora p = 0,66).

## 5. Conclusión

Los astrocitos GFAP+ de los animales con hipoxia muestran, en promedio, una arborización menor y más proximal que los controles: menor longitud total, menor área bajo la curva de Sholl y menor radio crítico. Con 4 animales control y 3 con hipoxia, estas diferencias no alcanzan significación estadística. Radio crítico y área bajo la curva quedan como tendencias. Estos resultados son descriptivos y coherentes con el trabajo principal, pero no permiten afirmar un efecto de la hipoxia. Para confirmarlo harían falta unos 10 a 12 animales por grupo: medir más células por animal casi no aumenta la potencia.
