# Análisis estadístico: texto de métodos

Este texto está listo para el informe o el paper. Corresponde a `src/astrocitos/inferencia.py`, versión de cálculo 2,
que reproduce el análisis por animal entregado el 2026-11-30 (`auditoria.md`, §10). Las cifras están en
`auditoria.md`, §9. Se regeneran con `astrocitos.inferencia.obtener()`, que guarda la salida en
`data/resultados/inferencia.json` junto con la huella de las tablas de entrada, el commit y las versiones.

---

## Métodos estadísticos

**Diseño y unidad experimental.** La unidad experimental fue el animal: 4 animales control y 3 sometidos a hipoxia.
De cada animal se analizaron entre 4 y 8 imágenes confocales: 23 en el grupo control y 21 en el grupo hipoxia. En
total se midieron 1328 astrocitos (714 y 614). Las imágenes y las células se consideraron submuestras del animal, no
réplicas independientes. Las imágenes provienen de dos tandas de inmunomarcación, repartidas dentro de cada animal.
Dos imágenes de un animal control no tenían registrada su tanda.

**Agregación.** Cada animal se resumió en un único valor por métrica: la media de todos sus astrocitos. Todas las
comparaciones entre grupos se hicieron sobre estos valores (n = 4 y n = 3). Como análisis de sensibilidad se repitió
todo con otro resumen por animal: primero la mediana de las células de cada imagen y luego la media de esas medianas,
para que cada imagen pese lo mismo.

**Comparaciones escalares.** Para cada métrica se estimó la diferencia de medias entre grupos (hipoxia − control) con
una prueba t de Welch sobre los valores por animal. Se informa con su intervalo de confianza del 95 % y como porcentaje
de la media control. El tamaño del efecto se expresó como g de Hedges, con intervalo de confianza del 95 % obtenido por
inversión de la distribución t no central. Como confirmación sin supuestos distribucionales se usó una prueba de
permutación exacta de las etiquetas de grupo entre animales: las 35 asignaciones posibles de 7 animales a grupos de 4
y 3, con estadístico |diferencia de medias|. Con este diseño, el menor valor p que puede dar la permutación es
1/35 ≈ 0,029.

**Comparaciones múltiples.** Las ocho métricas morfológicas analizadas se trataron como una familia y sus valores p de
Welch se ajustaron por Holm. Las métricas son longitud total del esqueleto, número de nodos, número de ramas, índice de
ramificación, tortuosidad media, área bajo la curva de Sholl, radio crítico e intersecciones máximas. La longitud total
y el área bajo la curva de Sholl se señalan como métricas principales, pero esta designación se hizo después de
explorar los datos y no fue preregistrada.

**Curva de Sholl.** Para cada animal se calculó la curva media de sus astrocitos. Los perfiles se compararon con un
modelo lineal mixto con el grupo, una spline cúbica de regresión del radio (4 grados de libertad, centrada) y su interacción como
efectos fijos. Como efectos aleatorios se usó una curva por animal: intercepto más un coeficiente aleatorio para cada
base de la spline. Se calcularon estadísticos de Wald χ² para el conjunto de términos que involucran al grupo
(diferencia global) y para los términos de interacción (diferencia de forma). Su significación se evaluó por
permutación exacta de las etiquetas de grupo entre animales (35 asignaciones). Como sensibilidad se repitió con una
spline de 3 grados de libertad. No se hicieron pruebas radio por radio.

**Análisis multivariado.** Se hizo un análisis de componentes principales descriptivo sobre los valores por animal
estandarizados de cuatro métricas: longitud total, intersecciones máximas, área bajo la curva de Sholl y radio crítico.
La separación entre grupos se evaluó con el T² de Hotelling sobre esas cuatro variables, con valor p por permutación
exacta de las etiquetas entre animales.

**Análisis de sensibilidad adicional.** Para cada métrica se ajustó, a nivel de célula, un modelo lineal mixto con
grupo y tanda de inmunomarcación como efectos fijos e interceptos aleatorios por animal y por imagen anidada en animal.
La estimación fue por máxima verosimilitud restringida y la inferencia sobre el grupo usó una t con 5 grados de libertad.

**Potencia.** La potencia se calculó con la distribución t no central. Con 4 y 3 animales, una prueba t bilateral con
α = 0,05 alcanza una potencia del 80 % sólo para efectos de al menos 2,7 desvíos estándar entre animales. Para cada
métrica se informa cuántos animales por grupo harían falta para detectar, con esa potencia, el efecto estimado.

**Software.** Python 3.12, con numpy 2.2.6, scipy 1.16.1, pandas 2.3.2, statsmodels 0.14.5 y patsy. Los cálculos son
deterministas: las permutaciones son exactas y no hay remuestreo aleatorio. Si un modelo mixto no convergía, se
probaron en orden los optimizadores L-BFGS, BFGS, gradiente conjugado, Nelder-Mead y Powell.

---

## Resultados: redacción sugerida (con las cifras de la corrida vigente)

**Métricas escalares.** En las dos métricas principales, los animales sometidos a hipoxia tuvieron valores menores
que los controles:

- Longitud total del esqueleto: 62,0 ± 9,5 contra 97,8 ± 15,0 µm (media ± EE). La diferencia fue de −35,8 µm (IC 95 %
  −82,2 a +10,6), un 37 % menor, con g de Hedges −1,18 (IC 95 % −2,59 a 0,31).
- Área bajo la curva de Sholl: 40,7 ± 6,2 contra 64,7 ± 9,9. La diferencia fue de −24,0 (IC 95 % −54,5 a +6,5), también
  un 37 % menor, con g = −1,21 (IC 95 % −2,62 a 0,29).

La misma dirección se observó en el número de nodos (−39 %), de ramas (−36 %), el radio crítico (−24 %) y las
intersecciones máximas (−18 %). Ninguna diferencia se distinguió del azar: los p de Welch fueron 0,09–0,18, los de
permutación 0,11–0,20 y todos los p ajustados por Holm fueron 0,725. El índice de ramificación (+3 %) y la tortuosidad
(+1 %) prácticamente no cambiaron.

**Curva de Sholl y análisis multivariado.** El perfil de Sholl no difirió entre grupos con el animal como unidad
(p por permutación = 0,14 tanto para el efecto global como para la forma; con la spline de 3 grados de libertad, 0,14 y 0,17). La separación multivariada tampoco: el T² de
Hotelling dio p por permutación = 0,66.

**Interpretación.** Los intervalos son amplios: incluyen tanto la ausencia de efecto como reducciones de más de la
mitad. Con este número de animales, el estudio no permite concluir que la hipoxia modifique la morfología astrocitaria.
Los resultados son compatibles con una reducción del orden de un tercio en la complejidad del árbol GFAP. Confirmarla
requeriría un diseño con unos 11 a 20 animales por grupo para lograr una potencia del 80 %.

---

## Análisis a nivel célula

Estos análisis usan las 1328 células sin tratarlas como réplicas del tratamiento. Están implementados en
`src/astrocitos/celulas.py`, con caché en `data/resultados/celulas.json`, y se aplican a la longitud total, el área
bajo la curva de Sholl y el radio crítico.

**Función de desplazamiento jerárquica.** Para describir si la hipoxia desplaza toda la distribución celular o sólo
una parte, se calcularon los deciles (10 % a 90 %) de las células de cada animal. En cada decil se comparó la media de
los deciles de los animales entre grupos, con un intervalo de confianza del 95 % de Welch entre animales (Rousselet,
Pernet y Wilcox, 2017). La multiplicidad de los nueve deciles se controló con una única prueba global: el estadístico
fue el máximo |t| de Welch sobre los deciles, evaluado por permutación exacta de las etiquetas de grupo entre animales.

**Morfotipos definidos a ciegas.** Se definió como "grande" a la célula con un valor por encima del percentil 75 de
todas las células juntas. El corte se fijó sin considerar el grupo. Para cada animal se calculó la proporción de
células grandes, y la diferencia de proporciones entre grupos se estimó con un IC de Welch entre animales y una
permutación exacta.

**Bootstrap jerárquico.** Se calculó, como comparación, un intervalo bootstrap percentil en dos etapas (Saravanan,
Berman y Sober, 2020), con 2000 remuestras y semilla 20261130. En la primera etapa se remuestrearon animales con
reposición dentro de cada grupo y, en la segunda, las células de cada animal elegido. Con 4 y 3 animales sólo hay 35 y
10 remuestras distintas de animales, y el bootstrap subestima la varianza entre animales. Por eso su intervalo resultó
más angosto que el de Welch y no se usa para la inferencia.

**Componentes de varianza y diseño.** Las varianzas entre animales, entre preparados dentro de animal y entre células
se estimaron con el modelo mixto descrito antes. Con ellas se calcularon las correlaciones intraclase y el efecto de
diseño, 1 + (m − 1)·ICC. También se calculó la potencia de una prueba t entre animales para distintas combinaciones de
animales por grupo (4 a 20) y células por animal (25 a 200), con 6 preparados por animal. La varianza de la media de un
animal se tomó como σ²_animal + σ²_preparado/6 + σ²_célula/m. Se consideraron dos efectos: el efecto observado y un
desvío estándar de la media del animal en el diseño actual.

**Control negativo de la pseudorreplicación.** Para cada par de animales del mismo grupo (6 pares control y 3 hipoxia)
se compararon sus células con pruebas U de Mann-Whitney y t de Welch. Como esos animales recibieron el mismo
tratamiento, la proporción de pares con p < 0,05 mide cuánto detectan las pruebas por célula las diferencias entre
animales.

**Relaciones dentro del animal.** Las relaciones entre variables celulares (longitud total contra volumen nuclear y
contra intersecciones máximas) se estimaron dentro de cada animal. Las dos variables se estandarizaron con todas las
células y se ajustó una pendiente por mínimos cuadrados en cada animal. La pendiente media se resumió entre animales,
con un IC t de 6 gl. También se ajustó un modelo mixto con intercepto y pendiente aleatorios por animal. La diferencia
de pendientes entre grupos se evaluó otra vez entre animales, con Welch y permutación.

**Redacción sugerida.** Con 7 animales, ninguna de estas herramientas puede detectar un efecto de la hipoxia con un p
menor que 1/35. Lo que aportan es la forma del efecto, la precisión de cada animal y el diseño de un próximo
experimento. Por ejemplo: "La diferencia entre grupos fue de magnitud relativa similar en todos los deciles de la
distribución celular (−32 % a −41 % en longitud total; p global por permutación = 0,14), lo que es compatible con una
reducción proporcional de todas las células y no sólo de las más grandes."

## Expresiones que conviene evitar

- "Tendencia" o "tendencia descriptiva" para describir p entre 0,05 y 0,20. En su lugar, dar la dirección, la magnitud
  y el IC.
- Asteriscos, o "significativo" y "no significativo" como resultado principal.
- Presentar N = 23 y 21 (imágenes) o N = 714 y 614 (células) como tamaño muestral.
- Hablar de un "cambio en la forma" de la curva de Sholl o de un fenotipo multivariado: ninguno de los dos se sostiene
  con el animal como unidad.
