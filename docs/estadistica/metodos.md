# Análisis estadístico: texto de métodos

Este texto está listo para el informe o el paper. Corresponde a `src/astrocitos/inferencia.py`, versión de cálculo 1.
Las cifras de resultados están en `docs/estadistica/auditoria.md`, §9, y se regeneran con
`astrocitos.inferencia.obtener()`, que guarda la salida en `data/resultados/inferencia.json` junto con la huella de las
tablas de entrada, el commit y las versiones.

---

## Métodos estadísticos

**Diseño y unidad experimental.** La unidad experimental fue el animal: 4 animales control y 3 sometidos a hipoxia.
De cada animal se analizaron entre 4 y 8 imágenes confocales (preparados): 23 en el grupo control y 21 en el grupo
hipoxia. De esas imágenes se obtuvieron 1328 astrocitos (714 y 614). Los preparados y las células se consideraron
submuestras del animal y no réplicas independientes. Las imágenes provienen de dos tandas de inmunomarcación
(26-07-23 y 01-08-23), repartidas dentro de cada animal. Dos imágenes de un animal control no tenían registrada su
tanda y se codificaron aparte.

**Agregación.** Para cada métrica morfológica se calculó la mediana de las células de cada preparado. El valor de cada
animal fue la media de las medianas de sus preparados, de modo que cada preparado pesó lo mismo, sin importar cuántas
células aportó. Todas las comparaciones entre grupos se hicieron sobre estos valores por animal (n = 4 y n = 3).

**Estimación.** Para cada métrica se informan:

- la media por grupo;
- la diferencia de medias (hipoxia − control) con su intervalo de confianza del 95 % de Welch, también expresada
  como porcentaje de la media control;
- el tamaño del efecto como g de Hedges, con su intervalo de confianza del 95 % obtenido por inversión de la
  distribución t no central.

**Prueba de hipótesis.** La diferencia de medias se contrastó con una prueba de permutación exacta que recorre las
35 asignaciones posibles de los 7 animales a dos grupos de 4 y 3. El valor p bilateral se definió como el doble del
menor p unilateral. Con este diseño, el menor valor p alcanzable es 2/35 ≈ 0,057. Por lo tanto, ninguna comparación
puede alcanzar un nivel de 0,05, y los resultados se interpretan por la magnitud y la precisión de las estimaciones.

**Métricas principales y comparaciones múltiples.** La longitud total del esqueleto GFAP y el área bajo la curva de
Sholl se designaron como métricas principales. Esta designación se hizo después de explorar los datos y no fue
preregistrada. Los valores p de estas dos métricas se ajustaron por Holm. Las otras 13 métricas se consideran
exploratorias y sus valores p se ajustaron por Benjamini-Hochberg dentro de esa familia.

**Modelo mixto.** Como estimación secundaria se ajustó, para cada métrica y a nivel de célula, un modelo lineal mixto
con estimación por máxima verosimilitud restringida. El modelo incluyó el grupo y la tanda de inmunomarcación como
efectos fijos, y como efectos aleatorios un intercepto por animal y otro por preparado anidado en animal. El
intervalo de confianza y el valor p del efecto de grupo se calcularon con una distribución t de 5 grados de libertad
(7 animales menos 2), porque el grupo varía entre animales y no entre células. Se informan las correlaciones
intraclase de animal y de preparado. También se informan los casos en que el ajuste no convergió o algún componente de
varianza quedó en el límite del espacio de parámetros.

**Análisis de Sholl.** Para cada animal se calculó una curva media: primero la curva media de cada preparado (media de
sus células en cada radio) y luego la media de esas curvas. Para cada grupo se describe la media de las curvas de sus
animales y el rango entre animales en cada radio. La comparación entre grupos se basó en resúmenes por célula llevados
a animal con la misma agregación que el resto de las métricas: área bajo la curva, radio crítico, número máximo de
intersecciones y radio máximo con intersecciones. No se hicieron pruebas radio por radio.

**Análisis multivariado.** Se hizo un análisis de componentes principales descriptivo sobre los valores por animal de
ocho métricas estandarizadas. Los preparados se proyectaron sobre los mismos ejes como referencia visual. No se hizo
ninguna prueba multivariada.

**Potencia.** Con 4 y 3 animales, una prueba t bilateral con α = 0,05 tiene una potencia del 80 % sólo para efectos de
al menos 2,7 desvíos estándar entre animales. Para cada métrica principal se informa cuántos animales por grupo harían
falta para detectar, con esa potencia, un efecto igual al estimado.

**Software.** Python 3.12, con numpy 2.2.6, scipy 1.16.1, pandas 2.3.2 y statsmodels 0.14.5. Los cálculos son
deterministas: las permutaciones son exactas y no hay remuestreo aleatorio.

---

## Resultados: redacción sugerida (con las cifras de la corrida vigente)

En las dos métricas principales, los animales sometidos a hipoxia mostraron valores menores que los controles:

- **Longitud total del esqueleto:** 52,9 contra 79,2 µm. La diferencia fue de −26,3 µm (IC 95 % −68,8 a +16,2), un 33 %
  menor. El g de Hedges fue −0,96 (IC 95 % −2,31 a 0,47) y el p de permutación, 0,11.
- **Área bajo la curva de Sholl:** 35,0 contra 52,9. La diferencia fue de −17,9 (IC 95 % −47,0 a +11,1), un 34 %
  menor. El g fue −0,96 (IC 95 % −2,31 a 0,47) y el p, 0,11.

Los intervalos son amplios e incluyen tanto la ausencia de efecto como reducciones grandes. Con este número de
animales, el estudio no permite concluir que la hipoxia modifique la morfología astrocitaria. Los resultados son
compatibles con una reducción del orden de un tercio, que habría que confirmar en un diseño con más animales por grupo:
unos 19 por grupo para un efecto de esa magnitud, con una potencia del 80 %.

## Expresiones que conviene evitar

- "Tendencia" para valores p entre 0,05 y 0,10.
- Asteriscos o "significativo" o "no significativo" como resultado principal.
- Presentar N = 23 y 21 (preparados) o N = 714 y 614 (células) como tamaño muestral.
- Atribuir a la hipoxia un "cambio en la forma" de la curva de Sholl o un fenotipo multivariado. Con estos datos, ninguna de las dos cosas se sostiene (`auditoria.md`, §4 y P10).
