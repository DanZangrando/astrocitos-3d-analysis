# Validación manual de la selección de astrocitos

Herramienta: página **Validación** de la app, módulo `src/astrocitos/validacion.py`, datos en `data/validacion/<muestra>/`.

## Qué se quiere mostrar

El pipeline no busca encontrar *todos* los astrocitos de cada imagen. Busca quedarse con un conjunto de células de las que
estemos seguros que son astrocitos, elegidas con la **misma regla automática** en todas las imágenes y en las dos
condiciones, para medir su morfología. Elegirlas a mano (qué campo, qué célula, dónde poner la máscara) introduce el sesgo de
quien elige; una regla fija con parámetros escritos lo evita, pero hay que mostrar que lo que elige son astrocitos.

Por eso se valida **lo que el método seleccionó**: una muestra al azar de los astrocitos finales, revisada a ciegas.

## La regla que se valida

Para cada núcleo segmentado en 3D (Cellpose), se mide la **intensidad media de GFAP en una cáscara perinuclear de 3 µm**
(el núcleo dilatado 3 µm, sin el núcleo). El núcleo es candidato si esa media supera **la media del fondo de la misma imagen
más 0,6 desvíos estándar del fondo** (fondo = vóxeles fuera de la máscara de Otsu del GFAP). Además, el centro tiene que
estar a 40 µm o más del borde de la imagen (para que el Sholl entre completo) y el núcleo tiene que medir 40 µm³ o más.
Los parámetros son los de `config/parametros.json` y se comprobaron sobre los datos: en dos preparados, el corte entre
candidatos y no candidatos cae en fondo + 0,58 a 0,63 DE, y la media guardada coincide con la de una cáscara de 3 µm.

El umbral es relativo al fondo de cada imagen, no un valor absoluto: una imagen más brillante u oscura no cambia la regla.

## Qué se estima

Cada célula de la muestra se clasifica a mano como *astrocito*, *no astrocito* o *no se puede decidir*. Con eso:

| Cantidad | Definición | Para qué |
|---|---|---|
| **Precisión** (valor predictivo positivo) | P(es astrocito \| el método lo eligió) | Cuántos de los astrocitos medidos lo son |
| **Tasa de falsos descubrimientos** | P(no es astrocito \| el método lo eligió) = 1 − precisión | Cuánta contaminación hay en lo medido |
| Falsos esperados | N × (1 − precisión), con su intervalo | Cuántas células, de todas las medidas, no serían astrocitos |
| Precisión por grupo y su diferencia | Control contra hipoxia | Que la contaminación no difiera entre condiciones |
| Precisión por animal | | Que ningún animal se aparte |

Intervalos: Clopper-Pearson exacto para cada proporción y Newcombe (score híbrido) para la diferencia entre grupos. Las
células *no se puede decidir* se informan aparte y con los dos extremos (todas falsas y todas verdaderas).

## Qué no se estima, y por qué no hace falta

Sólo se revisan las células que el método **eligió**. Las que descartó no se muestran a quien revisa. Por lo tanto:

- **No se estima la sensibilidad** (cuántos astrocitos de la imagen encontró) **ni el valor predictivo negativo** (cuántos de
  los descartados no eran astrocitos). Para eso habría que revisar núcleos descartados, y el diseño no lo hace a propósito.
- **"Verdadero dado que el método dio falso" no es un caso de la validación**: si el método dice que no, la célula no se mide
  ni se valida. No forma parte del resultado.

No hace falta porque la pregunta del trabajo no es cuántos astrocitos hay, sino **cómo es la morfología de los astrocitos**.
Para eso importa que lo medido sean astrocitos (precisión) y que se elija igual en las dos condiciones. Un astrocito que el
método no eligió no se mide, pero no contamina la comparación. Lo que asegura la comparabilidad es el muestreo: el mismo protocolo
de regiones y preparados en las dos condiciones (de 4 a 8 preparados por animal), con la misma regla en todos.

## Diseño de la muestra

- **Al azar y estratificada por animal**, en proporción a los astrocitos finales de cada uno, con una semilla que queda guardada
  (`procedencia.json`). Así la muestra tiene la misma composición que lo que se midió.
- **A ciegas**: cada célula lleva un código (`V0001`…) en un orden al azar; la app no muestra grupo, animal ni preparado.
- **Lo que ve quien revisa**: tres paneles de 60 µm centrados en el núcleo, y la curva de Sholl de la célula.
  1. GFAP sola, proyección máxima de los planos del núcleo ± 3 µm, con marcas que señalan el núcleo.
  2. DAPI + GFAP de los mismos planos, con el contorno del núcleo.
  3. Lo que se midió: la proyección 2D de GFAP que usa el Sholl, el esqueleto de esa célula y los círculos de Sholl cada
     5 µm. Al lado, la curva de Sholl y las medidas del esqueleto.

  La decisión es si la célula es un astrocito; ver su esqueleto y su Sholl permite además notar si lo medido pertenece a
  otra célula, y anotarlo. No se dibuja la cáscara ni se muestra la intensidad medida: se decide mirando la célula, no la
  regla de selección. Nada de lo que se muestra dice el grupo ni el animal.
- **Dos revisores** (recomendado): revisan los mismos códigos por separado; se informa el acuerdo y el kappa de Cohen. La
  decisión final es la unánime; si discrepan, la célula cuenta como *no se puede decidir*.
- **Tamaño**: la app sugiere cuántas células revisar para un intervalo de ± 5, 3 o 2 puntos con una precisión esperada de 0,9.
  Con los 1328 astrocitos actuales son 126, 299 y 524 células; con 7000 serían 136, 365 y 770.

La herramienta da además, por animal, la **fracción de núcleos que el método eligió** (astrocitos finales sobre núcleos lejos
del borde). Es descriptiva: muestra si la regla elige en proporciones parecidas en los dos grupos.

## Texto para métodos (borrador)

> La selección de astrocitos se validó por inspección visual a ciegas. De los N astrocitos analizados se extrajo una muestra
> aleatoria de n células, estratificada por animal en proporción a su número de células (semilla fija). Cada célula se
> presentó con un código, sin grupo ni animal, como la proyección máxima de los planos del núcleo ± 3 µm (GFAP y DAPI + GFAP
> con el contorno nuclear) junto con su esqueleto y su curva de Sholl, y [dos revisores] la clasificaron de forma independiente como astrocito, no astrocito o
> indeterminada. Se estimó la precisión (valor predictivo positivo) de la selección como la proporción de astrocitos entre las
> células clasificadas, con intervalos de confianza exactos de Clopper-Pearson, en total, por grupo y por animal; la diferencia
> entre grupos se estimó con el intervalo de Newcombe. Como el objetivo del método es seleccionar con alta precisión
> astrocitos en los que medir la morfología, y no detectar todos los astrocitos de cada campo, no se estimó la sensibilidad.

## Respuesta posible a un revisor (borrador)

> *¿Cómo saben que las células analizadas son astrocitos, y por qué no informan la sensibilidad del método?*
>
> La selección es automática, con una regla fija aplicada igual en todas las imágenes y condiciones (GFAP en una cáscara
> perinuclear de 3 µm por encima del fondo de cada imagen), para evitar la selección manual de células. Validamos esa regla
> revisando a ciegas una muestra aleatoria estratificada de las células seleccionadas: la precisión fue X % (IC 95 % a–b), es
> decir, una tasa de falsos descubrimientos de Y %, sin diferencias entre control (X₁ %) e hipoxia (X₂ %; diferencia d, IC
> 95 % c–e). El objetivo del método no es contar astrocitos sino medir la morfología de astrocitos identificados con
> seguridad; los astrocitos que el método no selecciona no se miden y no afectan la comparación, que se hace con el mismo
> protocolo de muestreo de regiones y preparados en las dos condiciones y con la misma regla en todas las imágenes.

Los valores X, a, b… salen de la pestaña de resultados de la app (o de `GET /api/validacion/<muestra>/resultados`), una vez
revisada la muestra completa.
