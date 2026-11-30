---
name: sholl-analysis
description: "Análisis de Sholl y morfometría de células ramificadas (astrocitos, neuronas, microglía) a partir de un esqueleto y un centro por célula: definiciones de cada métrica, cómo implementarlas y cómo comprobarlas. Las escalas salen de los metadatos de cada imagen."
---

# Análisis de Sholl

Requiere una célula individual, un centro (soma) y un esqueleto o máscara. Sin células individuales no hay Sholl: un resultado por ROI mezcla células.

## Métricas
| Métrica | Definición |
|---|---|
| Intersecciones por radio N(r) | Cruces del esqueleto con un círculo (o esfera) de radio r centrado en el soma |
| Intersección máxima y su radio, muestreados | Máximo de N(r) medido, y el r donde ocurre |
| Valor y radio críticos, ajustados | Del ajuste polinómico (así los define SNT). Son otra medida: no los mezcles con los muestreados |
| Radio de máximo alcance | Mayor r con N(r) > 0 |
| Área bajo la curva | Integral de N(r) sobre r, en µm, en un rango de radios común a todas las células |
| Coeficiente de regresión k | Pendiente de log(N/S) contra r (semilog) o contra log r (log-log), con S el área o volumen de la capa. Decí cuál se usó y con qué rango (por ejemplo P10–P90), informá la razón de determinación y no elijas el método célula por célula |
| Número de procesos primarios | Conviene medirlo cerca del borde del soma, no en r = 0 |

## Implementación
- Radios en µm, con el paso en µm, y `spacing` de los metadatos (skill `image-metadata`). Nunca en píxeles.
- Contá cruces como componentes conexas del esqueleto en cada anillo. Fijá la conectividad.
- Centrá en un punto reproducible. Si la forma del soma es heterogénea, usá el núcleo. Empezá después del soma y probá varios radios iniciales y pasos, porque cambian N(r).
- Si el círculo sale del campo o de la ROI, ese radio está censurado: marcalo o excluí la célula. Si no, N(r) cae por el recorte.
- La forma simple de evitar esa censura es descartar todo núcleo a menos del radio máximo de un borde. Resuelve XY, no Z. Esos núcleos del margen tienen que seguir limitando los territorios de sus vecinos, y si no, una célula se queda con procesos ajenos.
- Dejá el dominio apenas más grande que el radio máximo y recortá después: si no, el último radio se subcuenta.
- El radio máximo no recorta igual con toda máscara: una máscara más sensible lleva más células al último círculo. Si muchas llegan, medí con un radio mayor qué pierde cada métrica. El área bajo la curva y la longitud pasan a ser un mínimo, el radio de máximo alcance deja de informar y la intersección máxima suele cambiar poco, porque ocurre antes.
- La carga depende de la máscara, y bajar un umbral no la sube parejo: sube más en los campos tenues. No compares su nivel entre máscaras, y mirá si el orden de grupos cambia sólo por eso.
- El umbral dentro de cada territorio se adapta al brillo de la célula, pero puede quedarse sólo con el soma y los troncos. Probalo contra un fantoma antes de adoptarlo, junto con una máscara por campo.
- Mirá cuántas células entran por campo: si sigue al brillo, el filtro también selecciona.
- Para el filtro de marcador alrededor del núcleo, calculá el azar: rotá o reflejá los núcleos sobre la misma imagen y mirá cuántos pasan igual.
- La carga por célula con territorio como denominador depende de la densidad de vecinas. Informala junto con un círculo de radio fijo.
- Una proyección suma procesos de planos distintos y puede crear cruces falsos, y depende del grosor proyectado. Si los stacks tienen grosores distintos, usá una losa de grosor fijo y controlá el efecto. Antes de descartar el 3D, comprobá el paso Z que aceptó la literatura para ese marcador: no lo decidas sólo por la relación entre Z y XY.

## Antes de confiar
- Fantomas analíticos: una estrella de k rayos da N(r) = k hasta su longitud, y un círculo no cruza salvo en su radio.
- Comprobá que el borde de una ROI no entre al esqueleto: limpiá fuera de la ROI **después** de esqueletizar, o erosioná el borde.
- Compará con una referencia, como SNT en Fiji, sobre el mismo esqueleto: valida el conteo, no la segmentación. Hay métodos con subconteos grandes: calibrá contra manual si se puede.
- No cuentes Sholl, longitud y uniones como evidencias independientes: en neuronas, Sholl se reproduce desde otras medidas.
- La unidad es la célula dentro del animal: las células de un animal no son réplicas independientes.
- Un marcador de citoesqueleto no llena la célula: el dominio y el volumen que se ven no son los de la célula entera. No lo uses para medir territorios ni solapamiento entre células.
- Cellpose-SAM preentrenado sobre una MIP de GFAP contornea los huecos entre procesos, no las células (16 configuraciones en gfap-sholl). Para detectar astrocitos en GFAP, probá antes un detector entrenado en GFAP (skill `yolov5`), y sin anotación propia no informes su precisión.
