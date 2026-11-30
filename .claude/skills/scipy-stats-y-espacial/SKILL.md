---
name: scipy-stats-y-espacial
description: "scipy 1.18.1 (stats, spatial.cKDTree) y networkx 3.7 — estadística descriptiva con intervalos por bootstrap, permutaciones, vecinos espaciales y grafos. Usar al trabajar con esta herramienta. No trae datos de ningún proyecto: la calibración sale siempre de la imagen."
---

# Estadística y análisis espacial

## Versiones y fuentes
- `pinned: scipy==1.18.1`
- `pinned: networkx==3.7`
- Documentación: scipy no publica sitio para 1.18.1; usar https://docs.scipy.org/doc/scipy-1.18.0/reference/stats.html
  (misma serie menor) y verificar en el código instalado (`.venv/lib/python3.12/site-packages/scipy/stats/`).
  networkx: https://networkx.org/documentation/networkx-3.7/
- **statsmodels no está instalado.** Para modelos mixtos (`MixedLM`) hay que agregarlo a `pyproject.toml` y
  fijar su versión. Sólo tiene sentido con más de un experimento independiente.

## Reglas, antes que cualquier función
- Con un solo experimento no hay inferencia entre condiciones: campos y células son submuestras. Fijate el n de cada proyecto.
- Nunca p-valores con organelos o vóxeles como réplicas.
- Preferí estimación con intervalo, y decí siempre a qué nivel está (experimento, campo, célula u organelo).

## scipy.stats útil
- `stats.bootstrap((x,), np.median, n_resamples=..., method="BCa", rng=np.random.default_rng(seed))`: intervalo de
  una estadística. En 1.18 se usa `rng`; `random_state` sigue en la firma por compatibilidad. Remuestreá **la
  unidad correcta**: células o campos, no organelos.
- `stats.permutation_test(data, statistic, permutation_type=..., n_resamples=..., rng=...)`: test de permutación genérico.
- `stats.mannwhitneyu(x, y, method="auto")`: el δ de Cliff se obtiene como `2U/(n1·n2) − 1`, sin matrices.
- `stats.pearsonr`, `stats.spearmanr`: en colocalización, siempre dentro de la **unión de máscaras**.

## Vecindad espacial
- `scipy.spatial.cKDTree(coords_um)`:
  - `.query(x, k)` → k vecinos (la primera columna es el propio punto si `x` son los mismos puntos).
  - `.query_pairs(r, output_type="ndarray")` → pares a ≤ r.
  - Las coordenadas tienen que estar en µm (centroides de `regionprops` con `spacing`).
- networkx: `nx.attribute_assortativity_coefficient(G, "label")`, `nx.connected_components`. Para muchas permutaciones, los arrays de aristas son más rápidos.

## Reproducibilidad
- Toda corrida estadística o de permutación se guarda con semilla, número de repeticiones y procedencia.

## Tablas para un modelo mixto ajeno
- Una clave por nivel: si `campo` o `cria` se repiten entre grupos, no sirven como factor. Leé esas columnas como texto (`01` pierde el cero).
- Si cada grupo tiene una sola cría, `(1|cria)` y `grupo` están confundidos: ningún modelo los separa.
- Células efectivas: `sum(n_j / (1 + (n_j - 1) * ICC))`, con el ICC dentro de grupo y remuestreando campos dentro de grupo. Con pocos campos el intervalo es orientativo, y sólo describe submuestras: no son réplicas.
- Unidades sin filas: comprobá si faltan al azar, comparando su medida a nivel de campo con las demás. Mirá también ceros y asimetría de cada respuesta.
