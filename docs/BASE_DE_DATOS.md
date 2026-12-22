# Base de datos del proyecto

Los números del proyecto viven en una base SQLite única: `data/astrocitos.sqlite`. Las imágenes crudas y las máscaras siguen
siendo archivos TIFF en `data/raw` y `data/processed`; la base guarda la tabla de lo que hay (animales, preparados), las
medidas por célula, las curvas de Sholl y todo lo de la validación a ciegas.

El código está en `src/astrocitos/basedatos.py` y usa sólo la biblioteca estándar (`sqlite3`), sin ORM.

## Por qué SQLite

- **Un solo archivo, en git.** El proyecto versiona `data/raw` y `data/processed` a propósito, para que al clonar esté todo.
  La base va igual: se clona y se puede consultar. No hace falta un servidor.
- **Claves foráneas y restricciones.** Una decisión no puede apuntar a un código que no está en la muestra, una decisión sólo
  puede ser `astrocito`, `no_astrocito` o `no_se`, y una célula es única por `(preparado, label)`. Con CSV sueltos eso no se
  controlaba.
- **Escrituras atómicas y concurrentes.** Con el diario WAL la app puede leer mientras se guarda una decisión, y una decisión
  se guarda entera o no se guarda.
- **Se lee desde cualquier lado:** la línea de comandos `sqlite3`, pandas (`read_sql_query`), R (`RSQLite`), DB Browser for
  SQLite.

En git se guarda sólo `data/astrocitos.sqlite`. Los archivos `-wal` y `-shm` son del diario de una conexión abierta y están en
`.gitignore`; `actualizar` hace un *checkpoint* al terminar para que todo quede en el archivo principal. Antes de commitear la
base conviene que la app esté detenida (o correr `python -m astrocitos.basedatos conteos`, que también cierra limpio).

## Qué es fuente de verdad y qué es derivado

| Tipo | Tablas | De dónde sale | Si se pierde |
|---|---|---|---|
| **Fuente de verdad** | `validaciones`, `validacion_celulas`, `decisiones`, `revision_especialista` | Lo que sorteó la app y lo que decidieron las personas | No se puede recalcular: hay que cuidarlo |
| **Derivado** | `animales`, `preparados`, `corridas`, `celulas`, `sholl` | `data/raw` y la corrida oficial en `data/processed` | Se rehace con `actualizar` |

Las carpetas `data/validacion/<id>/` siguen existiendo como **exportación espejo** de la validación: `muestra.csv`,
`decisiones.csv` (el historial completo, reescrito en cada decisión) y `procedencia.json`. Sirven para ver los cambios en un
diff de git y para abrirlas en una planilla. Si un espejo cambia por fuera de la base (otra copia de la app, un `git pull`, una
edición a mano), la próxima lectura lo incorpora:

- las decisiones se **suman** sin duplicar, con la clave `(validación, código, revisor, fecha, decisión)`; nunca se borran;
- las filas de `muestra.csv` se reemplazan por código;
- la base recuerda el sha256 de cada espejo que ya incorporó (tabla `espejos`), así que un espejo que no cambió no se relee.

Antes de reescribir `decisiones.csv`, la app incorpora lo que el archivo tenga de más, de modo que reescribir el espejo nunca
pierde una decisión que alguien agregó al CSV.

## Cómo se actualiza

```bash
.venv/bin/python -m astrocitos.basedatos actualizar          # células, Sholl y validaciones
.venv/bin/python -m astrocitos.basedatos actualizar --sin-corrida   # sólo traer decisiones nuevas de los CSV
.venv/bin/python -m astrocitos.basedatos actualizar --forzar  # recargar células aunque la corrida no haya cambiado
.venv/bin/python -m astrocitos.basedatos conteos             # filas por tabla
```

`actualizar` es idempotente. Calcula la huella de las entradas (`inferencia.huella()`: lista de preparados y contenido de
`skeletons/summary.csv`, `sholl_summary.csv`, `03_nucleus_metrics.csv` y `sholl_2d_native.csv`); si es la de la corrida ya
cargada, no toca las células y el archivo de la base no cambia. Si cambió, registra una corrida nueva y recarga las células:
cada célula conserva su `id` entero (clave `(preparado, label)`), y las que ya no están en la corrida quedan con `vigente = 0`
en lugar de borrarse, para que las muestras de validación que las nombran sigan apuntando a algo.

La app (FastAPI) escribe en la base al crear una muestra y en cada decisión (`validacion.crear_muestra`, `validacion.decidir`),
y lee de la base en todo lo demás. Las células y el Sholl que usan los análisis (`inferencia`, `celulas`, `resumen`) todavía se
leen de los CSV de `data/processed`; la base tiene una copia para consultar.

## Esquema (versión 1)

La tabla `esquema` guarda qué versiones se aplicaron. Cada migración es idempotente (`CREATE ... IF NOT EXISTS`) y se aplica
sola al abrir la base con `basedatos.conectar()`, que además activa `PRAGMA foreign_keys = ON` y `journal_mode = WAL`.

Las columnas con longitud, área o volumen llevan la unidad en el nombre (`_um`, `_um2`, `_um3`). Las métricas por célula usan
los mismos nombres que `inferencia.tablas()` / `resumen.tabla_celulas`, para poder unir una consulta con el resto del código.

### `animales`

| Columna | Tipo | Qué es |
|---|---|---|
| `id` | TEXT PK | La carpeta `data/raw/<grupo>/<id>` (p. ej. `CTL 1-2`, `hip 4-8`) |
| `grupo` | TEXT | `CTL` o `Hypoxia` |

### `preparados`

| Columna | Tipo | Qué es |
|---|---|---|
| `stem` | TEXT PK | Nombre del archivo crudo sin extensión; también nombra su carpeta en `data/processed` |
| `animal` | TEXT → `animales.id` | |
| `imagen` | TEXT | Ruta de la imagen cruda, relativa a la raíz del repo |
| `salidas` | TEXT | Carpeta de la corrida oficial, relativa a la raíz |
| `tanda` | TEXT | Tanda de inmunomarcación (`26-07-23`, `01-08-23`) |
| `vigente` | INTEGER | 0 si el archivo ya no está en `data/raw` |

### `corridas`

| Columna | Tipo | Qué es |
|---|---|---|
| `id` | INTEGER PK | |
| `huella_entradas` | TEXT UNIQUE | `inferencia.huella()` |
| `parametros_json` | TEXT | `config/parametros.json` al cargar |
| `fecha` | TEXT | Primera carga con esa huella (ISO 8601) |
| `commit_codigo` | TEXT | Commit de git (con `+cambios` si había cambios sin commitear en `src`) |
| `version_codigo` | TEXT | Versión del paquete `astrocitos` |
| `n_celulas` | INTEGER | Células que traía la corrida |

### `celulas`

Un astrocito final (los que se miden).

| Columna | Tipo | Qué es |
|---|---|---|
| `id` | INTEGER PK | Estable entre recargas |
| `preparado` | TEXT → `preparados.stem` | |
| `label` | INTEGER | Etiqueta en `04_final_astrocytes_mask.tif` |
| `corrida` | INTEGER → `corridas.id` | Última corrida en la que apareció |
| `vigente` | INTEGER | 0 si ya no está en la corrida oficial |
| `centroid_y_um`, `centroid_x_um` | REAL | Centroide del núcleo en µm |
| `nucleus_volume_um3`, `nucleus_sphericity`, `nuclear_area_um2` | REAL | Núcleo |
| `shell_gfap_mean`, `gfap_threshold`, `dist_to_border_um`, `is_near_border`, `is_astrocyte_candidate` | | Selección (cáscara de GFAP, borde) |
| `skeleton_length_um`, `skeleton_pixels`, `territory_area_um2`, `n_branches`, `total_branch_length_um`, `n_endpoints`, `n_junctions`, `n_connected_components` | | Esqueleto |
| `mean_branch_length_um`, `branch_length_median_um`, `branch_length_p25_um`, `branch_length_p75_um`, `branch_length_std_um`, `branch_length_cv` | REAL | Longitud de ramas |
| `tortuosity_mean`, `tortuosity_max`, `tortuosity_std`, `ramification_index`, `termination_index` | REAL | Índices (sin unidad) |
| `critical_radius_um`, `peak_intersections`, `auc`, `sholl_radio_max_um` | REAL | Resumen de Sholl (`auc` en cruces·µm) |

Restricción: `UNIQUE (preparado, label)`.

### `sholl`

Curva de Sholl por célula (`sholl_2d_native.csv`, la que usan los análisis).

| Columna | Tipo | Qué es |
|---|---|---|
| `celula` | INTEGER → `celulas.id` | |
| `radio_um` | REAL | Radio desde el centro |
| `intersecciones` | REAL | Cruces del esqueleto con el círculo |

Clave primaria `(celula, radio_um)`.

### `validaciones`

Una muestra de `data/validacion/<id>/`.

| Columna | Tipo | Qué es |
|---|---|---|
| `id` | TEXT PK | La carpeta, p. ej. `2026-12-22_todas_s20261222` |
| `n_muestra` | INTEGER | n: células sorteadas |
| `n_poblacion` | INTEGER | N: astrocitos finales al sortear (SQLite no distingue `n` de `N` en nombres de columna) |
| `semilla` | INTEGER | |
| `censo` | INTEGER | 1 si n = N |
| `huella_poblacion` | TEXT | Huella de la lista de células de la que se sorteó |
| `creada`, `nota` | TEXT | |
| `procedencia_json` | TEXT | `procedencia.json` completo |

### `validacion_celulas`

Las células de cada muestra, con su código ciego.

| Columna | Tipo | Qué es |
|---|---|---|
| `validacion` | TEXT → `validaciones.id` | |
| `codigo` | TEXT | `V0001`… |
| `orden` | INTEGER | Orden al azar en que se revisa |
| `celula` | INTEGER → `celulas.id` | NULL si la célula ya no está en la base |
| `grupo`, `carpeta`, `preparado`, `label`, `centroid_y_um`, `centroid_x_um` | | Copia de la muestra como se sorteó: sigue legible aunque se rehaga la corrida |

Clave primaria `(validacion, codigo)`.

### `decisiones` y `revision_especialista`

Las dos tablas tienen la misma forma. `decisiones` son las de la app; `revision_especialista` es para cargar lo que devuelva
la especialista, por código de la muestra.

| Columna | Tipo | Qué es |
|---|---|---|
| `id` | INTEGER PK | Orden de llegada |
| `validacion`, `codigo` | → `validacion_celulas` | |
| `revisor` | TEXT | |
| `decision` | TEXT | `astrocito`, `no_astrocito` o `no_se` |
| `comentario` | TEXT | |
| `fecha` | TEXT | ISO 8601 con zona horaria |

Se guarda todo el historial; **vale la última decisión por (validación, código, revisor)**. Las vistas `decisiones_vigentes` y
`revision_especialista_vigente` ya filtran eso. Restricción: `UNIQUE (validacion, codigo, revisor, fecha, decision)`, que es
lo que hace idempotente la importación.

Para cargar la revisión de la especialista desde un CSV con columnas `codigo, revisor, decision, comentario, fecha`:

```python
import pandas as pd
from astrocitos import basedatos

with basedatos.abrir() as con, con:
    basedatos.guardar_decisiones(con, "2026-12-22_todas_s20261222", pd.read_csv("revision.csv", dtype=str), tabla="revision_especialista")
```

### `espejos`

`ruta` (relativa a `data/`) y `sha256` de cada archivo espejo que la base ya incorporó o escribió.

## Consultas de ejemplo

Desde la terminal:

```bash
sqlite3 -header -column data/astrocitos.sqlite \
  "SELECT a.grupo, a.id AS animal, COUNT(DISTINCT p.stem) AS preparados, COUNT(*) AS celulas
   FROM celulas c JOIN preparados p ON p.stem = c.preparado JOIN animales a ON a.id = p.animal
   WHERE c.vigente = 1 GROUP BY a.grupo, a.id ORDER BY a.grupo, a.id"
```

Desde Python, abrir en sólo lectura para no tocar el archivo:

```python
import sqlite3
import pandas as pd

con = sqlite3.connect("file:data/astrocitos.sqlite?mode=ro", uri=True)
```

**Cuántas células confirmó la revisión, por grupo** (última decisión de un revisor en una validación):

```python
pd.read_sql_query("""
    SELECT vc.grupo, d.decision, COUNT(*) AS celulas
    FROM decisiones_vigentes d
    JOIN validacion_celulas vc ON vc.validacion = d.validacion AND vc.codigo = d.codigo
    WHERE d.validacion = '2026-12-22_todas_s20261222' AND d.revisor = 'PRUEBA'
    GROUP BY vc.grupo, d.decision ORDER BY vc.grupo, d.decision""", con)
```

**Métricas de las células aceptadas**, para rehacer un análisis sólo con ellas:

```python
pd.read_sql_query("""
    SELECT c.id, a.grupo, a.id AS animal, c.preparado, c.label, c.total_branch_length_um, c.auc
    FROM decisiones_vigentes d
    JOIN validacion_celulas vc ON vc.validacion = d.validacion AND vc.codigo = d.codigo
    JOIN celulas c ON c.id = vc.celula
    JOIN preparados p ON p.stem = c.preparado JOIN animales a ON a.id = p.animal
    WHERE d.validacion = '2026-12-22_todas_s20261222' AND d.revisor = 'PRUEBA' AND d.decision = 'astrocito'""", con)
```

**Curva media de Sholl por grupo** (media de todas las células en cada radio; descriptiva, la unidad experimental es el animal):

```python
pd.read_sql_query("""
    SELECT a.grupo, s.radio_um, AVG(s.intersecciones) AS intersecciones, COUNT(*) AS celulas
    FROM sholl s JOIN celulas c ON c.id = s.celula
    JOIN preparados p ON p.stem = c.preparado JOIN animales a ON a.id = p.animal
    WHERE c.vigente = 1 GROUP BY a.grupo, s.radio_um ORDER BY a.grupo, s.radio_um""", con)
```

**Acuerdo entre la especialista y un revisor**, código por código:

```python
pd.read_sql_query("""
    SELECT r.codigo, r.decision AS especialista, d.decision AS revisor
    FROM revision_especialista_vigente r
    LEFT JOIN decisiones_vigentes d ON d.validacion = r.validacion AND d.codigo = r.codigo AND d.revisor = 'PRUEBA'
    WHERE r.validacion = '2026-12-22_todas_s20261222'""", con)
```
