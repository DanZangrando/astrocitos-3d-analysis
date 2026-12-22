---
name: base-de-datos
description: "La base SQLite del proyecto (data/astrocitos.sqlite): esquema resumido, consultas típicas, qué es fuente de verdad y qué es derivado, cómo actualizarla después de una corrida y cómo cargar la revisión de la especialista. Usar antes de leer o escribir cualquier número del proyecto."
---

# Base de datos del proyecto

Los números viven en `data/astrocitos.sqlite`, versionada en git. Las imágenes y las máscaras siguen siendo TIFF en `data/raw` y `data/processed`. El código es `src/astrocitos/basedatos.py`; la referencia completa, `docs/BASE_DE_DATOS.md`. Si esta skill contradice el código, manda el código.

## Esquema (versión 1)
| Tabla | Qué guarda | Tipo |
|---|---|---|
| `animales` | `id` (carpeta de `data/raw`), `grupo` (`CTL`, `Hypoxia`) | derivado |
| `preparados` | `stem`, `animal`, `imagen`, `salidas`, `tanda`, `vigente` | derivado |
| `corridas` | `huella_entradas`, `parametros_json`, `fecha`, `commit_codigo`, `version_codigo`, `n_celulas` | derivado |
| `celulas` | una fila por astrocito final, clave `(preparado, label)`, `id` estable, `vigente`, métricas con la unidad en el nombre | derivado |
| `sholl` | `celula`, `radio_um`, `intersecciones` | derivado |
| `validaciones` | una muestra o censo: `n_muestra`, `n_poblacion`, `semilla`, `censo`, `procedencia_json` | fuente de verdad |
| `validacion_celulas` | código ciego (`V0001`…), `orden`, `celula` y copia de lo sorteado | fuente de verdad |
| `decisiones` | historial de la app: `revisor`, `decision` (`astrocito`, `no_astrocito`, `no_se`), `comentario`, `fecha` | fuente de verdad |
| `revision_especialista` | la misma forma, con lo que devuelve la especialista por código | fuente de verdad |

Vale la última decisión por `(validacion, codigo, revisor)`: usá las vistas `decisiones_vigentes` y `revision_especialista_vigente`, no las tablas crudas.

## Leer
- Siempre en sólo lectura: `sqlite3.connect("file:data/astrocitos.sqlite?mode=ro", uri=True)` y `pandas.read_sql_query`, o `sqlite3 -readonly -header -column data/astrocitos.sqlite "…"`.
- Filtrá `celulas.vigente = 1` y uní con `preparados` y `animales` para tener grupo y animal. La unidad experimental es el animal.
- Antes de citar una cifra, mirá de qué corrida sale (`celulas.corrida` → `corridas`).

```sql
-- Células por animal en la corrida vigente
SELECT a.grupo, a.id AS animal, COUNT(*) AS celulas
FROM celulas c JOIN preparados p ON p.stem = c.preparado JOIN animales a ON a.id = p.animal
WHERE c.vigente = 1 GROUP BY a.grupo, a.id;

-- Resultado de la revisión, por grupo, de un revisor en una validación
SELECT vc.grupo, d.decision, COUNT(*) AS celulas
FROM decisiones_vigentes d JOIN validacion_celulas vc USING (validacion, codigo)
WHERE d.validacion = :validacion AND d.revisor = :revisor GROUP BY vc.grupo, d.decision;

-- Códigos sin decisión de ese revisor (lo que falta revisar)
SELECT vc.codigo FROM validacion_celulas vc
LEFT JOIN decisiones_vigentes d ON d.validacion = vc.validacion AND d.codigo = vc.codigo AND d.revisor = :revisor
WHERE vc.validacion = :validacion AND d.codigo IS NULL;

-- Desacuerdos de la especialista con un revisor
SELECT r.codigo, r.decision AS especialista, d.decision AS revisor, r.comentario
FROM revision_especialista_vigente r
LEFT JOIN decisiones_vigentes d ON d.validacion = r.validacion AND d.codigo = r.codigo AND d.revisor = :revisor
WHERE r.validacion = :validacion AND r.decision IS NOT d.decision;
```

## La validación
- La validación final es un **censo**: `validaciones.censo = 1`, las 1328 células que el método seleccionó, revisadas a mano a ciegas. No se revisan los descartados: se valida que lo medido sean astrocitos (precisión), no la sensibilidad. Con censo no hay incertidumbre de muestreo sobre el conjunto medido; sí la hay entre revisores y en los `no_se`, que se informan aparte.
- Una validación con `censo = 0` es una muestra anterior: no la mezcles con el censo.
- La revisión del 100 % no está completa mientras haya códigos sin decisión. El revisor `PRUEBA` es de prueba: no lo cites como resultado.

## Escribir
- Nunca a mano (ni con `sqlite3`, ni con DB Browser, ni editando los CSV espejo para "arreglar" algo). Todo pasa por `astrocitos.basedatos`.
- Después de una corrida oficial: `.venv/bin/python -m astrocitos.basedatos actualizar`. Es idempotente: si la huella de las entradas no cambió, no toca nada. `--sin-corrida` sólo trae decisiones nuevas de los CSV; `--forzar` recarga células aunque la huella sea la misma.
- Las decisiones de la app las escribe `validacion.decidir`. Las salidas de calibración (`data/calibracion/`) no se cargan.
- Las células que dejan de estar en la corrida quedan con `vigente = 0`, no se borran: las validaciones las siguen nombrando.
- Un resultado nuevo que haya que guardar (una tabla de métricas, un resumen) se agrega como migración nueva en `basedatos.py`, con su test, y no como un CSV suelto.

### Cargar la revisión de la especialista
1. `python -m astrocitos.informe_validacion <validacion> <revisor>` escribe el PDF en `data/validacion/<validacion>/`. No dice grupo ni animal.
2. Ella devuelve, por código, sólo los desacuerdos. Pasalos a un CSV con `codigo, revisor, decision, comentario, fecha` (fecha ISO 8601 con zona). Un código que no comenta se toma como acuerdo: si hace falta registrarlo, que sea explícito y se diga.
3. Cargá con:

```python
import pandas as pd
from astrocitos import basedatos

with basedatos.abrir() as con, con:
    basedatos.guardar_decisiones(con, "<validacion>", pd.read_csv("revision.csv", dtype=str), tabla="revision_especialista")
```

Un código que no esté en `validacion_celulas` falla por clave foránea: no lo corrijas inventando el código, preguntá.

## WAL y git
- `conectar()` activa `foreign_keys = ON` y `journal_mode = WAL`. Los `-wal` y `-shm` no se versionan.
- Antes de commitear la base: app detenida, o `python -m astrocitos.basedatos conteos`, que cierra con checkpoint. Un diff de la base no se lee: el cambio se ve en los CSV espejo de `data/validacion/` y en `conteos`.
