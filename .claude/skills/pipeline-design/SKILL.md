---
name: pipeline-design
description: "Cómo diagramar un proyecto de cuantificación de imágenes en un pipeline.yaml, repartir los pasos entre agentes y definir qué control comprueba cada paso. Usar al empezar un proyecto o al cambiar su método."
---

# Diseñar un pipeline

## Orden
1. **Pregunta:** qué se quiere saber, y qué resultado la refutaría.
2. **Datos:** experimentos independientes, condiciones, controles y su adquisición. Decí el n real.
3. **Canales:** marcador, qué marca, láser y banda, y solapamientos.
4. **Metadatos:** `imaging-qc` los extrae antes de decidir nada.
5. **Preprocesamiento:** qué se hace con cada canal y para qué.
6. **Pasos:** uno por decisión que se pueda comprobar, con entradas, salidas, parámetros, agente, skills y control.
7. **Controles que faltan:** decilo antes de analizar.

## El grafo
El diagrama vive en `pipeline.yaml`, y lo mismo lo dibuja el panel y lo leen los agentes.

- `graph.nodes`: cada nodo tiene `id`, `type` y `label`. Tipos: `imagen`, `canal`, `preproceso`, `herramienta`, `mascara`, `dato`.
- Una `herramienta` además declara `agent`, `skills`, `needs` (qué metadatos lee), `params` y `control` (`status`: `hecho`, `parcial` o `sin control`; `detail`).
- `graph.edges`: `{from, to}`. **Dos pasos sin camino entre ellos pueden correr en paralelo.** Un paso sólo arranca cuando existe todo lo que recibe.
- `measures`: cada medida dice `from`, de qué nodos sale (máscara, canal, imagen procesada o dato), y `description`.
- `oversight`: agentes que supervisan todo el proceso, con `when` y `checks`. No son nodos.

`PIPELINE.md` es el mismo grafo en orden, generado al arrancar el proyecto. Manda `pipeline.yaml`.

Cómo leerlo al trabajar: buscá los nodos con tu agente, comprobá que exista lo que reciben, hacé lo que entregan y no toques lo demás. Si hace falta un paso que no está, pedí que se agregue.

## Reglas
- Todo paso tiene un `control`. Si no hay, se escribe `sin control`: no se esconde.
- Todo paso que mide en unidades físicas declara `needs` y lee la calibración de los metadatos.
- Los parámetros son editables y tienen un valor por defecto justificado.
- Empezá por los agentes existentes. Un agente nuevo se justifica si necesita otros permisos, controla a otro de forma independiente o ya falla por saber demasiado. Una herramienta nueva suele ser sólo una skill.
- Antes de ejecutar, `methods-evidence-reviewer` contrasta el método con la literatura y `protocol-auditor` revisa el diagrama.
- Un paso planificado se dice en su `label` y su `detail`, con `control.status: sin control`, hasta que esté en el código.
- `PIPELINE.md` se regenera con `graphToMarkdown`: una sección agregada a mano se desincroniza.
- Lo que ya no corre se marca como rama de comparación en su `label` y su `detail`, o se quita. Las entradas de cada nodo son las que lee el código, no las de un método anterior.
- Las cifras de un `control` dicen de qué corrida salen. Una cifra de otra corrida o de otro parámetro lo aclara.
- Si la app lee el grafo, los `id` son un contrato: antes de renombrar un nodo o agregar una `herramienta`, buscá su uso en el código de la app.
- Mirá `recipes/`, como punto de partida. Los valores se eligen de nuevo.

## Cuantificar y visualizar son dos rutas
Con imágenes que no entran en memoria:
- **Cuantificación:** a resolución nativa, por losas o bloques. De ahí sale toda medida.
- **Visualización:** niveles reducidos de una pirámide OME-Zarr para navegar. Las máscaras, por máximos, conservan lo fino a la vista y por eso nunca sirven para medir. Ver `ome-zarr-napari`.
- **Un solo sentido:** las máscaras nativas se reducen para mirarlas. Nada de lo reducido vuelve.
- En el grafo, los nodos declaran `track: visualizacion`, `cuantificacion` o `comun`. `npm run check` falla si un nodo de visualización alimenta a otro de otra ruta, o si una medida sale de él.
- Un paso que necesite poca resolución, como registrar a un atlas, usa una copia propia de la ruta de cuantificación, por promedio y con su escala.
- Los archivos de cada ruta van en carpetas distintas, y las funciones de medida reciben la escala como argumento y rechazan lo reducido.

## Formato
Copiá `projects/_plantilla/pipeline.yaml`, o dibujalo en **Proyectos → Dibujar el diagrama**. Validá con `npm run check`. Las tres cosas, y `recipes/`, están en el repositorio de agentes (`$CLAUDE_AGENTS`, la carpeta donde lo clonaste), no en el proyecto; `npm run check` revisa sólo los proyectos de ese repositorio.

Desde la raíz de un proyecto, para validar con `validateGraph` y regenerar:

```bash
.venv/bin/python -c "import yaml,json;print(json.dumps(yaml.safe_load(open('pipeline.yaml'))))" | node --input-type=module -e "import {validateGraph as v, graphToMarkdown as g} from '$CLAUDE_AGENTS/src/lib/graph.mjs'; import fs from 'node:fs'; const p=JSON.parse(fs.readFileSync(0)); console.error(v(p)); fs.writeFileSync('PIPELINE.md',g(p))"
```
