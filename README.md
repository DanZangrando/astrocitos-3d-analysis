# Análisis Morfológico 3D de Astrocitos

Plataforma interactiva para la reconstrucción, segmentación y análisis morfológico automatizado de astrocitos a partir de imágenes de microscopía confocal.

Este proyecto implementa un pipeline robusto para caracterizar la reactividad astrocitaria bajo condiciones experimentales (e.g., Hipoxia vs Control) utilizando biomarcadores topológicos validados.

## Características Principales

*   **Pipeline Unificado**: Desde la imagen cruda (`.tif`/`.lif`) hasta la estadística, en 4 pasos estandarizados.
*   **Segmentación Híbrida**: Combina **Cellpose** (Deep Learning) para núcleos y algoritmos de umbralización adaptativa para procesos gliales.
*   **Análisis Topológico 2D Nativo**: Proyección inteligente y esqueletización basada en grafos para máxima resolución espacial.
*   **Biomarcadores Robustos**: Cuantificación precisa de complejidad, volumen y ramificación.
*   **Interfaz Interactiva**: Next.js y FastAPI sobre un paquete Python, con Napari para la revisión en 3D.
*   **Comparación entre grupos**: inferencia con el animal como unidad experimental (4 CTL y 3 hipoxia), con permutación exacta, Holm y sensibilidad.

## Pipeline de Análisis

1.  **Calibración y Visualización**: Definición de escala física (µm/px) y control de calidad.
2.  **Segmentación Nuclear**: Identificación de núcleos (DAPI) con Cellpose.
3.  **Filtrado de Candidatos**: Selección de astrocitos mediante colocalización de GFAP y volumen físico.
4.  **Esqueletización y Sholl**:
    *   Definición de territorios celulares (Voronoi).
    *   Análisis de Sholl (intersecciones radiales).
    *   Topología de grafos (ramas y uniones).

## Biomarcadores Clave

El análisis se centra en 4 métricas validadas para describir la morfología astrocitaria:

| Métrica | Significado Biológico |
| :--- | :--- |
| **Radio Crítico (Sholl)** | Distancia de máxima arborización (expansión espacial). |
| **Índice de Ramificación** | Relación Ramas/Uniones (complejidad topológica). |
| **Longitud Total** | Suma de todas las ramas (volumen de exploración). |
| **Número de Terminaciones** | Puntos finales de las ramas (división terminal). |

## Instalación y uso

Requisitos: [uv](https://docs.astral.sh/uv/) (instala Python 3.12), Node 20.17 o posterior (sólo para compilar la interfaz) y, para Cellpose rápido, una GPU con CUDA.

```bash
git clone https://github.com/DanZangrando/astrocitos-3d-analysis.git
cd astrocitos-3d-analysis
./run_app.sh
```

`run_app.sh` crea o pone al día `.venv` con `uv sync --locked` (con Cellpose, torch y Napari como extras; si no se pueden instalar, la app arranca igual y esos pasos figuran como no disponibles), compila la interfaz si cambió y abre la app en `http://127.0.0.1:8766`, sólo en esta PC.

A mano:

```bash
uv sync --locked --extra dev                                    # base, con las versiones de uv.lock
uv sync --locked --extra dev --extra cellpose --extra visor     # con Cellpose/torch y Napari, opcionales
.venv/bin/python -m pytest                                      # tests del paquete y de la API
(cd web && npm install && npm run build)                        # interfaz estática en web/out
.venv/bin/python -m uvicorn api.main:app --host 127.0.0.1 --port 8766
```

Para desarrollar la interfaz: la API como arriba y `cd web && npm run dev` (reenvía `/api` a 127.0.0.1:8766).

### Páginas

Inicio, Pipeline (generada de `pipeline.yaml`), Calibración, Núcleos (Otsu y Cellpose), Filtrado, Esqueleto y Sholl, Preparado, Comparación, Células y Corrida.
En cada paso se pueden probar parámetros sobre un preparado: la calibración corre en segundo plano y escribe en `data/calibracion/`, nunca en `data/processed`.
La corrida oficial usa `config/parametros.json` y se lanza desde Corrida.

La comparación entre grupos usa el animal (cada carpeta de `data/raw/<grupo>/`) como unidad experimental: diferencias estimadas con IC, g de Hedges, p de Welch con Holm y p por permutación exacta. Métodos en [docs/estadistica/metodos.md](docs/estadistica/metodos.md). La página Células muestra qué aportan las 1328 células sin tomarlas como réplicas: control negativo, función de desplazamiento, morfotipos, fuentes de variación y diseño del próximo experimento, y relaciones dentro del animal.

### La app anterior (Streamlit)

Se retiró. El código queda en la historia de git (la versión original está en el commit `3a69fbe` de `master`). Qué página corresponde a cuál, en [docs/migracion.md](docs/migracion.md).

## Estructura del proyecto

*   `src/astrocitos/`: la ciencia (segmentación, esqueleto, Sholl, resúmenes), sin interfaz.
*   `api/`: FastAPI, rutas finas sobre el paquete.
*   `web/`: interfaz Next.js.
*   `tests/`: tests del paquete y de la API.
*   `config/parametros.json`: parámetros de la corrida oficial.
*   `data/raw`: imágenes crudas, `data/raw/<grupo>/<carpeta>/*.tif`.
*   `data/processed`: corrida oficial, una carpeta por preparado.
*   `data/astrocitos.sqlite`: la base del proyecto (animales, preparados, células, Sholl, validaciones y decisiones); ver [docs/BASE_DE_DATOS.md](docs/BASE_DE_DATOS.md).
*   `data/validacion/<id>/`: muestras de la validación a ciegas; sus CSV son el espejo legible de la base.
*   `paper/methodology/`: métodos.
*   `scripts/`: preprocesamiento por lotes y exportación del OpenAPI.

## Metodología

Para una descripción detallada de los algoritmos y librerías utilizadas, consultar [Methodology](paper/methodology/methodology.md).
