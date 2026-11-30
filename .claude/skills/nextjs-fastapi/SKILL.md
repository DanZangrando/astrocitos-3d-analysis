---
name: nextjs-fastapi
description: "Cómo construir la app de un análisis de imágenes con Next.js y FastAPI sobre un paquete Python: capas, esquema de parámetros, tareas largas, imágenes, entrega y pruebas."
---

# Next.js y FastAPI para análisis de imágenes

- `pinned: next==16.4.4`
- `pinned: fastapi==0.162.0`
- `pinned: uvicorn==0.54.0`
- `pinned: tailwindcss==4.3.3`

Versiones de referencia al escribir esto. Cada proyecto fija las suyas: al subirlas, leé su changelog y actualizá acá.

## Estructura
```
src/<paquete>/   la ciencia: sin web, se prueba con tests
api/             FastAPI: rutas finas que llaman al paquete
web/             Next.js (App Router), Tailwind
```

## Contrato
- `GET /api/steps`: el esquema de pasos y parámetros (clave, etiqueta, valor por defecto, mínimo, máximo, ayuda). La interfaz se dibuja desde acá.
- `POST /api/runs`: crea una tarea y devuelve su id. `GET /api/runs/{id}`: estado, progreso y errores.
- `GET /api/series/{id}/preview?step=&z=`: imagen PNG para ver en el navegador, con la máscara superpuesta.
- `GET /api/results/...`: tablas, con su procedencia.
- Tipos en TypeScript generados desde el OpenAPI de FastAPI, no escritos a mano.

## Tareas largas
- La petición nunca espera el cálculo: lanza un proceso aparte y vuelve.
- Progreso, resultado y error en un archivo por tarea, en disco, para sobrevivir a recargas y reinicios.
- GPU de a una tarea: usá una cola simple.
- Caché por paso, con hash de parámetros, código e imagen. Un cambio en un paso sólo recalcula lo que depende de él.
- Procedencia en cada salida: commit, parámetros, hash de la imagen y versiones.

## Imágenes
- El navegador recibe vistas previas, no volúmenes: PNG reducidos, o tiles para navegar imágenes grandes (OpenSeadragon).
- Para superponer máscaras, mandá contornos o una capa aparte con transparencia.
- La escala de la vista sale de los metadatos, y se muestra una barra de escala.
- La verificación 3D sigue en Napari, abierta desde la API en la máquina local.

## Mostrar el procedimiento
Quien pide un análisis quiere ver el método antes que las conclusiones:
- **Página del pipeline:** generada del `pipeline.yaml`, no escrita a mano: pasos, qué recibe y entrega cada uno, parámetros, agente y control. Un paso sin implementar se dice.
- **Máscaras por paso:** el mismo campo y plano, a través de todos los pasos, con el crudo al lado. Se puede cambiar de muestra y plano. Si la muestra está ciega, se muestra el código.
- **Imágenes grandes:** las vistas salen del nivel adecuado de la pirámide OME-Zarr, con la región pedida. Nunca se carga un volumen en el navegador.
- **Botón "abrir en Napari":** con la muestra, y en una región nativa si se la pidió. Ver `ome-zarr-napari`.
- **De cada cifra se llega a su procedencia:** de la tabla al método y a la corrida.

## Entrega a quien no programa
- `next build` con `output: "export"` genera archivos estáticos, y FastAPI los sirve. Quien usa la app no necesita Node.
- Un solo comando: `python -m <paquete>.app`, que abre el navegador.
- La API corre en `127.0.0.1`, salvo decisión explícita. Si se publica, necesita autenticación, y no acepta rutas del usuario.
- Sin rutas absolutas en los artefactos. Probá en un clon limpio.
- `output: "export"` no permite Server Actions ni rutas dinámicas sin generar: todo pasa por la API.

## Procesamiento y resultados
Si se procesa en una PC potente y se mira en cualquier laptop, separá dos modos de la misma app:
- **Procesamiento:** con la API, para correr con los parámetros elegidos, calibrar y revisar. Al terminar una corrida, se publica sola.
- **Resultados:** `npm run dev` sin la API, leyendo un paquete versionado en `public/`. Sin POST, sin botones que necesiten la API, y con el modo, la corrida y la fecha de publicación en la barra.
- **El paquete:** las respuestas JSON con una clave por consulta (ruta y parámetros ordenados) que armen igual Python y TypeScript, codificada con `encodeURIComponent` en la URL. Imágenes por capas (fondo WebP, transparentes PNG con paleta), superpuestas en el navegador: la API sirve las mismas, así hay un solo camino.
- **Manifiesto:** fechas de la corrida y de la publicación, commit limpio, parámetros completos, red y huella de los pesos, versiones, huellas de entradas y de cada archivo publicado, y un aviso de que las imágenes son para mirar y las cifras salen de las tablas.
- **"Limpio"** al publicar se mide sin contar el paquete mismo, que siempre está modificado.
- Un trabajo largo lanzado desde la API que después publica importa la app: hacelo en un proceso aparte, con import diferido, para no crear un import circular.
- Probalo como un colega: clon limpio, sin datos ni entorno de Python, `npm ci && npm run dev`, todas las páginas a 1366 y 390 px.

## Pruebas
- Ciencia: tests con resultado conocido, sin web.
- API: `TestClient` de FastAPI, con el cálculo reemplazado por un doble.
- Front end: compilación y prueba en navegador real de los flujos principales.

## Trampas
- `next dev` 16.4 escribe `web/AGENTS.md` en cada arranque: `agentRules: false` en `next.config` lo evita. Si no, aparece en cada clon.
- Si `next build` falla, no sirve lo anterior: comprobá que se haya generado de nuevo.
- Con otra IP, el navegador bloquea llamadas sin CORS: en desarrollo, usá `rewrites` de Next hacia la API.
- `output: "export"` y `rewrites` no conviven: en `next.config`, aplicá cada uno según la fase. Sin `rewrites`, `next dev` responde 404 en `/api`; con `trailingSlash`, sumá `skipTrailingSlashRedirect` en desarrollo.
- Si falla la carga inicial, mostralo una sola vez en el layout. Si no, cada página queda en "Cargando…" y no se ve la causa.
- Una ruta de FastAPI que hace cálculo pesado en `async def` bloquea todo el servidor.
- Con Node anterior a 20.17, Tailwind 4.3.4 falla al compilar (`require() of ES Module`, por `magic-string`). Fijá 4.3.3 o actualizá Node, y borrá `.next` antes de volver a compilar.
- Un CSV leído con `pandas` convierte el texto `01` en el número 1. Fijá `dtype` para identificadores, en la corrida y en la API.
- Al cambiar de imagen, cancelá la petición de detalle anterior: si no, llega tarde y pisa el panel.
