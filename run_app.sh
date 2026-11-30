#!/usr/bin/env bash
# Levanta todo con un comando: crea el entorno si falta, compila la interfaz si cambió y abre la app en
# http://127.0.0.1:8766 (sólo en esta PC). Uso: ./run_app.sh   (ASTROCITOS_PUERTO=otro ./run_app.sh)
set -euo pipefail
cd "$(dirname "$0")"
PUERTO="${ASTROCITOS_PUERTO:-8766}"

if [ ! -x .venv/bin/python ]; then
  echo "Creando .venv con uv (Python 3.12)…"
  uv venv --python 3.12 .venv
  # Cellpose/torch y Napari son extras: sin ellos la app arranca y esos pasos figuran como no disponibles.
  uv pip install --python .venv/bin/python -e ".[dev,cellpose,visor]" || uv pip install --python .venv/bin/python -e ".[dev]"
fi

if [ ! -d web/out ] || [ -n "$(find web/src web/next.config.mjs web/package.json -newer web/out -print -quit)" ]; then
  (cd web && npm install --silent && rm -rf .next && npm run build)
fi

# Una instancia anterior en este puerto seguiría sirviendo código viejo
fuser -k -TERM "${PUERTO}/tcp" 2>/dev/null || true
sleep 1
echo "App en http://127.0.0.1:${PUERTO}"
( sleep 2; command -v xdg-open >/dev/null && xdg-open "http://127.0.0.1:${PUERTO}" >/dev/null 2>&1 || true ) &
exec .venv/bin/python -m uvicorn api.main:app --host 127.0.0.1 --port "${PUERTO}"
