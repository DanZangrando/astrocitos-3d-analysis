#!/usr/bin/env bash
# Levanta todo con un comando: crea el entorno si falta, compila la interfaz si cambió y abre la app en
# http://127.0.0.1:8766 (sólo en esta PC). Uso: ./run_app.sh   (ASTROCITOS_PUERTO=otro ./run_app.sh)
set -euo pipefail
cd "$(dirname "$0")"
PUERTO="${ASTROCITOS_PUERTO:-8766}"

# Entorno con las versiones exactas de uv.lock (Python 3.12). Si no está, se crea; si cambió el lock, se pone al día.
# Cellpose/torch y Napari son extras: si no se pueden instalar, la app arranca igual y esos pasos figuran como no disponibles.
uv sync --locked --python 3.12 --extra dev --extra cellpose --extra visor || uv sync --locked --python 3.12 --extra dev

if [ ! -d web/out ] || [ -n "$(find web/src web/next.config.mjs web/package.json -newer web/out -print -quit)" ]; then
  (cd web && npm install --silent && rm -rf .next && npm run build)
fi

# Una instancia anterior en este puerto seguiría sirviendo código viejo
fuser -k -TERM "${PUERTO}/tcp" 2>/dev/null || true
sleep 1
echo "App en http://127.0.0.1:${PUERTO}"
( sleep 2; command -v xdg-open >/dev/null && xdg-open "http://127.0.0.1:${PUERTO}" >/dev/null 2>&1 || true ) &
exec .venv/bin/python -m uvicorn api.main:app --host 127.0.0.1 --port "${PUERTO}"
