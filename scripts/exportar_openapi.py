"""Escribe web/openapi.json desde la API; después `cd web && npm run tipos` genera src/lib/api-tipos.ts.

Uso: `.venv/bin/python -m scripts.exportar_openapi` desde la raíz."""

import json
from pathlib import Path

from api.main import app

destino = Path(__file__).resolve().parents[1] / "web" / "openapi.json"
destino.write_text(json.dumps(app.openapi(), indent=1, ensure_ascii=False) + "\n")
print(f"OpenAPI en {destino}")
