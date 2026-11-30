"""Tareas largas fuera de la petición: un proceso aparte por tarea, con su estado en ``data/tareas/<id>.json``.

``python -m astrocitos.trabajo data/tareas/<id>.json`` corre el pedido guardado en ese archivo. Las tareas esperan
su turno con un candado de archivo: una a la vez, porque Cellpose usa la GPU. El estado sobrevive a recargar la
página y a reiniciar la API; si el proceso murió sin terminar, la tarea figura como interrumpida.
"""

from __future__ import annotations

import fcntl
import json
import os
import subprocess
import sys
import time
import traceback
import uuid
from pathlib import Path

from . import corrida, imagenes, parametros, rutas

DESTINOS = ("calibracion", "oficial")


def _ruta(tarea: str) -> Path:
    if not tarea.isalnum():
        raise KeyError(tarea)
    return rutas.tareas() / f"{tarea}.json"


def validar_pedido(pedido: dict) -> dict:
    """Comprueba el pedido y lo deja completo. Un error es ValueError."""
    if not isinstance(pedido, dict):
        raise ValueError("Pedido inválido")
    destino = pedido.get("destino", "calibracion")
    if destino not in DESTINOS:
        raise ValueError(f"Destino desconocido: {destino}")
    desde = pedido.get("desde")
    if desde not in parametros.ORDEN_PASOS:
        raise ValueError("El paso de inicio tiene que ser 01, 02, 03 o 04")
    disponibles = {p.stem for p in imagenes.listar_preparados()}
    stems = pedido.get("preparados") or []
    if not stems or not all(isinstance(s, str) and s in disponibles for s in stems):
        raise ValueError("Hay preparados que no existen en data/raw")
    valores = pedido.get("parametros") or {}
    if destino == "oficial" and valores:
        raise ValueError("La corrida oficial usa los parámetros oficiales: guardalos primero, sin cambios sueltos")
    if destino == "calibracion" and len(stems) > 1:
        raise ValueError("La calibración se hace sobre un preparado por vez")
    cal = parametros.validar(valores)
    if parametros.ORDEN_PASOS[desde] <= 2 and not parametros_cellpose_ok():
        raise ValueError("Cellpose no está instalado en este entorno: no se puede correr desde el paso 01 o 02")
    return {"destino": destino, "desde": desde, "preparados": list(stems), "parametros": valores, "cal": cal}


def parametros_cellpose_ok() -> bool:
    from .segmentacion import cellpose_disponible

    return cellpose_disponible()


def escribir(ruta: Path, estado: dict) -> None:
    tmp = ruta.with_suffix(".tmp")
    tmp.write_text(json.dumps(estado, ensure_ascii=False, indent=1))
    tmp.replace(ruta)


def _vivo(pid: int | None) -> bool:
    if not pid:
        return False
    try:
        os.kill(pid, 0)
    except OSError:
        return False
    try:  # un proceso terminado que nadie recogió sigue existiendo como zombi
        return Path(f"/proc/{pid}/stat").read_text().split()[2] != "Z"
    except OSError:
        return True


def leer(tarea: str) -> dict:
    ruta = _ruta(tarea)
    if not ruta.exists():
        raise KeyError(tarea)
    estado = json.loads(ruta.read_text())
    if estado.get("estado") in ("en_cola", "corriendo") and not _vivo(estado.get("pid")):
        estado["estado"] = "interrumpida"
        estado["error"] = "El proceso terminó sin avisar (¿se reinició la PC o se cortó la API?)"
    return estado


def listar(limite: int = 30) -> list[dict]:
    carpeta = rutas.tareas()
    if not carpeta.exists():
        return []
    archivos = sorted(carpeta.glob("*.json"), key=lambda p: p.stat().st_mtime, reverse=True)[:limite]
    salida = []
    for f in archivos:
        try:
            salida.append(leer(f.stem))
        except Exception:
            continue
    return salida


def carpeta_salida(estado: dict, stem: str) -> Path:
    if estado["pedido"]["destino"] == "oficial":
        return corrida.carpeta_oficial(stem)
    return rutas.calibraciones() / estado["id"] / stem


def lanzar(pedido: dict) -> dict:
    """Valida, guarda el estado inicial y lanza el proceso. Vuelve enseguida."""
    limpio = validar_pedido(pedido)
    rutas.tareas().mkdir(parents=True, exist_ok=True)
    tarea = uuid.uuid4().hex[:12]
    ruta = _ruta(tarea)
    estado = {"id": tarea, "estado": "en_cola", "pedido": limpio, "hecho": 0, "total": len(limpio["preparados"]),
              "etapa": "En cola", "actual": None, "errores": [], "creada": time.time()}
    escribir(ruta, estado)
    log = open(ruta.with_suffix(".log"), "w")
    env = {**os.environ, "ASTROCITOS_RAIZ": str(rutas.raiz()), "PYTHONUNBUFFERED": "1"}
    proc = subprocess.Popen([sys.executable, "-m", "astrocitos.trabajo", str(ruta)], stdout=log, stderr=subprocess.STDOUT,
                            env=env, start_new_session=True)
    estado["pid"] = proc.pid
    escribir(ruta, estado)
    return estado


def correr(ruta: Path) -> int:
    estado = json.loads(ruta.read_text())
    estado["pid"] = os.getpid()
    escribir(ruta, estado)

    def actualizar(**campos):
        estado.update(campos)
        escribir(ruta, estado)

    rutas.tareas().mkdir(parents=True, exist_ok=True)
    with open(rutas.tareas() / ".cola.lock", "w") as candado:
        fcntl.flock(candado, fcntl.LOCK_EX)  # una tarea por vez: Cellpose ocupa la GPU
        pedido = estado["pedido"]
        actualizar(estado="corriendo", inicio=time.time(), etapa="Empezando")
        try:
            for i, stem in enumerate(pedido["preparados"]):
                prep = imagenes.buscar(stem)
                destino = carpeta_salida(estado, stem)
                actualizar(actual=stem, hecho=i)
                if pedido["destino"] == "calibracion":
                    corrida.preparar_calibracion(stem, destino, pedido["desde"])
                try:
                    corrida.correr_preparado(prep.ruta, destino, pedido["cal"], pedido["desde"], overwrite_from_step=True,
                                             progreso=lambda etapa: actualizar(etapa=etapa))
                    corrida.escribir_procedencia(destino, corrida.procedencia(prep.ruta, pedido["cal"], pedido["desde"], pedido["destino"]))
                except Exception as err:  # un preparado que falla no frena el lote, como en Streamlit
                    traceback.print_exc()
                    estado["errores"].append({"preparado": stem, "error": f"{type(err).__name__}: {err}"})
                    actualizar()
            fallaron = len(estado["errores"])
            actualizar(hecho=len(pedido["preparados"]), actual=None, fin=time.time(),
                       estado="error" if fallaron == len(pedido["preparados"]) else "lista",
                       etapa="Terminada" if not fallaron else f"Terminada con {fallaron} error(es)",
                       error=estado["errores"][0]["error"] if fallaron == len(pedido["preparados"]) else None)
        except Exception as err:
            traceback.print_exc()
            actualizar(estado="error", error=f"{type(err).__name__}: {err}", fin=time.time())
            return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(correr(Path(sys.argv[1])))
