"""Modelos de respuesta: de acá sale el OpenAPI, y de él los tipos de TypeScript (``web/src/lib/api-tipos.ts``)."""

from __future__ import annotations

from typing import Any

from pydantic import BaseModel


class Grupo(BaseModel):
    nombre: str
    color: str


class Canal(BaseModel):
    nombre: str
    color: str
    napari: str


class Capa(BaseModel):
    nombre: str
    archivo: str
    dims: int
    tipo: str
    color: str
    paso: str


class Salud(BaseModel):
    cellpose: bool
    napari: bool
    pipeline_yaml: bool
    versiones: dict[str, str | None]
    grupos: dict[str, Grupo]
    canales: dict[str, Canal]
    capas: dict[str, Capa]
    fondos: dict[str, str]


class Parametro(BaseModel):
    clave: str
    etiqueta: str
    tipo: str
    defecto_codigo: float | int | bool | str
    ayuda: str
    unidad: str
    minimo: float | None
    maximo: float | None
    paso: float | None
    opciones: list[str]


class Paso(BaseModel):
    clave: str
    numero: str
    titulo: str
    que_hace: str
    recibe: str
    entrega: list[str]
    parametros: list[Parametro]
    necesita_cellpose: bool


class Pasos(BaseModel):
    pasos: list[Paso]
    oficiales: dict[str, Any]
    sin_efecto: dict[str, str]
    archivo: str


class EstadoPreparado(BaseModel):
    otsu: bool
    nucleos: bool
    filtrado: bool
    final: bool
    esqueleto_sholl: bool


class PreparadoResumen(BaseModel):
    stem: str
    grupo: str
    carpeta: str
    archivo: str
    estado: EstadoPreparado


class Conteos(BaseModel):
    nucleos: int | None
    candidatos_gfap: int | None
    finales: int | None
    esqueletos: int | None
    sholl: int | None


class PreparadoDetalle(PreparadoResumen):
    metadatos: dict[str, Any]
    conteos: Conteos
    salida: str
    procedencia: dict[str, Any] | None
    capas: dict[str, bool]


class ErrorTarea(BaseModel):
    preparado: str
    error: str


class Tarea(BaseModel):
    id: str
    estado: str
    pedido: dict[str, Any]
    hecho: int
    total: int
    etapa: str | None = None
    actual: str | None = None
    errores: list[ErrorTarea] = []
    error: str | None = None
    creada: float | None = None
    inicio: float | None = None
    fin: float | None = None


class Metrica(BaseModel):
    clave: str
    etiqueta: str
    unidad: str
    grupo: str


class NGrupo(BaseModel):
    celulas: int
    preparados: int
    carpetas: int


class PuntoCelula(BaseModel):
    grupo: str
    carpeta: str
    preparado: str
    label: int
    valor: float


class PuntoPreparado(BaseModel):
    grupo: str
    carpeta: str
    preparado: str
    n_celulas: int
    valor: float | None


class PuntoCarpeta(BaseModel):
    grupo: str
    carpeta: str
    n_preparados: int
    n_celulas: int
    valor: float | None


class Comparacion(BaseModel):
    metrica: Metrica
    n: dict[str, NGrupo]
    celulas: list[PuntoCelula]
    preparados: list[PuntoPreparado]
    carpetas: list[PuntoCarpeta]


class RefNodo(BaseModel):
    id: str
    label: str
    type: str


class AppPaso(BaseModel):
    pagina: str
    nota: str


class PasoPipeline(BaseModel):
    id: str
    label: str
    detail: str
    agent: str | None
    skills: list[str]
    params: list[str]
    needs: list[str]
    control: dict[str, Any] | None
    recibe: list[RefNodo]
    entrega: list[RefNodo]
    app: AppPaso | None


class Pipeline(BaseModel):
    disponible: bool
    aviso: str | None = None
    titulo: str | None = None
    pregunta: str | None = None
    muestra: str | None = None
    replicas: str | None = None
    grupos: list[dict[str, Any]] = []
    canales: list[dict[str, Any]] = []
    notas_canales: str | None = None
    metadatos: dict[str, Any] | None = None
    pasos: list[PasoPipeline] = []
    medidas: list[dict[str, Any]] = []
    supervision: list[dict[str, Any]] = []
    controles_faltantes: list[str] = []
