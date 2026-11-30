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


# ---------------------------------------------------------------- Inferencia por animal (astrocitos.inferencia)
# Los campos siguen el dict de ``inferencia.analizar()``. Lo que puede faltar (un ajuste que falla, una métrica sin
# datos) es opcional; NaN llega como null.

Num = float | None


class NInf(BaseModel):
    animales: int
    preparados: int
    celulas: int


class Procedencia(BaseModel):
    fecha: str
    commit: str | None
    astrocitos: str
    version_inferencia: str
    huella_entradas: str
    entradas: list[str]
    versiones: dict[str, str | None]


class AnimalDiseno(BaseModel):
    grupo: str
    animal: str
    n_preparados: int
    n_celulas: int
    preparados_por_tanda: dict[str, int]


class Tandas(BaseModel):
    criterio: str
    sin_tanda: list[str]
    nota: str


class Diseno(BaseModel):
    unidad_experimental: str
    definicion: str
    agregacion: str
    agregacion_sensibilidad: str
    n: dict[str, NInf]
    animales: list[AnimalDiseno]
    tandas: Tandas


class FamiliaRef(BaseModel):
    p_holm_todas: Num
    coincide: bool


class FamiliaHolm(BaseModel):
    metricas: list[str]
    p_de: str
    referencia_entregada: FamiliaRef


class EstadGrupo(BaseModel):
    media: Num
    de: Num
    ee: Num
    min: Num
    max: Num
    n: int


class Welch(BaseModel):
    estimacion: Num
    ic95: list[Num]
    ee: Num
    gl: Num
    t: Num
    p: Num
    porcentaje: Num
    porcentaje_ic95: list[Num]
    p_holm: Num = None


class Hedges(BaseModel):
    estimacion: Num
    ic95: list[Num]
    d_cohen: Num = None
    j: Num = None


class Permutacion(BaseModel):
    p: Num
    n_asignaciones: int
    p_minimo_posible: Num
    estadistico: str | None = None


class ValorAnimal(BaseModel):
    grupo: str
    animal: str
    valor: Num
    n_preparados: int
    n_celulas: int


class PotenciaMetrica(BaseModel):
    observada: Num
    n_por_grupo_para_80: int | None


class Sensibilidad(BaseModel):
    animales: list[ValorAnimal] = []
    por_grupo: dict[str, EstadGrupo] | None = None
    welch: Welch | None = None
    hedges_g: Hedges | None = None
    permutacion: Permutacion | None = None
    error: str | None = None


class CampoRef(BaseModel):
    entregado: Num
    recalculado: Num
    coincide: bool


class Concordancia(BaseModel):
    campos: dict[str, CampoRef]
    coincide: bool
    coincide_salvo_redondeo: bool
    difieren: list[str]
    nota: str | None
    p_informe_anterior: Num


class DiferenciaMixto(BaseModel):
    estimacion: Num
    ee: Num
    ic95: list[Num]
    p: Num


class Mixto(BaseModel):
    formula: str | None = None
    aleatorios: str | None = None
    gl: int | None = None
    ajustado: bool | None = None
    convergio: bool | None = None
    optimizador: str | None = None
    advertencias: list[str] = []
    con_tanda: bool | None = None
    referencia_tanda: str | None = None
    diferencia: DiferenciaMixto | None = None
    icc_animal: Num = None
    icc_preparado: Num = None
    error: str | None = None


class MetricaInferencia(BaseModel):
    clave: str
    etiqueta: str
    unidad: str
    grupo: str
    rol: str
    familia_holm: bool
    agregacion: str
    n: dict[str, NInf]
    animales: list[ValorAnimal]
    por_grupo: dict[str, EstadGrupo] | None = None
    welch: Welch | None = None
    hedges_g: Hedges | None = None
    potencia: PotenciaMetrica | None = None
    permutacion: Permutacion | None = None
    error: str | None = None
    sensibilidad_mediana_preparado: Sensibilidad | None = None
    referencia_entregada: Concordancia | None = None
    sensibilidad_mixto_tanda: Mixto | None = None


class PotenciaDiseno(BaseModel):
    n: dict[str, int]
    alfa: float
    potencia_objetivo: float
    d_minimo_detectable: Num
    potencia_para_d: dict[str, Num]
    p_minimo_permutacion: Num
    nota: str


class CurvaAnimal(BaseModel):
    grupo: str
    animal: str
    radius_um: float
    intersections: Num
    n_celulas: int


class CurvaGrupo(BaseModel):
    grupo: str
    radius_um: float
    media: Num
    min: Num
    max: Num
    n_animales: int


class Wald(BaseModel):
    chi2: Num
    gl: int
    p_asintotico: Num
    p_perm: Num


class ModeloCurva(BaseModel):
    formula: str | None = None
    aleatorios: str | None = None
    df_spline: int
    ajustado: bool | None = None
    convergio: bool | None = None
    optimizador: str | None = None
    advertencias: list[str] = []
    wald_grupo_total: Wald | None = None
    wald_interaccion: Wald | None = None
    error: str | None = None


class RefP(BaseModel):
    p_perm: Num
    recalculado: Num = None
    coincide: bool


class Sholl(BaseModel):
    nota: str
    curvas_por_animal: list[CurvaAnimal]
    por_grupo: list[CurvaGrupo]
    modelos: list[ModeloCurva] = []
    referencia_entregada: RefP | None = None


class PuntoPCA(BaseModel):
    grupo: str
    animal: str
    preparado: str | None = None
    PC1: Num
    PC2: Num = None


class Hotelling(BaseModel):
    t2: Num
    p_perm: Num
    n_asignaciones: int
    referencia_entregada: RefP | None = None


class PCA(BaseModel):
    nota: str | None = None
    variables: list[str] = []
    varianza_explicada: list[Num] = []
    cargas: dict[str, dict[str, Num]] = {}
    animales: list[PuntoPCA] = []
    preparados: list[PuntoPCA] = []
    hotelling: Hotelling | None = None
    error: str | None = None


class ReferenciaEntregada(BaseModel):
    fecha: str
    fuente: str


class Inferencia(BaseModel):
    procedencia: Procedencia
    diseno: Diseno
    avisos: list[str]
    metricas_principales_propuestas: list[str]
    familia_holm: FamiliaHolm
    metricas: list[MetricaInferencia]
    potencia: PotenciaDiseno | None
    sholl: Sholl
    pca: PCA
    referencia_entregada: ReferenciaEntregada


# ---------------------------------------------------------------- Análisis a nivel célula (astrocitos.celulas)


class ProcedenciaCelulas(Procedencia):
    version_celulas: str
    semilla: int
    n_boot: int


class Decil(BaseModel):
    decil: float
    ctl: Num
    hip: Num
    diferencia: Num
    ic95: list[Num]
    porcentaje: Num
    t: Num = None


class DecilesAnimal(BaseModel):
    grupo: str
    animal: str
    deciles: list[Num]
    n_celulas: int


class TestGlobal(BaseModel):
    estadistico: str
    valor: Num
    p_perm: Num
    n_asignaciones: int


class Desplazamiento(BaseModel):
    deciles: list[Decil]
    animales: list[DecilesAnimal]
    test_global: TestGlobal


class Corte(BaseModel):
    percentil_global: float
    valor: Num
    criterio: str


class MorfoAnimal(BaseModel):
    grupo: str
    animal: str
    proporcion_grandes: Num
    tercios: list[Num] = []


class DiferenciaGl(BaseModel):
    estimacion: Num
    ic95: list[Num]
    gl: Num = None
    p: Num = None


class Morfotipos(BaseModel):
    corte: Corte
    terciles_globales: list[Num] = []
    animales: list[MorfoAnimal]
    por_grupo: dict[str, Num]
    diferencia: DiferenciaGl
    permutacion: Permutacion


class Bootstrap(BaseModel):
    n_boot: int
    semilla: int
    metodo: str
    estimacion: Num
    ic95_bootstrap: list[Num]
    ee_bootstrap: Num
    ic95_welch: list[Num]
    ee_welch: Num
    ancho_relativo: Num
    remuestras_de_animales_distintas: dict[str, int]
    nota: str


class ParControl(BaseModel):
    grupo: str
    animal_1: str
    animal_2: str
    n: list[int]
    p_mann_whitney: Num
    p_t: Num


class ControlNegativo(BaseModel):
    pares: list[ParControl]
    n_pares: int
    significativos_mann_whitney: int
    significativos_t: int
    mediana_p_mann_whitney: Num
    mediana_p_t: Num
    esperado_si_las_celulas_fueran_replicas: Num


class EfectoDiseno(BaseModel):
    celulas_por_animal_media: Num
    deff_animal: Num
    celulas_efectivas_por_animal: Num
    nota: str


class Componentes(BaseModel):
    ajustado: bool | None = None
    convergio: bool | None = None
    optimizador: str | None = None
    advertencias: list[str] | None = None
    varianzas: dict[str, Num] | None = None
    icc_animal: Num = None
    icc_preparado: Num = None
    formula: str | None = None
    error: str | None = None
    efecto_de_diseno: EfectoDiseno | None = None


class CeldaPotencia(BaseModel):
    animales_por_grupo: int
    celulas_por_animal: int
    potencia: Num


class TablaPotencia(BaseModel):
    efecto: Num
    preparados_por_animal: int
    tabla: list[CeldaPotencia]
    var_media_animal_limite: Num = None
    fraccion_de_varianza_por_celulas: dict[str, Num] = {}
    definicion: str | None = None


class DisenoProximo(BaseModel):
    efecto_observado: TablaPotencia
    d_1: TablaPotencia
    supuestos: str


class MetricaCelulas(BaseModel):
    clave: str
    n_animales: dict[str, int]
    n_celulas: int
    error: str | None = None
    funcion_desplazamiento: Desplazamiento | None = None
    morfotipos: Morfotipos | None = None
    bootstrap_jerarquico: Bootstrap | None = None
    control_negativo: ControlNegativo | None = None
    componentes_de_varianza: Componentes | None = None
    diseno_proximo: DisenoProximo | None = None


class PendienteAnimal(BaseModel):
    grupo: str
    animal: str
    n_celulas: int
    pendiente: Num
    r: Num = None


class MediaPendientes(BaseModel):
    estimacion: Num
    ic95: list[Num]
    gl: Num = None
    p: Num = None
    animales_con_pendiente_positiva: int | None = None


class DiferenciaPendientes(BaseModel):
    estimacion: Num
    ic95: list[Num]
    p_welch: Num
    permutacion: Permutacion


class MixtoRelacion(BaseModel):
    formula: str | None = None
    pendiente: Num = None
    ee: Num = None
    ic95_t: list[Num] = []
    gl: int | None = None
    convergio: bool | None = None
    optimizador: str | None = None
    advertencias: list[str] = []
    de_pendiente_entre_animales: Num = None
    ajustado: bool | None = None
    error: str | None = None


class Relacion(BaseModel):
    x: str
    y: str
    escala: str | None = None
    error: str | None = None
    por_animal: list[PendienteAnimal] = []
    media_entre_animales: MediaPendientes | None = None
    diferencia_entre_grupos: DiferenciaPendientes | None = None
    mixto: MixtoRelacion | None = None


class Celulas(BaseModel):
    procedencia: ProcedenciaCelulas
    respuesta: str
    p_minimo_entre_grupos: Num
    metricas: list[MetricaCelulas]
    relaciones_dentro_del_animal: list[Relacion]
    bayesiano: str


class PuntoCelulaXY(BaseModel):
    grupo: str
    animal: str
    x: float
    y: float


class PuntosRelacion(BaseModel):
    x: str
    y: str
    puntos: list[PuntoCelulaXY]
