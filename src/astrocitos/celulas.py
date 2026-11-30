"""Qué se puede hacer con las 1328 células sin pseudorreplicar.

**Respuesta corta a "¿hay algún test que aproveche que medimos muchísimas células?"**: para el efecto de la hipoxia no lo
hay. La hipoxia se asignó a los animales, así que la unidad es el animal (4 contra 3), y ninguna prueba válida del
efecto de grupo puede dar un p menor que 1/35 ≈ 0,029, por más células que se midan. Las células sirven para otras cosas:

1. estimar con precisión el valor de cada animal y ver la **forma de la distribución**: función de desplazamiento por
   deciles y proporción de morfotipos definidos a ciegas. La comparación entre grupos sigue siendo entre animales;
2. comparar el IC del **bootstrap jerárquico** con el de Welch;
3. separar **fuentes de variación** (animal, preparado, célula) y diseñar el próximo experimento;
4. mostrar con un **control negativo** que la prueba por células mide diferencias entre animales, no el tratamiento;
5. estudiar **relaciones dentro del animal** (por ejemplo longitud contra volumen nuclear), donde la pregunta no es el
   grupo y la célula sí es una réplica válida dentro de cada animal.

Un modelo jerárquico bayesiano (por ejemplo, con PyMC) daría intervalos creíbles parecidos a los del modelo mixto, con
la varianza entre animales mejor propagada. No se incluye: agrega dependencias pesadas, y su información sobre el
efecto de grupo sigue viniendo de 7 animales, con un resultado que depende del prior de esa varianza.

``analizar()`` devuelve un dict serializable a JSON; ``obtener()`` lo cachea en ``data/resultados/celulas.json`` por
huella de las tablas de entrada. La carga es la de ``inferencia.tablas`` (es decir, la de ``resumen``).
"""

from __future__ import annotations

import hashlib
import itertools
import json
import math
from collections.abc import Iterable, Sequence
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from . import corrida, imagenes, inferencia, rutas

VERSION = "1"
SEMILLA = 20261130
N_BOOT = 2000
GRUPOS = inferencia.GRUPOS
REFERENCIA, TRATADO = GRUPOS
METRICAS = ["total_branch_length_um", "auc", "critical_radius_um"]
DECILES = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]
CORTE_GRANDES = 0.75  # percentil global (sin mirar el grupo) que define "célula grande"
ANIMALES_DISENO = [4, 6, 8, 10, 15, 20]
CELULAS_DISENO = [25, 50, 100, 200]
PREPARADOS_DISENO = 6  # preparados por animal en la tabla de diseño (hoy: 4 a 8, media 6,3)
RELACIONES = [("nucleus_volume_um3", "total_branch_length_um"), ("peak_intersections", "total_branch_length_um")]


# ----------------------------------------------------------------------------------------------------------------
# Piezas con respuesta exacta
# ----------------------------------------------------------------------------------------------------------------

def _por_animal(celulas: pd.DataFrame, metrica: str) -> list[tuple[str, str, np.ndarray]]:
    """(grupo, animal, valores de sus células), en orden de grupo y animal."""
    d = celulas.dropna(subset=[metrica])
    return [(g, a, t[metrica].to_numpy(float)) for (g, a), t in d.groupby(["grupo", "carpeta"], sort=True)]


def _t_welch(a: np.ndarray, b: np.ndarray) -> float:
    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
    se = math.sqrt(va + vb)
    return (b.mean() - a.mean()) / se if se > 0 else 0.0


def funcion_desplazamiento(animales: list[tuple[str, str, np.ndarray]], deciles: Sequence[float] = DECILES) -> dict:
    """Función de desplazamiento jerárquica (Rousselet y Wilcox).

    Para cada animal se calculan los deciles de sus células (cuantil lineal de numpy). Para cada decil, se calcula la
    diferencia entre grupos de la media de los deciles de los animales, con IC de Welch entre animales. El test global
    es una permutación exacta de las etiquetas de grupo entre animales, con estadístico max |t de Welch| sobre los
    deciles: controla la multiplicidad de los 9 deciles.
    """
    grupos = np.array([g for g, _, _ in animales])
    Q = np.array([np.quantile(v, deciles) for _, _, v in animales])  # animales × deciles
    trat = grupos == TRATADO
    filas = []
    for j, q in enumerate(deciles):
        w = inferencia.welch(Q[~trat, j], Q[trat, j])
        filas.append({"decil": q, "ctl": float(Q[~trat, j].mean()), "hip": float(Q[trat, j].mean()),
                      "diferencia": w["estimacion"], "ic95": w["ic95"], "porcentaje": w["porcentaje"], "t": w["t"]})

    def estad(m: np.ndarray) -> float:
        return max(abs(_t_welch(Q[~m, j], Q[m, j])) for j in range(len(deciles)))

    obs = estad(trat)
    perms = [estad(m) for m in inferencia.asignaciones(len(animales), int(trat.sum()))]
    p = float(np.mean(np.array(perms) >= obs - 1e-12 * max(1.0, obs)))
    return {"deciles": filas,
            "animales": [{"grupo": g, "animal": a, "deciles": Q[i].tolist(), "n_celulas": int(len(v))}
                         for i, (g, a, v) in enumerate(animales)],
            "test_global": {"estadistico": "max |t de Welch| sobre los deciles", "valor": obs, "p_perm": p,
                            "n_asignaciones": len(perms)}}


def morfotipos(animales: list[tuple[str, str, np.ndarray]], percentil: float = CORTE_GRANDES) -> dict:
    """Proporción de células "grandes" (por encima del percentil global, calculado sin mirar el grupo) por animal."""
    todas = np.concatenate([v for _, _, v in animales])
    corte = float(np.quantile(todas, percentil))
    terciles = np.quantile(todas, [1 / 3, 2 / 3]).tolist()
    grupos = np.array([g for g, _, _ in animales])
    prop = np.array([np.mean(v > corte) for _, _, v in animales])
    tercios = [[float(np.mean(v <= terciles[0])), float(np.mean((v > terciles[0]) & (v <= terciles[1]))),
                float(np.mean(v > terciles[1]))] for _, _, v in animales]
    trat = grupos == TRATADO
    w = inferencia.welch(prop[~trat], prop[trat])
    return {"corte": {"percentil_global": percentil, "valor": corte,
                      "criterio": "percentil de todas las células juntas, fijado sin mirar el grupo"},
            "terciles_globales": terciles,
            "animales": [{"grupo": g, "animal": a, "proporcion_grandes": float(prop[i]), "tercios": tercios[i]}
                         for i, (g, a, _) in enumerate(animales)],
            "por_grupo": {g: float(prop[grupos == g].mean()) for g in GRUPOS},
            "diferencia": {k: w[k] for k in ("estimacion", "ic95", "gl", "p")},
            "permutacion": inferencia.permutacion_exacta(prop[~trat], prop[trat])}


def bootstrap_jerarquico(animales: list[tuple[str, str, np.ndarray]], n_boot: int = N_BOOT, semilla: int = SEMILLA) -> dict:
    """Bootstrap en dos etapas (Saravanan et al. 2020): animales con reposición dentro de cada grupo y, dentro de cada
    animal elegido, sus células con reposición. Estadístico: diferencia de medias de las medias por animal."""
    rng = np.random.default_rng(semilla)
    por_g = {g: [v for gg, _, v in animales if gg == g] for g in GRUPOS}
    difs = np.empty(n_boot)
    for b in range(n_boot):
        medias = {}
        for g, vs in por_g.items():
            idx = rng.integers(0, len(vs), len(vs))
            medias[g] = np.mean([vs[i][rng.integers(0, len(vs[i]), len(vs[i]))].mean() for i in idx])
        difs[b] = medias[TRATADO] - medias[REFERENCIA]
    lo, hi = np.quantile(difs, [0.025, 0.975])
    a = np.array([v.mean() for v in por_g[REFERENCIA]])
    h = np.array([v.mean() for v in por_g[TRATADO]])
    w = inferencia.welch(a, h)
    n1, n2 = len(a), len(h)
    return {"n_boot": n_boot, "semilla": semilla, "metodo": "percentil, dos etapas (animales y células dentro de animal)",
            "estimacion": float(h.mean() - a.mean()), "ic95_bootstrap": [float(lo), float(hi)],
            "ee_bootstrap": float(difs.std(ddof=1)), "ic95_welch": w["ic95"], "ee_welch": w["ee"],
            "ancho_relativo": float((hi - lo) / (w["ic95"][1] - w["ic95"][0])),
            "remuestras_de_animales_distintas": {REFERENCIA: math.comb(2 * n1 - 1, n1), TRATADO: math.comb(2 * n2 - 1, n2)},
            "nota": (f"Con {n1} y {n2} animales sólo hay {math.comb(2*n1-1, n1)} y {math.comb(2*n2-1, n2)} remuestras "
                     "distintas de animales. El bootstrap subestima la varianza entre animales (factor (n−1)/n) y usa "
                     "cuantiles normales en lugar de t con pocos gl, así que su IC sale más angosto que el de Welch. "
                     "No es más preciso: es optimista.")}


def componentes_y_diseno(var_animal: float, var_prep: float, var_cel: float, efecto: float,
                         animales: Sequence[int] = ANIMALES_DISENO, celulas: Sequence[int] = CELULAS_DISENO,
                         preparados: int = PREPARADOS_DISENO, alfa: float = 0.05) -> dict:
    """Potencia de la t entre animales (n por grupo) para un efecto en unidades crudas, con m células por animal
    repartidas en ``preparados`` preparados: Var(media del animal) = σ²_a + σ²_p/P + σ²_c/m."""
    def var_media(m: int) -> float:
        return var_animal + var_prep / preparados + var_cel / m

    tabla = []
    for n in animales:
        for m in celulas:
            se = math.sqrt(2 * var_media(m) / n)
            tabla.append({"animales_por_grupo": n, "celulas_por_animal": m,
                          "potencia": inferencia._pot_t(abs(efecto) / se, 2 * n - 2, 1.0, alfa)})
    techo = var_animal + var_prep / preparados
    return {"efecto": efecto, "preparados_por_animal": preparados, "tabla": tabla,
            "var_media_animal_limite": techo,
            "fraccion_de_varianza_por_celulas": {str(m): (var_cel / m) / var_media(m) for m in celulas}}


def control_negativo(animales: list[tuple[str, str, np.ndarray]]) -> dict:
    """Pruebas por células entre pares de animales del MISMO grupo (mismo tratamiento)."""
    pares = []
    for g in GRUPOS:
        delgrupo = [(a, v) for gg, a, v in animales if gg == g]
        for (a1, v1), (a2, v2) in itertools.combinations(delgrupo, 2):
            pares.append({"grupo": g, "animal_1": a1, "animal_2": a2, "n": [int(len(v1)), int(len(v2))],
                          "p_mann_whitney": float(stats.mannwhitneyu(v1, v2, alternative="two-sided").pvalue),
                          "p_t": float(stats.ttest_ind(v1, v2, equal_var=False).pvalue)})
    p_mw = np.array([p["p_mann_whitney"] for p in pares])
    p_t = np.array([p["p_t"] for p in pares])
    return {"pares": pares, "n_pares": len(pares),
            "significativos_mann_whitney": int((p_mw < 0.05).sum()), "significativos_t": int((p_t < 0.05).sum()),
            "mediana_p_mann_whitney": float(np.median(p_mw)) if len(pares) else None,
            "mediana_p_t": float(np.median(p_t)) if len(pares) else None,
            "esperado_si_las_celulas_fueran_replicas": 0.05 * len(pares)}


def relacion_dentro_del_animal(celulas: pd.DataFrame, x: str, y: str) -> dict:
    """Pendiente de y sobre x (ambas estandarizadas con todas las células) dentro de cada animal.

    Primero una pendiente OLS por animal; después la media de las 7 pendientes con IC t (6 gl). La diferencia entre
    grupos en las pendientes usa Welch y permutación entre animales (n = animales). Además se ajusta un modelo mixto
    con intercepto y pendiente aleatorios por animal.
    """
    if x not in celulas.columns or y not in celulas.columns:
        return {"x": x, "y": y, "error": "Falta alguna de las variables."}
    d = celulas.dropna(subset=[x, y])[["grupo", "carpeta", x, y]].copy()
    if d.empty:
        return {"x": x, "y": y, "error": "Sin células con ambas variables."}
    d["zx"] = (d[x] - d[x].mean()) / d[x].std(ddof=1)
    d["zy"] = (d[y] - d[y].mean()) / d[y].std(ddof=1)
    por = []
    for (g, a), t in d.groupby(["grupo", "carpeta"], sort=True):
        if len(t) < 3 or t.zx.std() == 0:
            continue
        r = stats.linregress(t.zx, t.zy)
        por.append({"grupo": g, "animal": a, "n_celulas": int(len(t)), "pendiente": float(r.slope), "r": float(r.rvalue)})
    s = np.array([p["pendiente"] for p in por])
    gl = len(s) - 1
    q = stats.t.ppf(0.975, gl)
    ee = s.std(ddof=1) / math.sqrt(len(s))
    g = np.array([p["grupo"] for p in por])
    trat = g == TRATADO
    salida = {"x": x, "y": y, "escala": "ambas variables estandarizadas con todas las células (pendiente en DE de y por DE de x)",
              "por_animal": por,
              "media_entre_animales": {"estimacion": float(s.mean()), "ic95": [float(s.mean() - q * ee), float(s.mean() + q * ee)],
                                       "gl": gl, "p": float(2 * stats.t.sf(abs(s.mean() / ee), gl)) if ee > 0 else None,
                                       "animales_con_pendiente_positiva": int((s > 0).sum())}}
    if trat.sum() >= 2 and (~trat).sum() >= 2:
        w = inferencia.welch(s[~trat], s[trat])
        salida["diferencia_entre_grupos"] = {"estimacion": w["estimacion"], "ic95": w["ic95"], "p_welch": w["p"],
                                             "permutacion": inferencia.permutacion_exacta(s[~trat], s[trat])}
    import statsmodels.formula.api as smf

    try:
        m = smf.mixedlm("zy ~ zx", d, groups=d["carpeta"], re_formula="~zx")
        r, metodo, adv = inferencia._ajustar(m)
        if r is None:
            raise RuntimeError("; ".join(adv))
        b, se = float(r.params["zx"]), float(r.bse["zx"])
        qq = stats.t.ppf(0.975, gl)
        salida["mixto"] = {"formula": "zy ~ zx, intercepto y pendiente aleatorios por animal", "pendiente": b, "ee": se,
                           "ic95_t": [b - qq * se, b + qq * se], "gl": gl, "convergio": bool(r.converged),
                           "optimizador": metodo, "advertencias": adv,
                           "de_pendiente_entre_animales": float(math.sqrt(max(r.cov_re.iloc[1, 1], 0.0)))}
    except Exception as e:  # noqa: BLE001
        salida["mixto"] = {"ajustado": False, "error": f"{type(e).__name__}: {e}"}
    return salida


# ----------------------------------------------------------------------------------------------------------------
# Ensamblado
# ----------------------------------------------------------------------------------------------------------------

RESPUESTA = (
    "Para el efecto de la hipoxia, la unidad sigue siendo el animal (4 contra 3): ninguna prueba válida da un p menor "
    "que 1/35 ≈ 0,029, por muchas células que se midan, y más células por animal casi no mejoran la potencia. Las "
    "células sirven para estimar con precisión cada animal, para ver si la hipoxia desplaza toda la distribución o sólo "
    "una cola (función de desplazamiento y morfotipos, comparados entre animales), para separar las fuentes de variación "
    "y diseñar el próximo experimento, y para estudiar relaciones dentro del animal. Las pruebas por células entre "
    "animales del mismo grupo dan 'significativo' casi siempre: miden diferencias entre animales, no el tratamiento."
)


def _metrica(celulas: pd.DataFrame, clave: str, n_boot: int, semilla: int) -> dict:
    animales = _por_animal(celulas, clave)
    n = {g: sum(1 for gg, _, _ in animales if gg == g) for g in GRUPOS}
    salida = {"clave": clave, "n_animales": n, "n_celulas": int(sum(len(v) for _, _, v in animales))}
    if min(n.values()) < 2:
        salida["error"] = "Hacen falta al menos dos animales por grupo."
        return salida
    salida["funcion_desplazamiento"] = funcion_desplazamiento(animales)
    salida["morfotipos"] = morfotipos(animales)
    salida["bootstrap_jerarquico"] = bootstrap_jerarquico(animales, n_boot, semilla)
    salida["control_negativo"] = control_negativo(animales)
    mx = inferencia.modelo_mixto(celulas, clave)
    salida["componentes_de_varianza"] = {k: mx.get(k) for k in ("ajustado", "convergio", "optimizador", "advertencias",
                                                               "varianzas", "icc_animal", "icc_preparado", "formula", "error")
                                         if k in mx}
    if mx.get("ajustado"):
        v = mx["varianzas"]
        celulas_por_animal = salida["n_celulas"] / len(animales)
        salida["componentes_de_varianza"]["efecto_de_diseno"] = {
            "celulas_por_animal_media": celulas_por_animal,
            "deff_animal": 1 + (celulas_por_animal - 1) * mx["icc_animal"],
            "celulas_efectivas_por_animal": celulas_por_animal / (1 + (celulas_por_animal - 1) * (mx["icc_animal"] + mx["icc_preparado"])),
            "nota": ("deff = 1 + (m − 1)·ICC. Las células efectivas por animal usan el ICC de animal más el de preparado, "
                     "porque ambos niveles agrupan a las células."),
        }
        efecto_obs = salida["bootstrap_jerarquico"]["estimacion"]
        d1 = math.sqrt(v["animal"] + v["preparado"] / PREPARADOS_DISENO + v["residual"] / celulas_por_animal)
        salida["diseno_proximo"] = {
            "efecto_observado": componentes_y_diseno(v["animal"], v["preparado"], v["residual"], efecto_obs),
            "d_1": {**componentes_y_diseno(v["animal"], v["preparado"], v["residual"], d1),
                    "definicion": "d = 1: un DE de la media del animal con el diseño actual (≈ 190 células y 6 preparados)"},
            "supuestos": ("Componentes de varianza del modelo mixto (con tanda), tomados como verdaderos; con 7 animales "
                          "la varianza entre animales es muy imprecisa. t bilateral entre animales, α = 0,05."),
        }
    return salida


def analizar(preparados: Iterable[imagenes.Preparado] | None = None, carpeta=corrida.carpeta_oficial,
             metricas: Sequence[str] = METRICAS, n_boot: int = N_BOOT, semilla: int = SEMILLA) -> dict:
    preparados = list(imagenes.listar_preparados() if preparados is None else preparados)
    h = huella(preparados, carpeta)
    celulas, _ = inferencia.tablas(preparados, carpeta)
    proc = inferencia._procedencia(h)
    proc.update(version_celulas=VERSION, semilla=semilla, n_boot=n_boot)
    resultado = {
        "procedencia": proc,
        "respuesta": RESPUESTA,
        "p_minimo_entre_grupos": inferencia.p_minimo_permutacion(
            int(celulas.loc[celulas.grupo == REFERENCIA, "carpeta"].nunique()),
            int(celulas.loc[celulas.grupo == TRATADO, "carpeta"].nunique())),
        "metricas": [_metrica(celulas, m, n_boot, semilla) for m in metricas],
        "relaciones_dentro_del_animal": [relacion_dentro_del_animal(celulas, x, y) for x, y in RELACIONES],
        "bayesiano": ("No incluido: un modelo jerárquico bayesiano daría intervalos creíbles parecidos a los del mixto, "
                      "con la varianza entre animales propagada, pero su información sobre el grupo sigue viniendo de "
                      "7 animales y dependería del prior de esa varianza; además agrega dependencias pesadas."),
    }
    return inferencia._a_json(resultado)


def huella(preparados: Iterable[imagenes.Preparado] | None = None, carpeta=corrida.carpeta_oficial) -> str:
    base = inferencia.huella(preparados, carpeta)
    return hashlib.sha256(f"{base}\0celulas v{VERSION}\0{N_BOOT}\0{SEMILLA}".encode()).hexdigest()


def ruta_cache() -> Path:
    return rutas.raiz() / "data" / "resultados" / "celulas.json"


def obtener(usar_cache: bool = True, escribir: bool = True) -> dict:
    """``analizar()`` con caché en ``data/resultados/celulas.json``, válida mientras la huella coincida."""
    preparados = imagenes.listar_preparados()
    h = huella(preparados)
    f = ruta_cache()
    if usar_cache and f.exists():
        try:
            guardado = json.loads(f.read_text())
            if guardado.get("procedencia", {}).get("huella_entradas") == h:
                return guardado
        except Exception:  # noqa: BLE001
            pass
    r = analizar(preparados)
    if escribir:
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text(json.dumps(r, ensure_ascii=False, indent=1))
    return r
