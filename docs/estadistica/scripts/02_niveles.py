"""Métricas escalares recalculadas en cuatro niveles de la jerarquía.

Niveles:
  celula       todas las células como réplicas (opción "Por Célula" de la página 06)
  preparado    mediana por imagen, N=23 vs 21 (informe_resultados.md / generate_report.py)
  carpeta_app  media de células por carpeta (opción "Por Individuo" de la página 06)
  carpeta      media de las medianas por preparado dentro de cada carpeta, 4 vs 3 (propuesta)
  mixto        modelo mixto por célula: grupo (+ tanda) fijos, carpeta aleatoria, preparado anidado

Estimación: diferencia Hipoxia - CTL (en unidades de la métrica) con IC 95 %.
Uso: uv run --python 3.12 --with pandas==2.3.2 --with scipy==1.16.1 --with statsmodels==0.14.5 \
       --with numpy==2.2.6 python 02_niveles.py <raiz_del_proyecto>
"""
import itertools
import warnings

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.power import TTestIndPower

import cargar

warnings.filterwarnings("ignore")
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 40)
pd.set_option("display.max_rows", 300)
OUT = cargar.Path(__file__).resolve().parent / "out"
OUT.mkdir(exist_ok=True)

PRINCIPALES = ["total_branch_length_um", "auc", "critical_radius_um", "ramification_index", "n_junctions"]
EXTRA = ["n_branches", "tortuosity_mean", "n_endpoints", "peak_intersections"]
APP = [  # cols_to_agg de la página 06 (l. 457-475)
    "critical_radius_um", "peak_intersections", "auc", "nucleus_volume_um3", "nucleus_sphericity",
    "n_branches", "total_branch_length_um", "mean_branch_length_um", "n_endpoints", "n_junctions",
    "tortuosity_mean", "tortuosity_max", "tortuosity_std", "ramification_index", "termination_index",
    "branch_length_median_um", "branch_length_p25_um", "branch_length_p75_um", "branch_length_std_um",
    "branch_length_cv", "n_connected_components",
]

cel = cargar.celulas()
nuc = cargar.nucleos()
cand = nuc[nuc.is_astrocyte_candidate == True][["preparado", "label", "nucleus_volume_um3", "nucleus_sphericity"]]
cel = cel.merge(cand, on=["preparado", "label"], how="left")
cel["g"] = (cel.grupo == "Hipoxia").astype(int)


# ---------- tests ----------
def test_app(a, b, alpha=0.05):
    """Réplica de run_comparison_test (página 06, l. 36-121): Shapiro -> Levene -> Student/Welch, si no MW."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    na = stats.shapiro(a).pvalue > alpha if np.var(a) > 1e-10 else False
    nb = stats.shapiro(b).pvalue > alpha if np.var(b) > 1e-10 else False
    if na and nb:
        eqv = stats.levene(a, b).pvalue > alpha
        r = stats.ttest_ind(a, b, equal_var=eqv)
        return ("Student" if eqv else "Welch"), r.pvalue
    return "MW", stats.mannwhitneyu(a, b, alternative="two-sided").pvalue


def test_informe(a, b, alpha=0.05):
    """Réplica de generate_report.py run_stat_test: Shapiro -> Welch, si no MW."""
    if stats.shapiro(a).pvalue > alpha and stats.shapiro(b).pvalue > alpha:
        r = stats.ttest_ind(a, b, equal_var=False)
        return "Welch", r.pvalue, r.statistic
    r = stats.mannwhitneyu(a, b, alternative="two-sided")
    return "MW", r.pvalue, r.statistic


def welch_ci(a, b):
    """Diferencia de medias b - a con IC 95 % de Welch."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    d = b.mean() - a.mean()
    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
    se = np.sqrt(va + vb)
    df = (va + vb) ** 2 / (va**2 / (len(a) - 1) + vb**2 / (len(b) - 1))
    q = stats.t.ppf(0.975, df)
    return d, d - q * se, d + q * se, df


def perm_exacta(a, b):
    """Permutación exacta de la diferencia de medias (todas las asignaciones)."""
    x = np.r_[a, b]
    n, nb = len(x), len(b)
    obs = abs(np.mean(b) - np.mean(a))
    cnt = tot = 0
    for idx in itertools.combinations(range(n), nb):
        m = np.zeros(n, bool)
        m[list(idx)] = True
        tot += 1
        cnt += abs(x[m].mean() - x[~m].mean()) >= obs - 1e-12
    return cnt / tot, tot


def mixto(df, y, con_tanda):
    d = df[["g", "carpeta", "preparado", "tanda", y]].dropna().rename(columns={y: "y"})
    f = "y ~ g + C(tanda)" if con_tanda else "y ~ g"
    m = smf.mixedlm(f, d, groups=d["carpeta"], re_formula="1", vc_formula={"prep": "0 + C(preparado)"})
    r = m.fit(reml=True, method=["lbfgs", "powell"])
    b, se = r.params["g"], r.bse["g"]
    var_carp = float(r.cov_re.iloc[0, 0])
    var_prep = float(r.vcomp[0])
    var_res = float(r.scale)
    tot = var_carp + var_prep + var_res
    # p con z (lo que reporta statsmodels) y con t de 5 gl (7 carpetas - 2 parámetros entre carpetas)
    p_z = 2 * stats.norm.sf(abs(b / se))
    p_t5 = 2 * stats.t.sf(abs(b / se), 5)
    q5 = stats.t.ppf(0.975, 5)
    return dict(est=b, lo=b - q5 * se, hi=b + q5 * se, p=p_t5, p_z=p_z,
                icc_carpeta=var_carp / tot, icc_prep=var_prep / tot,
                tanda=(r.params.filter(like="tanda").round(3).to_dict() if con_tanda else None),
                tanda_p=(r.pvalues.filter(like="tanda").round(4).to_dict() if con_tanda else None),
                converged=r.converged)


# ---------- tablas por nivel ----------
prep_med = cel.groupby(["grupo", "carpeta", "tanda", "preparado"])[APP].median().reset_index()
carp_app = cel.groupby(["grupo", "carpeta"])[APP].mean().reset_index()
carp = prep_med.groupby(["grupo", "carpeta"])[APP].mean().reset_index()
prep_med.to_csv(OUT / "medianas_por_preparado.csv", index=False)
carp.to_csv(OUT / "medias_por_carpeta.csv", index=False)

filas = []
for y in APP:
    rec = dict(metrica=y)
    for nivel, t in (("celula", cel), ("preparado", prep_med), ("carpeta_app", carp_app), ("carpeta", carp)):
        a = t.loc[t.grupo == "CTL", y].dropna().to_numpy()
        b = t.loc[t.grupo == "Hipoxia", y].dropna().to_numpy()
        d, lo, hi, _ = welch_ci(a, b)
        tn, p = test_app(a, b)
        rec.update({f"{nivel}_n": f"{len(a)}/{len(b)}", f"{nivel}_ctl": a.mean(), f"{nivel}_est": d,
                    f"{nivel}_lo": lo, f"{nivel}_hi": hi, f"{nivel}_test": tn, f"{nivel}_p": p})
        if nivel == "preparado":
            ti, pi, si = test_informe(a, b)
            rec.update(prep_inf_test=ti, prep_inf_p=pi, prep_inf_stat=si,
                       prep_ctl_med=np.median(a), prep_hip_med=np.median(b))
        if nivel == "carpeta":
            pp, ntot = perm_exacta(a, b)
            rec.update(carpeta_perm_p=pp, carpeta_perm_n=ntot,
                       carpeta_mw_p=stats.mannwhitneyu(a, b, alternative="two-sided", method="exact").pvalue,
                       carpeta_welch_p=stats.ttest_ind(a, b, equal_var=False).pvalue)
            sp = np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))
            dz = d / sp
            rec.update(carpeta_d=dz,
                       carpeta_potencia=TTestIndPower().power(abs(dz), nobs1=4, ratio=3 / 4, alpha=0.05))
    filas.append(rec)
res = pd.DataFrame(filas)

mix = []
for y in PRINCIPALES + EXTRA:
    for ct in (False, True):
        try:
            r = mixto(cel, y, ct)
        except Exception as e:  # noqa
            r = dict(error=str(e))
        r.update(metrica=y, con_tanda=ct)
        mix.append(r)
mix = pd.DataFrame(mix)
res.to_csv(OUT / "niveles_todas.csv", index=False)
mix.to_csv(OUT / "mixtos.csv", index=False)

# ---------- impresión ----------
def fmt(r, nivel):
    return f"{r[nivel+'_est']:+.3g} [{r[nivel+'_lo']:+.3g}, {r[nivel+'_hi']:+.3g}]"

print("== Tabla principal: diferencia Hipoxia - CTL [IC 95 %] y p por nivel")
for y in PRINCIPALES + EXTRA:
    r = res[res.metrica == y].iloc[0]
    print(f"\n### {y}")
    for nivel in ("celula", "preparado", "carpeta_app", "carpeta"):
        print(f"  {nivel:12s} n={r[nivel+'_n']:7s} CTL={r[nivel+'_ctl']:.3g}  dif={fmt(r, nivel)} "
              f"({100*r[nivel+'_est']/r[nivel+'_ctl']:+.0f} %)  test_app={r[nivel+'_test']} p={r[nivel+'_p']:.3g}")
    print(f"  preparado (lógica informe) test={r.prep_inf_test} stat={r.prep_inf_stat:.3f} p={r.prep_inf_p:.3g} "
          f"mediana CTL={r.prep_ctl_med:.3g} Hip={r.prep_hip_med:.3g}")
    print(f"  carpeta: permutación exacta p={r.carpeta_perm_p:.3f} (de {r.carpeta_perm_n}); MW exacto p={r.carpeta_mw_p:.3f}; "
          f"Welch p={r.carpeta_welch_p:.3g}; d={r.carpeta_d:.2f}; potencia t (α=0,05) para ese d={r.carpeta_potencia:.2f}")
    for _, m in mix[mix.metrica == y].iterrows():
        if "error" in m and isinstance(m.get("error"), str):
            print("  mixto ERROR", m["error"]); continue
        print(f"  mixto{' +tanda' if m.con_tanda else '       '} dif={m.est:+.3g} [{m.lo:+.3g}, {m.hi:+.3g}] p(t5)={m.p:.3g} p(z)={m.p_z:.3g} "
              f"ICC carpeta={m.icc_carpeta:.3f} ICC prep={m.icc_prep:.3f} conv={m.converged}"
              + (f" tanda={m.tanda} p={m.tanda_p}" if m.con_tanda else ""))

print("\n== Multiplicidad: métricas de la app (", len(APP), ") con p<0,05 por nivel")
for nivel in ("celula", "preparado", "carpeta_app", "carpeta"):
    p = res[nivel + "_p"].to_numpy()
    bh = multipletests(p, method="fdr_bh")[0]
    print(f"  {nivel:12s} p<0,05: {(p<0.05).sum():2d}   tras BH: {bh.sum():2d}   -> {list(res.metrica[p<0.05])}")
print(f"  carpeta perm exacta p<0,05: {(res.carpeta_perm_p<0.05).sum()} (mínimo posible = {2/35:.4f})")

print("\n== Potencia con 4 vs 3 carpetas (t de dos colas, α=0,05)")
pw = TTestIndPower()
print("  d detectable con 80 %:", round(pw.solve_power(nobs1=4, ratio=0.75, alpha=0.05, power=0.8), 2))
for d in (0.5, 1, 1.5, 2):
    print(f"  potencia para d={d}: {pw.power(d, nobs1=4, ratio=0.75, alpha=0.05):.2f}")
for d in (1.0, 1.5):
    n = pw.solve_power(effect_size=d, alpha=0.05, power=0.8, ratio=1)
    print(f"  unidades por grupo para d={d} con 80 %: {np.ceil(n):.0f}")
print("  Mann-Whitney exacto 4 vs 3: p mínimo bilateral =", round(stats.mannwhitneyu([1,2,3,4],[5,6,7], method='exact').pvalue, 4))
