"""Perfil de Sholl: modelo de la app contra modelos que respetan la jerarquía.

1. mixedlm de la página 06 (l. 296-312): intersections ~ group * radius_um, intercepto aleatorio por carpeta,
   una fila por célula x radio.
2. Mismo modelo fijo sobre curvas medias por preparado, con intercepto y pendiente aleatorios por carpeta
   y componentes de varianza de preparado (intercepto y pendiente).
3. Dos etapas: pendiente OLS por célula -> mediana por preparado -> media por carpeta -> 4 vs 3.
4. Comparación punto a punto con FDR (página 06, l. 223-293) a nivel célula y a nivel carpeta.
5. ANOVA mixta tipo paper (pingouin, sujeto = preparado) sobre los datos actuales.
6. AUC por trapecios desde sholl_2d_native (como la página 06, l. 851-867) frente a sholl_summary.auc.

Uso: uv run --python 3.12 --with pandas==2.3.2 --with scipy==1.16.1 --with statsmodels==0.14.5 \
       --with numpy==2.2.6 --with pingouin==0.5.5 python 03_sholl.py <raiz_del_proyecto>
"""
import itertools
import warnings

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats
from statsmodels.stats.multitest import multipletests

import cargar

warnings.filterwarnings("ignore")
pd.set_option("display.width", 220)

cur = cargar.curvas_sholl()
cur["group"] = np.where(cur.grupo == "Hipoxia", "Hypoxia", "CTL")

# ---------- 1. modelo de la app ----------
print("== 1. mixedlm de la app (filas = célula x radio, intercepto aleatorio por carpeta)")
d = cur.rename(columns={"carpeta": "individual"})
r_app = smf.mixedlm("intersections ~ group * radius_um", d, groups=d["individual"]).fit()
print(r_app.summary().tables[1])
print("filas:", len(d), " grupos:", d.individual.nunique())

# ---------- 2. modelo jerárquico sobre curvas por preparado ----------
print("\n== 2. curvas medias por preparado; intercepto+pendiente aleatorios por carpeta; VC preparado")
pc = cur.groupby(["group", "carpeta", "preparado", "tanda", "radius_um"])["intersections"].mean().reset_index()
pc["r10"] = pc.radius_um / 10.0  # radio en decenas de µm para estabilidad numérica
m2 = smf.mixedlm("intersections ~ group * r10", pc, groups=pc["carpeta"], re_formula="~r10",
                 vc_formula={"prep": "0 + C(preparado)", "prep_r": "0 + C(preparado):r10"})
r2 = m2.fit(reml=True, method=["lbfgs", "powell"])
print(r2.summary().tables[1])
b, se = r2.params["group[T.Hypoxia]:r10"], r2.bse["group[T.Hypoxia]:r10"]
print(f"interacción por 10 µm: {b:.3f} [{b-stats.t.ppf(.975,5)*se:.3f}, {b+stats.t.ppf(.975,5)*se:.3f}] "
      f"p(z)={2*stats.norm.sf(abs(b/se)):.3g} p(t5)={2*stats.t.sf(abs(b/se),5):.3g}  conv={r2.converged}")
# lo mismo con el app sobre las mismas curvas (sin pendiente aleatoria) para aislar el efecto
r2b = smf.mixedlm("intersections ~ group * r10", pc, groups=pc["carpeta"]).fit()
print(f"misma tabla por preparado, sólo intercepto por carpeta: interacción {r2b.params['group[T.Hypoxia]:r10']:.3f} "
      f"SE {r2b.bse['group[T.Hypoxia]:r10']:.3f} p={r2b.pvalues['group[T.Hypoxia]:r10']:.3g}")

# ---------- 3. dos etapas ----------
print("\n== 3. dos etapas: pendiente por célula -> preparado (mediana) -> carpeta (media)")
def pendiente(g):
    return np.polyfit(g.radius_um, g.intersections, 1)[0]
sl = cur.groupby(["group", "carpeta", "preparado", "celula"]).apply(pendiente).rename("pend").reset_index()
# pendiente en la parte descendente (radio >= 5 µm, después del pico típico)
sl2 = cur[cur.radius_um >= 5].groupby(["group", "carpeta", "preparado", "celula"]).apply(pendiente).rename("pend_desc").reset_index()
sl = sl.merge(sl2, on=["group", "carpeta", "preparado", "celula"])
for col in ("pend", "pend_desc"):
    pp = sl.groupby(["group", "carpeta", "preparado"])[col].median().reset_index()
    ca = pp.groupby(["group", "carpeta"])[col].mean().reset_index()
    a = ca.loc[ca.group == "CTL", col].to_numpy(); bb = ca.loc[ca.group == "Hypoxia", col].to_numpy()
    dlt = bb.mean() - a.mean()
    w = stats.ttest_ind(bb, a, equal_var=False)
    ci = w.confidence_interval()
    x = np.r_[a, bb]; obs = abs(dlt); cnt = 0; tot = 0
    for idx in itertools.combinations(range(7), 3):
        m = np.zeros(7, bool); m[list(idx)] = True; tot += 1
        cnt += abs(x[m].mean() - x[~m].mean()) >= obs - 1e-12
    print(f"  {col}: CTL {a.mean():.4f} Hip {bb.mean():.4f}  dif={dlt:+.4f} intersecc/µm [{ci.low:+.4f}, {ci.high:+.4f}] "
          f"Welch p={w.pvalue:.3g}  perm exacta p={cnt/tot:.3f}")
    print("   por carpeta:", ca.round(4).to_dict("records"))
    # nivel célula, como si fueran independientes
    ac = sl.loc[sl.group == "CTL", col]; bc = sl.loc[sl.group == "Hypoxia", col]
    print(f"   nivel célula (n={len(ac)}/{len(bc)}): MW p={stats.mannwhitneyu(ac, bc).pvalue:.3g}")

# ---------- 4. punto a punto con FDR ----------
print("\n== 4. punto a punto + FDR (lógica de la app)")
def pointwise(df):
    out = []
    for r, g in df.groupby("radius_um"):
        a = g.loc[g.group == "CTL", "intersections"].to_numpy(); b = g.loc[g.group == "Hypoxia", "intersections"].to_numpy()
        if len(a) < 3 or len(b) < 3 or (np.var(a) < 1e-10 and np.var(b) < 1e-10):
            continue
        try:
            na = stats.shapiro(a).pvalue > .05
        except Exception:
            na = False
        try:
            nb = stats.shapiro(b).pvalue > .05
        except Exception:
            nb = False
        p = stats.ttest_ind(a, b, equal_var=False).pvalue if (na and nb) else stats.mannwhitneyu(a, b).pvalue
        out.append((r, p))
    o = pd.DataFrame(out, columns=["r", "p"])
    o["sig"] = multipletests(o.p, method="fdr_bh")[0]
    return o
pw_c = pointwise(cur)
ind = cur.groupby(["group", "carpeta", "radius_um"])["intersections"].mean().reset_index()
pw_i = pointwise(ind)
print(f"  nivel célula: {pw_c.sig.sum()} de {len(pw_c)} radios significativos (FDR); rango {pw_c.r[pw_c.sig].min()}–{pw_c.r[pw_c.sig].max()} µm")
print(f"  nivel carpeta (opción 'Por Individuo'): {pw_i.sig.sum()} de {len(pw_i)}; p crudo mínimo {pw_i.p.min():.3g}")

# ---------- 5. ANOVA mixta tipo paper ----------
print("\n== 5. ANOVA mixta (pingouin, sujeto = preparado), como generate_report.py, sobre los datos actuales")
import pingouin as pg
pcm = cur.groupby(["group", "preparado", "radius_um"])["intersections"].mean().reset_index()
aov = pg.mixed_anova(data=pcm, dv="intersections", within="radius_um", between="group", subject="preparado")
print(aov.round(4).to_string())
cam = cur.groupby(["group", "carpeta", "radius_um"])["intersections"].mean().reset_index()
aov2 = pg.mixed_anova(data=cam, dv="intersections", within="radius_um", between="group", subject="carpeta")
print("  mismo con sujeto = carpeta:")
print(aov2.round(4).to_string())

# ---------- 6. AUC ----------
print("\n== 6. AUC: sholl_summary.auc frente a trapecios sobre sholl_2d_native")
auc_tr = cur.sort_values("radius_um").groupby(["grupo", "preparado", "label"]).apply(
    lambda g: np.trapezoid(g.intersections, g.radius_um)).rename("auc_trapz").reset_index()
cel = cargar.celulas()[["preparado", "label", "auc"]]
k = auc_tr.merge(cel, on=["preparado", "label"])
print("  correlación:", round(k[["auc", "auc_trapz"]].corr().iloc[0, 1], 4), " cociente mediano:", round((k.auc_trapz / k.auc).median(), 3))
pm = k.groupby(["grupo", "preparado"])[["auc", "auc_trapz"]].median().reset_index()
for c in ("auc", "auc_trapz"):
    a = pm.loc[pm.grupo == "CTL", c]; b = pm.loc[pm.grupo == "Hipoxia", c]
    t = stats.ttest_ind(a, b, equal_var=False)
    print(f"  {c}: mediana de medianas CTL {a.median():.2f} Hip {b.median():.2f}; Welch t={t.statistic:.3f} p={t.pvalue:.3g}")
