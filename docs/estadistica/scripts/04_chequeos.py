"""Chequeos de procedencia: AUC del informe y corrección de esfericidad de la ANOVA mixta.
Uso: uv run --python 3.12 --with pandas==2.3.2 --with scipy==1.16.1 --with numpy==2.2.6 python 04_chequeos.py <raiz>
"""
import numpy as np, pandas as pd
from scipy import stats
import cargar
cur = cargar.curvas_sholl(); cel = cargar.celulas()
def tr(g): return np.trapezoid(g.intersections, g.radius_um)
cands = {}
pcurve = cur.groupby(["grupo","preparado","radius_um"]).intersections.mean().reset_index()
cands["AUC de la curva media por preparado"] = pcurve.groupby(["grupo","preparado"]).apply(tr).rename("v").reset_index()
cands["media de AUC por preparado"] = cel.groupby(["grupo","preparado"]).auc.mean().rename("v").reset_index()
cands["mediana de AUC por preparado"] = cel.groupby(["grupo","preparado"]).auc.median().rename("v").reset_index()
for k, t in cands.items():
    a = t[t.grupo=="CTL"].v; b = t[t.grupo=="Hipoxia"].v
    w = stats.ttest_ind(a,b,equal_var=False)
    print(f"{k}: mediana CTL {a.median():.2f} IQR {a.quantile(.25):.2f}-{a.quantile(.75):.2f} | Hip {b.median():.2f} IQR {b.quantile(.25):.2f}-{b.quantile(.75):.2f} | t={w.statistic:.3f} p={w.pvalue:.3g}")
print("Informe: CTL 53.50 [36.14-81.05], Hip 40.43 [28.27-53.21], t=2.576 p=0.014")
# esfericidad: GG aplicado a la interacción
for nombre, F, d1, d2, eps in (("sujeto=preparado", 2.5690, 50, 2100, 0.0442), ("sujeto=carpeta", 1.5442, 50, 250, 0.0257)):
    print(f"{nombre}: interacción F={F} p sin corregir={stats.f.sf(F,d1,d2):.3g}  p GG (eps={eps})={stats.f.sf(F,d1*eps,d2*eps):.3g}")
