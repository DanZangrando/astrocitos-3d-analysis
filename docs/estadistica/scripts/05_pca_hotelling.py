"""PCA + Hotelling T² sobre PC1-PC2 (informe 5.3) en tres niveles.
Uso: uv run --python 3.12 --with pandas==2.3.2 --with scipy==1.16.1 --with numpy==2.2.6 python 05_pca_hotelling.py <raiz>
"""
import numpy as np, pandas as pd
from scipy import stats
import cargar
V = ["total_branch_length_um", "peak_intersections", "auc", "critical_radius_um"]
cel = cargar.celulas()
def hotelling(X, g):
    a, b = X[g == 0], X[g == 1]; n1, n2, p = len(a), len(b), X.shape[1]
    S = ((n1-1)*np.cov(a.T) + (n2-1)*np.cov(b.T)) / (n1+n2-2)
    d = a.mean(0) - b.mean(0)
    T2 = n1*n2/(n1+n2) * d @ np.linalg.solve(S, d)
    F = (n1+n2-p-1) / (p*(n1+n2-2)) * T2
    return T2, F, (p, n1+n2-p-1), stats.f.sf(F, p, n1+n2-p-1)
def pca2(X):
    Z = (X - X.mean(0)) / X.std(0)  # StandardScaler (ddof=0)
    U, s, Vt = np.linalg.svd(Z, full_matrices=False)
    var = s**2 / (s**2).sum()
    return Z @ Vt[:2].T, var[:2]
tablas = {
  "célula": cel,
  "preparado (media)": cel.groupby(["grupo","carpeta","preparado"])[V].mean().reset_index(),
  "preparado (mediana)": cel.groupby(["grupo","carpeta","preparado"])[V].median().reset_index(),
  "carpeta (media de medianas por preparado)": cel.groupby(["grupo","carpeta","preparado"])[V].median().reset_index().groupby(["grupo","carpeta"])[V].mean().reset_index(),
  "carpeta (app: media de células)": cel.groupby(["grupo","carpeta"])[V].mean().reset_index(),
}
for k, t in tablas.items():
    X = t[V].to_numpy(float); g = (t.grupo == "Hipoxia").to_numpy().astype(int)
    pcs, var = pca2(X)
    T2, F, df, p = hotelling(pcs, g)
    print(f"{k:45s} n={(g==0).sum()}/{(g==1).sum()}  PC1={100*var[0]:.1f}% PC2={100*var[1]:.1f}%  T2={T2:.2f} F{df}={F:.2f} p={p:.3g}")
print("Informe: PC1 92.1 %, PC2 4.7 %, T2 = 7.58, p = 0.033")
