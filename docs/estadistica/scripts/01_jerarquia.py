"""Conteos por nivel de la jerarquía y chequeos de la tabla.

Uso: uv run --with pandas==2.3.2 python 01_jerarquia.py <raiz_del_proyecto>
"""
import pandas as pd

import cargar

pd.set_option("display.width", 200)
pd.set_option("display.max_rows", 200)

prep = cargar.listar_preparados()
print("Preparados sin carpeta procesada:", (~prep.procesado).sum())

cel = cargar.celulas()
nuc = cargar.nucleos()
cur = cargar.curvas_sholl()

print("\n== Merge esqueleto x sholl_summary por label")
print(cel["merge_ok"].value_counts())

print("\n== Conteo global")
print("grupos:", cel.groupby("grupo")["carpeta"].nunique().to_dict())
print("preparados por grupo:", prep.groupby("grupo").size().to_dict())
print("celulas por grupo:", cel.groupby("grupo").size().to_dict())
print("curvas (celulas con Sholl) por grupo:", cur.groupby("grupo")["celula"].nunique().to_dict())
print("radios por curva:", cur.groupby("celula").size().describe().to_dict())
print("filas de la tabla del mixedlm de la app:", len(cur))

print("\n== Preparados por carpeta y tanda")
t = prep.pivot_table(index=["grupo", "carpeta"], columns="tanda", values="preparado", aggfunc="count", fill_value=0)
t["total"] = t.sum(axis=1)
print(t)
print("\nPreparados por grupo y tanda")
print(prep.pivot_table(index="grupo", columns="tanda", values="preparado", aggfunc="count", fill_value=0))

print("\n== Celulas por preparado")
cpp = cel.groupby(["grupo", "carpeta", "tanda", "preparado"]).size().rename("n_celulas").reset_index()
print(cpp.to_string(index=False))
print("\nResumen celulas por preparado, por grupo:")
print(cpp.groupby("grupo")["n_celulas"].describe())

print("\n== Celulas por carpeta")
cpc = cel.groupby(["grupo", "carpeta"]).agg(n_prep=("preparado", "nunique"), n_celulas=("celula", "size"))
print(cpc)

print("\n== Celulas por carpeta y tanda")
print(cel.pivot_table(index=["grupo", "carpeta"], columns="tanda", values="label", aggfunc="count", fill_value=0))

print("\n== Nucleos: candidatos a astrocito vs celulas con esqueleto")
cand = nuc[nuc.is_astrocyte_candidate == True]
k = cand.groupby("preparado").size().rename("candidatos").to_frame().join(cel.groupby("preparado").size().rename("esqueletos"), how="outer")
print("total candidatos:", len(cand), " total esqueletos:", len(cel))
lab_ok = cel.merge(cand[["preparado", "label"]], on=["preparado", "label"], how="left", indicator=True)["_merge"].value_counts()
print("esqueletos con nucleo candidato del mismo label:", lab_ok.to_dict())
print("preparados donde candidatos != esqueletos:", (k.candidatos != k.esqueletos).sum())
