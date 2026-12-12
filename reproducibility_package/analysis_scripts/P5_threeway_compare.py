#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
P5 三方对照分析：归档 M6_docking_scores.csv × 归档 P5_vina_score_decomposition.csv
                  × 本次复算 P5_vina_score_decomposition_rerun.csv

回答两个问题：
  Q1 本次复算与哪一份归档表更一致？（判定"哪张表是离群值"）
  Q2 归档 P5 补跑表的偏差是否集中于特定受体？（定位方法学原因）
"""
import csv
import pathlib
import statistics as st

ARCH_M6 = pathlib.Path(r"F:/Project_Design/Colorectal_Gut_Macrophage/"
                       r"OSF_CCF_BiomniRunning_materials/00_experiment/03_outputs/M6_docking/"
                       r"M6_docking_scores.csv")
ARCH_P5 = pathlib.Path(r"D:/AIwork/OSF/mSystems/P5/P5_vina_score_decomposition.csv")
RERUN = pathlib.Path(r"D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P5/P5_vina_rerun/"
                     r"P5_vina_score_decomposition_rerun.csv")
OUT = pathlib.Path(r"D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P5/P5_vina_rerun/"
                   r"P5_threeway_comparison.csv")


def read(p, col):
    with open(p, newline="", encoding="utf-8-sig") as fh:
        return {(r["receptor"], r["ligand"]): float(r[col]) for r in csv.DictReader(fh)}


m6 = read(ARCH_M6, "vina_affinity_kcal_mol")
p5 = read(ARCH_P5, "vina_total")
rr = read(RERUN, "vina_total")

keys = [k for k in m6 if k in p5 and k in rr]
rows = []
for rec, lig in keys:
    rows.append({
        "receptor": rec, "ligand": lig,
        "archived_M6": round(m6[(rec, lig)], 3),
        "archived_P5_rerun": round(p5[(rec, lig)], 3),
        "new_rerun": round(rr[(rec, lig)], 3),
        "d_new_vs_M6": round(rr[(rec, lig)] - m6[(rec, lig)], 3),
        "d_P5_vs_M6": round(p5[(rec, lig)] - m6[(rec, lig)], 3),
        "d_new_vs_P5": round(rr[(rec, lig)] - p5[(rec, lig)], 3),
        "abs_new_vs_M6": abs(round(rr[(rec, lig)] - m6[(rec, lig)], 3)),
        "abs_P5_vs_M6": abs(round(p5[(rec, lig)] - m6[(rec, lig)], 3)),
    })
rows.sort(key=lambda r: (r["receptor"], r["ligand"]))

with open(OUT, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)

print(f"{'受体':<10}{'新复算 vs M6':>14}{'归档P5 vs M6':>14}   (mean |Δ|)")
for rec in ["FXR", "TLR4_MD2", "TGR5", "TREM2", "TIGIT"]:
    sub = [r for r in rows if r["receptor"] == rec]
    if not sub:
        continue
    a = st.mean(r["abs_new_vs_M6"] for r in sub)
    b = st.mean(r["abs_P5_vs_M6"] for r in sub)
    print(f"{rec:<10}{a:>14.3f}{b:>14.3f}")
a_all = st.mean(r["abs_new_vs_M6"] for r in rows)
b_all = st.mean(r["abs_P5_vs_M6"] for r in rows)
print(f"{'总体':<10}{a_all:>14.3f}{b_all:>14.3f}   (n={len(rows)} 复合物)")

n1 = sum(1 for r in rows if r["abs_new_vs_M6"] <= 0.5)
n2 = sum(1 for r in rows if r["abs_P5_vs_M6"] <= 0.5)
print(f"\n与归档 M6 一致(≤0.5 kcal/mol): 本次复算 {n1}/{len(rows)}   归档P5补跑表 {n2}/{len(rows)}")
n1b = sum(1 for r in rows if r["abs_new_vs_M6"] <= 1.0)
n2b = sum(1 for r in rows if r["abs_P5_vs_M6"] <= 1.0)
print(f"与归档 M6 一致(≤1.0 kcal/mol): 本次复算 {n1b}/{len(rows)}   归档P5补跑表 {n2b}/{len(rows)}")
print(f"\n写出: {OUT}")
