#!/usr/bin/env python
"""量化偏离 D-P1-01：数据集级 min.cells=3 的作用层级差异。

归档 M2a_run.R process_dataset():
    q <- qc_by_sample(...)                          # q$counts = 全部 singlet
    s <- CreateSeuratObject(q$counts, min.cells=3)  # ← min.cells=3 作用在 **singlet 全集**
    s_m <- subset(s, cells = mk$cells)              # 髓系子集继承该基因空间

本机流水线:
    髓系子集 → 数据集级 min.cells=3                 # ← 作用在 **髓系子集**

差异 = 「在 ≥3 个细胞中表达」这一阈值所依赖的细胞集合不同（singlet 全集 vs 髓系子集）。
本脚本用 GSE178341 的 180 个 h5（QC 通过细胞全集 252,726 个）统计每基因细胞数，
得到归档口径的基因空间，与本机髓系子集的基因空间**按行索引**比较
（不能按基因名比较：Seurat 会把 '_' 换成 '-'，按名字比会全不相交）。

用法: python P1_quantify_mincells_level.py
输出: 控制台 + P1/_rebuild/mincells_level_deviation.csv
"""
import os
import glob
import numpy as np
import h5py
import pandas as pd

REB = "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P1/_rebuild"
BD = f"{REB}/GSE178341_batches"
OUT = f"{REB}/mincells_level_deviation.csv"

files = sorted(glob.glob(f"{BD}/*.h5"))
print(f"batch h5 数: {len(files)}")

n_genes = None
gcount_all = None
n_cells_all = 0
for i, f in enumerate(files, 1):
    with h5py.File(f, "r") as h:
        m = h["matrix"]
        sh = [int(x) for x in m["shape"][:]]
        if n_genes is None:
            n_genes = sh[0]
            gcount_all = np.zeros(n_genes, dtype=np.int64)
        ix = np.asarray(m["indices"][:], dtype=np.int64)
        gcount_all += np.bincount(ix, minlength=n_genes)
        n_cells_all += sh[1]
    if i % 60 == 0:
        print(f"  [{i}/{len(files)}] 已累计细胞 {n_cells_all:,}")

print(f"QC 通过细胞全集: {n_cells_all:,}  (归档 singlet = 242,423，作为代理)")
g_arch = set((np.flatnonzero(gcount_all >= 3) + 1).tolist())     # 1-based 行索引
print(f"归档口径(代理)基因空间: {len(g_arch)}")

res = {
    "n_genes_raw": n_genes,
    "n_cells_qc_passed": n_cells_all,
    "n_genes_mincells3_over_qc_passed": len(g_arch),
}

gcount_csv = f"{REB}/_myeloid_gcount_full.csv"
if os.path.exists(gcount_csv):
    d = pd.read_csv(gcount_csv)
    keep_my = set(d.loc[d.n_cells >= 3, "gidx"].tolist())
    res["n_cells_myeloid"] = 35589
    res["n_genes_mincells3_over_myeloid"] = len(keep_my)
    res["n_in_archive_not_in_rebuild"] = len(g_arch - keep_my)
    res["n_in_rebuild_not_in_archive"] = len(keep_my - g_arch)
    res["pct_gene_space_retained"] = round(100 * len(keep_my & g_arch) / max(len(g_arch), 1), 3)
    print(f"本机口径(髓系子集)基因空间: {len(keep_my)}")
    print(f"交集: {len(keep_my & g_arch)}   归档有而本机无: {len(g_arch-keep_my)}   "
          f"本机有而归档无: {len(keep_my-g_arch)}")
    print(f"本机保留归档基因空间的比例: {res['pct_gene_space_retained']}%")
    diff = d[(d.gidx.isin(list(g_arch - keep_my)))]
    if len(diff):
        print(f"  「归档有而本机无」的基因在髓系子集中的细胞数: "
              f"max={diff.n_cells.max()} 中位={int(diff.n_cells.median())} min={diff.n_cells.min()}")
        print(f"  其中在髓系子集中仍 >=3 细胞（本应保留）的个数: {int((diff.n_cells>=3).sum())}")
else:
    print("缺少 _myeloid_gcount_full.csv，请先跑 P1_export_myeloid_gcount.R")

pd.DataFrame([res]).to_csv(OUT, index=False)
print("已写出:", OUT)
print(res)
