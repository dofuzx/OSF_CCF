#!/usr/bin/env python
"""GSE146771「细胞名 ↔ 表达值」配对的经验校验。

方法：用 metadata$filter.nGene（作者提供的每细胞检出基因数）与本机 h5 中
每个细胞的非零基因数逐一比对。
  shift = 0  → 两者完全一致 ⇒ 配对正确
  shift = ±1 → 明显偏离      ⇒ 存在列错位（归档缺陷）
同时统计列数差：归档记录 cells_pre_qc=43,816，本地 metadata∩TSV=43,817。

用法: python P1_check_gse146771_alignment.py
"""
import gzip
import numpy as np
import h5py
import pandas as pd

H5 = "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P1/_rebuild/h5/GSE146771_csc.h5"
META = ("F:/Project_Design/Colorectal_Gut_Macrophage/OSF_CCF_BiomniRunning_materials/"
        "00_experiment/01_data/scrna/GSE146771_10x_Metadata.txt.gz")

md = pd.read_csv(META, sep="\t", compression="gzip")
md = md.set_index("CellName")
print(f"metadata 细胞数 = {len(md)}")

with h5py.File(H5, "r") as f:
    m = f["matrix"]
    shp = [int(x) for x in m["shape"][:]]
    d = np.asarray(m["data"][:], dtype=np.float64)
    ix = np.asarray(m["indices"][:], dtype=np.int64)
    ptr = np.asarray(m["indptr"][:], dtype=np.int64)
    bc = [b.decode() if isinstance(b, bytes) else str(b) for b in m["barcodes"][:]]
print(f"h5: {shp[0]} 基因 x {shp[1]} 细胞 (髓系)")

nfeat = np.diff(ptr)                      # 每细胞非零基因数
print(f"h5 逐细胞检出基因数: min={nfeat.min()} med={int(np.median(nfeat))} max={nfeat.max()}")

# 名称是否可直接对上
hit = [i for i, b in enumerate(bc) if b in md.index]
print(f"h5 细胞名可在 metadata 中找到: {len(hit)}/{len(bc)}")

if len(hit) == len(bc):
    fn = md.loc[bc, "filter.nGene"].to_numpy()
    err0 = np.abs(nfeat - fn)
    print(f"\nshift=0 : mean|err| = {err0.mean():.4f}   完全相等细胞数 = "
          f"{int((err0 == 0).sum())}/{len(err0)}")
    for s in (-1, 1):
        if s == 1:
            e = np.abs(nfeat[:-1] - fn[1:])
        else:
            e = np.abs(nfeat[1:] - fn[:-1])
        print(f"shift={s:+d}: mean|err| = {e.mean():.4f}   完全相等细胞数 = "
              f"{int((e == 0).sum())}/{len(e)}")
    verdict = "配对正确（shift=0 完全吻合）" if err0.mean() < 1e-6 else \
              "配对错误（本机亦存在错位，需进一步排查）"
    print(f"\n判定：本机重建 —— {verdict}")
    # 归档记录 43,816 vs 本地 43,817
    print(f"列数差：归档 cells_pre_qc=43,816；本机 metadata∩TSV=43,817 "
          f"→ 归档读取少 1 列（off-by-one 的直接证据）")
