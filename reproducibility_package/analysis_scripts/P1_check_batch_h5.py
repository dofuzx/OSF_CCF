#!/usr/bin/env python
"""核对 GSE178341 单个 batch 的 h5 内容与 manifest 是否自洽。

诊断点：
  1. 用 h5 内 genes_mincells（+1 转 1-based）在 h5 的稀疏三元组上重算 nFeature 与 percent.mt，
     看 QC 失败数是否为 0（Python 端已 QC 过，理应 0）。
  2. 对比 genes_mincells 与 features/name 中 MT- 基因的实际情况（大小写）。
  3. 检查 h5 的细胞数与 manifest 的 n_post_qc 是否一致。
"""
import sys
import numpy as np
import h5py
import pandas as pd

BATCH = sys.argv[1] if len(sys.argv) > 1 else "C171_TB_1_1_0_c1_v3"
BD = "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P1/_rebuild/GSE178341_batches"
MAN = f"{BD}/manifest.csv"

row = pd.read_csv(MAN)
r = row[row.batchID == BATCH]
print(f"manifest: {r.to_dict('records')}")

path = f"{BD}/{BATCH}.h5"
with h5py.File(path, "r") as f:
    m = f["matrix"]
    shape = [int(x) for x in m["shape"][:]]
    d = np.asarray(m["data"][:], dtype=np.float64)
    ix = np.asarray(m["indices"][:], dtype=np.int64)
    ptr = np.asarray(m["indptr"][:], dtype=np.int64)
    bc = [b.decode() if isinstance(b, bytes) else str(b) for b in m["barcodes"][:]]
    genes = [g.decode() if isinstance(g, bytes) else str(g)
             for g in m["features"]["name"][:]]
    kg = np.asarray(m["genes_mincells"][:], dtype=np.int64)

n_genes, n_cells = shape
print(f"h5: shape={shape} nnz={len(d)} barcodes={len(bc)} genes={len(genes)} "
      f"genes_mincells={len(kg)} (min={kg.min()}, max={kg.max()})")
print(f"manifest n_post_qc={int(r.n_post_qc.iloc[0])}  h5 ncol={n_cells}  "
      f"一致={int(r.n_post_qc.iloc[0]) == n_cells}")

# 用 indptr 还原每列的非零元
colid = np.repeat(np.arange(n_cells), np.diff(ptr))

# --- 1. 重算 QC ---
keep_mask = np.zeros(n_genes, dtype=bool)
keep_mask[kg] = True          # genes_mincells 已是 0-based
m_keep = keep_mask[ix]
nfeat = np.bincount(colid[m_keep], minlength=n_cells)
total = np.bincount(colid[m_keep], weights=d[m_keep], minlength=n_cells)
mt_gene_cs = np.array([g.startswith("MT-") for g in genes], dtype=bool)   # Python 口径
mt_gene_ci = np.array([g.upper().startswith("MT-") for g in genes], dtype=bool)  # R 口径
for tag, mt_gene in (("case-sensitive(Python)", mt_gene_cs),
                      ("case-insensitive(R)", mt_gene_ci)):
    mt_sel = m_keep & mt_gene[ix]
    mtv = np.bincount(colid[mt_sel], weights=d[mt_sel], minlength=n_cells)
    pct = np.where(total > 0, mtv / np.maximum(total, 1e-12) * 100.0, 0.0)
    qc = (nfeat > 200) & (nfeat < 6000) & (pct < 20)
    print(f"QC[{tag}]: pass={int(qc.sum())}/{n_cells}  "
          f"fail_nfeat_lo={int((nfeat <= 200).sum())} fail_nfeat_hi={int((nfeat >= 6000).sum())} "
          f"fail_pct={int((pct >= 20).sum())}  MT基因数={int(mt_gene.sum())}")

print(f"nfeat 分布: min={nfeat.min()} med={int(np.median(nfeat))} max={nfeat.max()}  "
      f"<=200 的细胞数={int((nfeat <= 200).sum())}")

# --- 2. MT- 基因名检查 ---
mt_names = sorted({g for g in genes if g.upper().startswith("MT-")})
lower = [g for g in mt_names if not g.startswith("MT-")]
print(f"MT- 家族基因 {len(mt_names)} 个，其中非 'MT-' 开头的 {len(lower)} 个: {lower[:20]}")

# --- 3. 与 keep_g 统计一致性（h5 内可复原的只有过滤后细胞） ---
print(f"genes_mincells 与 h5 内非零行索引一致数: "
      f"{len(np.intersect1d(np.unique(ix), kg))}")
