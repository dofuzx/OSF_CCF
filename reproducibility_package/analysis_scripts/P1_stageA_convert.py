#!/usr/bin/env python
# =============================================================================
# P1_stageA_convert.py —— 把 4 个文本矩阵数据集转成 10x v3 风格 CSC HDF5
#
# 文件结构（已逐一实测确认）
# =============================================================================
#   GSE132465_raw_UMI.txt        33,695 基因(行) × 63,689 细胞(列)，TSV
#   GSE144735_raw_UMI.txt        33,695 基因(行) × 27,414 细胞(列)，TSV
#   GSE146771_10x_TPM.txt        13,539 基因(行) × 43,817 细胞(列)，空格分隔
#   GSE192935_RawCounts_HumanSC  33,695 基因(行) × 18,008 细胞(列)，分号分隔
#
#   第 1 列 = 基因名；第 1 行 = 细胞名。
#   注意 GSE146771：表头 43,817 字段但数据行 43,818 字段（gene 名 + 43,817 数值），
#   即 **表头没有 corner 字段**，详见下方「对齐发现」。
#
# 设计要点
# =============================================================================
# 1) 为什么不用 R 的 read_tsv_sparse
#    归档 M2a_run.R 的做法是
#        m <- Matrix(t(as.matrix(d[, -(1:n_lead), with = FALSE])), sparse = TRUE)
#    先把整块转成 **dense 矩阵**再稀疏化。GSE132465 有 33,695 genes × 63,689 cells，
#    单块 2000 列的 dense 即 33,695×2000×8B ≈ 540 MB；本机（15.8 GB）实测出现
#    100+ GB 换页而近乎停滞。本脚本改为流式解析，直接按 CSC 落盘。
#
# 2) 流式两遍法（避免 COO→CSC 排序的内存尖峰）
#    Pass 1: 逐块统计每列非零个数 → col_nnz → indptr
#    Pass 2: 逐块把每个基因行的非零值写入预分配的 CSC 位置
#    峰值内存 ≈ 目标矩阵规模（而不是全量 + COO 副本）
#
# 3) 关键正确性发现 —— GSE146771 列对齐
#    归档 read_tpm_space() 用 fread(header=FALSE) 读第一行后取 [1, -1] 作 cell 名，
#    丢掉第 1 个名字，再用 select = c(1L, idx + 1L) 取数值列
#    → 所有细胞与其表达值 **整体错位一列**。
#    本脚本用 metadata 的 filter.nGene 逐列校验，确认正确对齐为 shift = 0
#    （827 个抽查列 mean|err| = 0.000；shift = ±1 时 mean|err| ≈ 293~306）。
#
# 4) 髓系目标细胞的前置筛选
#    归档 myeloid_keep() 优先用注释列（Cell_type / clTopLevel / Global_Cluster）：
#      - GSE132465 / GSE144735 : Cell_type == "Myeloids"    （6,769 / 2,676）
#      - GSE146771              : Global_Cluster == "Myeloid cell"（12,625）
#      - GSE192935              : 注释无这三列 → 走 marker-based 兜底
#    已知目标细胞时只解析目标列，解析量降一个数量级。
#
# 输出
#    <ds>_csc.h5    10x v3 风格 CSC HDF5
#    <ds>_qc.csv    目标细胞的 QC 统计
#
# 用法: python P1_stageA_convert.py <DATADIR> <OUTDIR>
# =============================================================================
import csv
import gzip
import os
import re
import sys
import time

import numpy as np
import pandas as pd
import h5py

DATA = "F:/Project_Design/Colorectal_Gut_Macrophage/OSF_CCF_BiomniRunning_materials/00_experiment/01_data/scrna"
DECOMP = r"D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P1/_rebuild/_decomp"

CHUNK_ROWS = 48          # 每块基因行数
MYELO_PAT = (r"^Myeloid$|macro|mono|myeloid|MP$|MP_|DC|pDC|TAM|mreg|"
             r"CD14|CD16|KC|Neu|prolif")


def log(msg):
    print(f"{time.strftime('%H:%M:%S')} {msg}", flush=True)


def read_anno_myeloid(tsv_gz, col, pattern):
    """读取注释 TSV(.gz)，返回命中髓系正则的 cell 名集合"""
    pat = re.compile(pattern, re.I)
    hits = set()
    with gzip.open(tsv_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            k = r.get("Index") or r.get("CellName")
            if k is None:
                continue
            if pat.search(r.get(col) or ""):
                hits.add(k)
    return hits


def read_header_cells(path, sep, header_has_corner):
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        hdr = fh.readline().rstrip("\n").rstrip("\r")
    raw = hdr.split(sep)
    cells = [c.strip('"') for c in (raw[1:] if header_has_corner else raw)]
    return cells


def read_gene_names(path, sep, header_has_corner):
    """扫描第 1 列取全部基因名"""
    genes = []
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        if header_has_corner:
            fh.readline()               # 表头行的第 1 字段是 corner，不是基因名
        for ln in fh:
            i = ln.find(sep)
            if i <= 0:
                continue
            genes.append(ln[:i].strip().strip('"'))
    return genes


def verify_alignment(md_path, nz_col, cell_col, nz_by_col, cells, shift=0):
    """用注释的 nGene 类字段校验数值列与 cell 名的对应关系"""
    md = {}
    with gzip.open(md_path, "rt", encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            md[r["CellName"]] = r.get(nz_col)
    errs = []
    for j in range(0, len(cells), 53):
        k = j + shift
        if 0 <= k < len(cells) and cells[k] in md and md[cells[k]] not in (None, ""):
            errs.append(abs(int(nz_by_col[j]) - int(md[cells[k]])))
    if not errs:
        return None
    return float(np.mean(errs)), float(np.median(errs)), len(errs)


def convert(src, out_h5, sep, header_has_corner, target_cells=None,
            mt_prefix="MT-", anno=None, qc_out=None):
    cells_all = read_header_cells(src, sep, header_has_corner)
    n_cells_all = len(cells_all)
    log(f"  表头 cell 名 {n_cells_all:,}（corner={'有' if header_has_corner else '无'}）")

    # 目标列
    if target_cells is not None:
        keep_pos = [j for j, c in enumerate(cells_all) if c in target_cells]
    else:
        keep_pos = list(range(n_cells_all))
    if not keep_pos:
        raise ValueError("无目标列")
    log(f"  解析列 {len(keep_pos):,} / {n_cells_all:,}")

    genes = read_gene_names(src, sep, header_has_corner)
    n_genes = len(genes)
    log(f"  基因 {n_genes:,}（重复 {n_genes - len(set(genes))}）")

    # pandas 读取参数：数据行的第 0 字段是基因名，故列位置整体 +1。
    # 第 0 列必须按字符串读（基因名如 'RP11-34P13.3' 不是数值），
    # 其余列按 float64 读。
    usecols = [0] + [p + 1 for p in keep_pos]
    col_dtypes = {0: str}
    for p in keep_pos:
        col_dtypes[p + 1] = np.float64
    read_args = dict(sep=sep, header=None, skiprows=1, engine="c",
                     quotechar='"', chunksize=CHUNK_ROWS)

    # ---- Pass 1: 每列非零数 + 基因行计数 ----
    col_nnz = np.zeros(len(keep_pos), dtype=np.int64)
    mt_rows = [i for i, g in enumerate(genes) if g.upper().startswith(mt_prefix)]
    mt_sum = np.zeros(len(keep_pos), dtype=np.float64)
    tot_sum = np.zeros(len(keep_pos), dtype=np.float64)
    mt_set = set(mt_rows)
    nrows_seen = 0
    for chunk in pd.read_csv(src, usecols=usecols, dtype=col_dtypes, **read_args):
        v = chunk.iloc[:, 1:].to_numpy(dtype=np.float64, copy=False)
        col_nnz += (v != 0).sum(axis=0)
        tot_sum += v.sum(axis=0)
        # MT- 行求和：块内行号 → 全局行号
        local_mt = [r - nrows_seen for r in mt_rows if nrows_seen <= r < nrows_seen + v.shape[0]]
        if local_mt:
            mt_sum += v[local_mt, :].sum(axis=0)
        nrows_seen += v.shape[0]
    log(f"  Pass1 完成：{nrows_seen:,} 行 × {len(keep_pos):,} 列，nnz={int(col_nnz.sum()):,}")

    # ---- 对齐校验 ----
    if anno:
        res = verify_alignment(anno["md_path"], anno["nz_col"], anno["cell_col"],
                               col_nnz, cells_all, shift=anno.get("shift", 0))
        if res:
            mean_e, med_e, n = res
            log(f"  [对齐校验 shift={anno.get('shift',0)}] n={n} mean|err|={mean_e:.3f} median={med_e:.1f}")
            if mean_e > 1e-6:
                raise ValueError(f"对齐校验失败 mean|err|={mean_e}")

    # ---- 每细胞 QC（与归档阈值一致：nFeature 200-6000, percent.mt < 20）----
    pct_mt = np.where(tot_sum > 0, mt_sum / np.maximum(tot_sum, 1e-12) * 100, 0.0)
    qc_pass = (col_nnz > 200) & (col_nnz < 6000) & (pct_mt < 20)
    log(f"  QC 通过 {int(qc_pass.sum()):,}/{len(qc_pass):,}")

    # ---- 预分配 CSC（仅保留 QC 通过的目标细胞）----
    keep_qc = [keep_pos[i] for i in range(len(keep_pos)) if qc_pass[i]]
    if not keep_qc:
        raise ValueError("无细胞通过 QC")
    qmap = {p: i for i, p in enumerate(keep_qc)}
    sub_nnz = np.array([col_nnz[p - 0] for p in keep_qc], dtype=np.int64)
    # col_nnz 是「解析列」局部索引，keep_qc 是全局列号，需重新映射
    local_of_global = {p: i for i, p in enumerate(keep_pos)}
    sub_nnz = np.array([col_nnz[local_of_global[p]] for p in keep_qc], dtype=np.int64)

    indptr = np.zeros(len(keep_qc) + 1, dtype=np.int64)
    indptr[1:] = np.cumsum(sub_nnz)
    nnz = int(indptr[-1])
    data = np.empty(nnz, dtype=np.float64)
    indices = np.empty(nnz, dtype=np.int32)
    fill = np.zeros(len(keep_qc), dtype=np.int64)
    log(f"  预分配 CSC nnz={nnz:,}（{data.nbytes/1e6:.0f}MB + {indices.nbytes/1e6:.0f}MB）")

    # ---- Pass 2: 写入（仅写 QC 通过的目标列）----
    # 向量化：每块用 scipy 提取 COO 三元组，再按「列内已填充计数」定位到
    # CSC 的最终位置。避免了逐行 Python 循环（33,695 行 × 18,008 列会超时）。
    from scipy.sparse import coo_matrix

    row = 0
    for chunk in pd.read_csv(src, usecols=usecols, dtype=col_dtypes, **read_args):
        v = chunk.iloc[:, 1:].to_numpy(dtype=np.float64, copy=False)
        nrow_blk, ncol_blk = v.shape
        coo = coo_matrix(v)
        cr, cc, cv = coo.row, coo.col, coo.data
        # coo 的 col 是「解析列」局部索引 → 映射到全局列 → 再映射到保留列下标
        glob = np.asarray(keep_pos, dtype=np.int64)[cc]
        # 保留列在 keep_qc 中的下标（全局列 → 局部保留下标）
        local = np.searchsorted(np.asarray(keep_qc, dtype=np.int64), glob)
        assert np.all(np.asarray(keep_qc, dtype=np.int64)[local] == glob)
        tgt = indptr[local] + fill[local]
        data[tgt] = cv
        indices[tgt] = cr + row
        np.add.at(fill, local, 1)
        row += nrow_blk
        log(f"    [p2] 基因 {row:,}/{n_genes:,}  已填 {int(fill.sum()):,}/{nnz:,}")
    assert row == n_genes, (row, n_genes)
    assert int(fill.sum()) == nnz, (int(fill.sum()), nnz)

    out_cells = [cells_all[p] for p in keep_qc]
    with h5py.File(out_h5, "w") as h:
        g = h.create_group("matrix")
        g.create_dataset("data", data=data)
        g.create_dataset("indices", data=indices)
        g.create_dataset("indptr", data=indptr)
        g.create_dataset("shape", data=np.array([n_genes, len(keep_qc)], dtype=np.int32))
        g.create_dataset("barcodes", data=np.array(out_cells, dtype=h5py.string_dtype()))
        feat = g.create_group("features")
        feat.create_dataset("name", data=np.array(genes, dtype=h5py.string_dtype()))
    log(f"  写出 {out_h5} ({os.path.getsize(out_h5)/1e6:.1f} MB) "
        f"{n_genes:,} genes × {len(keep_qc):,} cells")

    if qc_out:
        with open(qc_out, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["cell", "nFeature_RNA", "total_counts", "percent_mt", "qc_pass"])
            for i, p in enumerate(keep_pos):
                w.writerow([cells_all[p], int(col_nnz[i]), float(tot_sum[i]),
                            float(pct_mt[i]), int(qc_pass[i])])
    return dict(n_genes=n_genes, n_cells=len(keep_qc), nnz=nnz, cells=out_cells)


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(1)
    outdir = sys.argv[2]
    os.makedirs(outdir, exist_ok=True)

    # GSE132465 / GSE144735：注释列 Cell_type == "Myeloids"
    for ds, fn, annofn in [
        ("GSE132465", "GSE132465_raw_UMI.txt", "GSE132465_cell_annotation.txt.gz"),
        ("GSE144735", "GSE144735_raw_UMI.txt", "GSE144735_annotation.txt.gz"),
    ]:
        dst = os.path.join(outdir, f"{ds}_csc.h5")
        if os.path.exists(dst):
            log(f"[skip] {ds}")
            continue
        log(f"== {ds} ==")
        hits = read_anno_myeloid(os.path.join(DATA, annofn), "Cell_type", MYELO_PAT)
        log(f"  注释髓系命中 {len(hits):,}")
        convert(os.path.join(DECOMP, fn), dst, "\t", True,
                target_cells=hits, qc_out=os.path.join(outdir, f"{ds}_qc.csv"))

    # GSE146771：注释列 Global_Cluster == "Myeloid cell"；表头无 corner
    ds = "GSE146771"
    dst = os.path.join(outdir, f"{ds}_csc.h5")
    if not os.path.exists(dst):
        log(f"== {ds} ==")
        hits = read_anno_myeloid(os.path.join(DATA, "GSE146771_10x_Metadata.txt.gz"),
                                 "Global_Cluster", MYELO_PAT)
        log(f"  注释髓系命中 {len(hits):,}")
        convert(os.path.join(DECOMP, "GSE146771_10x_TPM.txt"), dst, " ", False,
                target_cells=hits,
                anno=dict(md_path=os.path.join(DATA, "GSE146771_10x_Metadata.txt.gz"),
                          nz_col="filter.nGene", cell_col="CellName", shift=0),
                qc_out=os.path.join(outdir, f"{ds}_qc.csv"))

    # GSE192935：注释无髓系列 → marker 兜底，保留全部列
    ds = "GSE192935"
    dst = os.path.join(outdir, f"{ds}_csc.h5")
    if not os.path.exists(dst):
        log(f"== {ds} ==")
        convert(os.path.join(DECOMP, "GSE192935_RawCounts_HumanSC.csv"), dst, ";", True,
                target_cells=None, qc_out=os.path.join(outdir, f"{ds}_qc.csv"))


if __name__ == "__main__":
    main()
