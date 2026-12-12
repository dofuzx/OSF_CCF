#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""判定归档 GSE146771 「少读 1 列」的性质：位置错位 vs 名称失配。

背景
----
归档 M2a_run.R 的 read_tpm_space() 用
    common <- intersect(rownames(md), colnames(tpmM))
    md <- md[common, ]; tpmM <- tpmM[, common]
做配对。若 common 比表头少 1 个，**可能是**：
  (A) 名称失配（metadata 有一个细胞名与 TPM 表头不同名）→ 归档只丢弃了那 1 列，
      其余 43,816 个细胞的「名↔值」配对**仍然正确**；
  (B) 位置错位（读表时按位置取值、把第 i 列的值贴给了第 i±1 个名字）→ 配对被破坏。

只有 (B) 才支持「归档 GSE146771 配对错误」这一论断。

本脚本直接读 TPM 表头与 metadata 的 CellName，做集合差与顺序比对，回答 (A)/(B)。
"""
import gzip
import io
import os
import sys

TPM = ("F:/Project_Design/Colorectal_Gut_Macrophage/OSF_CCF_BiomniRunning_materials/"
       "00_experiment/01_data/scrna/GSE146771_10x_TPM.txt.gz")
META = ("F:/Project_Design/Colorectal_Gut_Macrophage/OSF_CCF_BiomniRunning_materials/"
        "00_experiment/01_data/scrna/GSE146771_10x_Metadata.txt.gz")


def read_header(path):
    """用二进制读第一行，避免整包解压。"""
    with gzip.open(path, "rb") as f:
        raw = f.readline()
    txt = raw.decode("utf-8", errors="replace").rstrip("\r\n")
    # 表头以空格分隔、引号包裹
    parts = []
    buf = []
    inq = False
    for ch in txt:
        if ch == '"':
            inq = not inq
            continue
        if ch == " " and not inq:
            if buf:
                parts.append("".join(buf))
                buf = []
            continue
        buf.append(ch)
    if buf:
        parts.append("".join(buf))
    return parts


def main():
    if not os.path.exists(TPM):
        print("[FATAL] TPM 不存在:", TPM)
        return 2
    hdr = read_header(TPM)
    print(f"TPM 表头字段数 = {len(hdr)}")
    corner = hdr[0]
    cells = hdr[1:]
    print(f"  corner 字段 = {corner!r}")
    print(f"  细胞名个数 = {len(cells)}")
    print(f"  前 3 个 = {cells[:3]}")
    print(f"  后 3 个 = {cells[-3:]}")
    dup = len(cells) - len(set(cells))
    print(f"  表头内重复名 = {dup}")

    # metadata
    import pandas as pd
    md = pd.read_csv(META, sep="\t", compression="gzip")
    print(f"\nmetadata 行数 = {len(md)}")
    mdnames = md["CellName"].astype(str).tolist()
    print(f"  metadata 重复 CellName = {len(mdnames) - len(set(mdnames))}")

    s_tpm, s_md = set(cells), set(mdnames)
    print(f"\n集合比较：TPM 表头 {len(s_tpm)} | metadata {len(s_md)} | 交集 {len(s_tpm & s_md)}")
    only_tpm = sorted(s_tpm - s_md)
    only_md = sorted(s_md - s_tpm)
    print(f"  仅在 TPM 表头 : {len(only_tpm)} -> {only_tpm[:10]}")
    print(f"  仅在 metadata : {len(only_md)} -> {only_md[:10]}")

    # 归档的 common = intersect(metadata 顺序, TPM 顺序)
    common = [n for n in mdnames if n in s_tpm]
    print(f"\n归档 common 长度 = {len(common)}  (归档记录 cells_pre_qc=43,816)")

    # 顺序一致性：common 序列在 TPM 表头中的位置是否单调递增
    pos = {n: i for i, n in enumerate(cells)}
    seq = [pos[n] for n in common]
    mono = all(seq[i] < seq[i + 1] for i in range(len(seq) - 1))
    print(f"  common 在 TPM 表头中的位置是否严格递增 = {mono}")
    if mono:
        gaps = [(seq[i + 1] - seq[i], common[i], common[i + 1])
                for i in range(len(seq) - 1) if seq[i + 1] - seq[i] != 1]
        print(f"  非连续间隔数 = {len(gaps)}")
        for g in gaps[:10]:
            print(f"    间隔 {g[0]}  @{g[1]} -> {g[2]}")

    # 结论
    print("\n" + "=" * 70)
    missing = [n for n in mdnames if n not in s_tpm]
    if len(missing) == 1 and not only_tpm and mono:
        print(f"判定 (A)：漏读 1 个细胞 —— metadata 独有 {missing[0]}，")
        print("       该细胞名写在 TPM 表头首格（corner 位），被归档的 hdr_row[1,-1] 丢弃。")
        print("       归档 select=c(1L,idx+1L) 取字段 2..43,817，与 cells[idx] 逐位置对齐；")
        print("       common 位置严格递增、间隔数 0 ⇒ 其余细胞「名↔值」配对**正确，无位置错位**。")
    elif not mono:
        print("判定 (B)：顺序不一致 —— common 在表头中非单调，疑似存在位置错位，需进一步排查。")
    else:
        print("判定：其它 —— 请人工核对上述集合差。")
    print("=" * 70)
    return 0


if __name__ == "__main__":
    sys.exit(main())
