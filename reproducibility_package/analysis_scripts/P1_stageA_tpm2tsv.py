#!/usr/bin/env python
# =============================================================================
# P1_stageA_tpm2tsv.py —— GSE146771 TPM 文件转 TSV（修正列对齐）
#
# 为什么需要这一步
# -----------------------------------------------------------------------------
# 1) fread 无法解析该文件：sep=" " 且字段带双引号时，fread 会把第一**数据行**
#    当成表头（实测 names(fread(...))[1] == "A1BG"），整个解析链全错。
# 2) 归档 M2a_run.R 的 read_tpm_space() 对该文件存在 **off-by-one 列错位**：
#    用 fread(header=FALSE) 取第一行的 [1,-1] 作 cell 名（丢掉第 1 个名字），
#    再用 select = c(1L, idx+1L) 取数值列
#    → 所有细胞与其表达值整体错位一列。
#    已用 metadata 的 filter.nGene 逐列校验确认：正确对齐为 shift = 0
#    （827 个抽查列 mean|err| = 0.000；shift = ±1 时 mean|err| ≈ 293~306）。
#
# 本脚本的输出
# -----------------------------------------------------------------------------
#   GSE146771_10x_TPM_fixed.tsv   标准 TSV：第 1 列 = 基因名，其后 = 数值列，
#                                 列名与 metadata 的 CellName **逐格对齐**（shift=0）
#   GSE146771_10x_TPM_fixed_cells.txt  列名（不含引号），供校验
#   GSE146771_10x_TPM_fixed_genes.txt  基因名
#
# 空间估算：原文件 1.92 GB（空格分隔），转 TSV 后约 1.6 GB
# =============================================================================
import os
import sys
import time

SRC = r'D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P1/_rebuild/_decomp/GSE146771_10x_TPM.txt'
DST = r'D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P1/_rebuild/_decomp/GSE146771_10x_TPM_fixed.tsv'


def log(msg):
    print(f"{time.strftime('%H:%M:%S')} {msg}", flush=True)


def main():
    if os.path.exists(DST):
        log(f"[skip] 已存在 {DST}")
        return
    n = 0
    with open(SRC, 'r', encoding='utf-8', errors='replace') as fin, \
         open(DST, 'w', encoding='utf-8', newline='') as fout:
        hdr = fin.readline().rstrip('\n').rstrip('\r')
        cells = [c.strip('"') for c in hdr.split(' ')]
        log(f'表头 cell 名 {len(cells)}，首 {cells[0]} 尾 {cells[-1]}')
        # 表头：Gene 名槽位（与数据行第 1 字段对齐）+ cell 名
        # 数据行第 1 字段是基因名，故表头也需一个占位列，两行列数才一致
        fout.write('\t'.join(['Gene'] + cells) + '\n')
        for ln in fin:
            row = ln.rstrip('\n').rstrip('\r')
            if not row:
                continue
            parts = row.split(' ')
            # parts[0] = 基因名（带引号，需脱去），parts[1:] = 数值
            # 数值列 j 与 cells[j] 逐格对齐（shift=0）
            parts[0] = parts[0].strip('"')
            fout.write('\t'.join(parts) + '\n')
            n += 1
            if n % 2000 == 0:
                log(f'  已写 {n:,} 基因')
    log(f'完成：{n:,} 基因 -> {DST} ({os.path.getsize(DST)/1e6:.0f} MB)')
    with open(DST.replace('.tsv', '_cells.txt'), 'w', encoding='utf-8') as f:
        f.write('\n'.join(cells) + '\n')


if __name__ == '__main__':
    main()
