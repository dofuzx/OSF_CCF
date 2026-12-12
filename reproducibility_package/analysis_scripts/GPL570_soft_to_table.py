#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
GPL570_soft_to_table.py —— 把 GEO 的 GPL570 平台表（SOFT 格式）转成两列 TSV

输出: GPL570_platform_table.tsv   列 = ID, Gene Symbol

为什么需要它
  M3b_run.R 用的是 getGEO("GPL570") -> Table(gpl)$`Gene Symbol`，
  归档锚点（M3b_run.log）为 23520 unique symbols / C2 命中 1247 of 1708。
  GEO 的另一个可下载文件 GPL570.annot.gz 是 2016 快照、列名为 "Gene symbol"（小写 s），
  折叠后只有 22189 symbols，与锚点不同源，不能替代。

用法
  python GPL570_soft_to_table.py <输入SOFT文件> [输出目录]

输入（浏览器另存为即可）
  https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?targ=self&acc=GPL570&form=text&view=data
"""

import io
import os
import sys

EXPECT_ROWS = 54675
ANCHOR_SYMBOLS = 23520


def parse_soft(path):
    """流式解析 SOFT 平台表，返回 (ids, symbols) 两个列表。"""
    opener = io.open
    mode = "rt"
    if path.lower().endswith(".gz"):
        import gzip
        opener = gzip.open
        mode = "rt"

    ids, symbols = [], []
    header = None
    sym_idx = None
    in_table = False
    n_rows = 0

    with opener(path, mode, encoding="utf-8", errors="replace", newline="") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if not in_table:
                if line.startswith("!platform_table_begin"):
                    in_table = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if header is None:
                header = line.split("\t")
                if "Gene Symbol" not in header:
                    sys.stderr.write(
                        "表头缺少 'Gene Symbol' 列。实际列名:\n  "
                        + " | ".join(header) + "\n")
                    sys.exit(1)
                sym_idx = header.index("Gene Symbol")
                continue
            f = line.split("\t")
            if len(f) < len(header):
                continue          # 短行：跳过（与原 R 脚本一致）
            ids.append(f[0])
            symbols.append(f[sym_idx])
            n_rows += 1
            if n_rows % 20000 == 0:
                sys.stdout.write("  parsed %d rows\n" % n_rows)
                sys.stdout.flush()

    return ids, symbols


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(1)

    infile = sys.argv[1]
    outdir = sys.argv[2] if len(sys.argv) >= 3 else "."

    if not os.path.exists(infile):
        print("找不到输入文件:", infile)
        sys.exit(1)

    print("读取: %s (%.1f MB)" % (infile, os.path.getsize(infile) / 1e6))

    ids, symbols = parse_soft(infile)
    print("解析到数据行: %d" % len(ids))

    if len(ids) < 50000:
        print("!! 警告：仅解析到 %d 行（完整平台表应为 %d 行）" % (len(ids), EXPECT_ROWS))
        print("   输入文件可能未下载完整，请重新下载后重试。")

    # 去重：同一探针 ID 只保留第一条
    seen = set()
    keep = []
    for i, pid in enumerate(ids):
        if pid in seen:
            continue
        seen.add(pid)
        keep.append(i)
    print("去重后探针数: %d" % len(keep))

    outfile = os.path.join(outdir, "GPL570_platform_table.tsv")
    with io.open(outfile, "w", encoding="utf-8", newline="") as fo:
        fo.write("ID\tGene Symbol\n")
        for i in keep:
            fo.write("%s\t%s\n" % (ids[i], symbols[i]))
    print("已写出: %s (%.1f MB)" % (outfile, os.path.getsize(outfile) / 1e6))

    # ---- 自检：与 M3b_run.log 锚点比对 ----
    print("\n== 自检：探针->symbol 折叠 ==")
    syms = [symbols[i] for i in keep]
    valid = [s for s in syms if s and s != ""]
    n_unique = len(set(valid))
    print("  有 symbol 的探针: %d / %d" % (len(valid), len(keep)))
    print("  折叠后唯一 symbol: %d   (M3b 锚点 %d)" % (n_unique, ANCHOR_SYMBOLS))
    if n_unique == ANCHOR_SYMBOLS:
        print("  => 与 M3b_run.R 锚点完全一致，注释同源。")
    else:
        print("  => 与锚点不一致，请核对输入文件是否为完整的 view=data 平台表。")
        sys.exit(2)


if __name__ == "__main__":
    main()
