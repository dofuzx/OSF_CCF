#!/usr/bin/env python
"""统计 GSE178341 doublet 分片的完成度：parts / stats / 日志 三方对照。

输出：
  - 每个分片应有、已有 part、已有 stats 行、已在日志出现的 batchID 差异
  - 缺失清单（需要补跑的批次）
"""
import os
import re
import csv
import glob

REB = "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P1/_rebuild"
BD = f"{REB}/GSE178341_batches"
PART = f"{REB}/parts_gse178341"
NS = 4

batches = sorted(os.path.basename(p)[:-3] for p in glob.glob(f"{BD}/*.h5"))
print(f"batch 总数: {len(batches)}")

parts = {os.path.basename(p)[:-4] for p in glob.glob(f"{PART}/*.rds")}
stats = {}
for f in sorted(glob.glob(f"{PART}/_stats_*.csv")):
    sh = int(re.search(r"_stats_(\d+)", f).group(1))
    with open(f, encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            stats.setdefault(sh, set()).add(row["batchID"])

loglines = {}
for f in sorted(glob.glob(f"{REB}/gse178341_dbl_s*.log")):
    sh = int(re.search(r"_s(\d)\.log", f).group(1))
    got = set()
    with open(f, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            m = re.match(r"\s*(\S+)\s+pre=\s*(\d+)\s+qc=\s*(\d+)\s+sing=\s*(\d+)\s+my=\s*(\d+)", line)
            if m:
                got.add(m.group(1))
    loglines[sh] = got

all_missing = []
for sh in range(NS):
    mine = [b for i, b in enumerate(batches) if i % NS == sh]
    st = stats.get(sh, set())
    lg = loglines.get(sh, set())
    p_in = [b for b in mine if b in parts]
    s_in = [b for b in mine if b in st]
    l_in = [b for b in mine if b in lg]
    union = set(p_in) | st | lg
    miss = [b for b in mine if b not in union]
    all_missing += [(sh, b) for b in miss]
    print(f"shard{sh}: 应={len(mine)}  有part={len(p_in)}  有stats={len(s_in)}  "
          f"在日志={len(l_in)}  三者并集={len(union)}  完全缺失={len(miss)}")
    if miss:
        print(f"    缺失: {miss[:8]}{' ...' if len(miss) > 8 else ''}")

# 有 part 但无 stats 行 -> 这些批次的 n_singlet 需要重算
need = [(sh, b) for sh in range(NS)
        for b in batches[sh::NS] if b in parts and b not in stats.get(sh, set())]
print(f"\n有 part 但缺 stats 行（需补 stats）: {len(need)}")
for sh in range(NS):
    sub = [b for s, b in need if s == sh]
    if sub:
        print(f"  shard{sh}: {len(sub)} 个 -> {sub[:6]}{' ...' if len(sub) > 6 else ''}")
print(f"\n完全缺失需补跑: {len(all_missing)}")
