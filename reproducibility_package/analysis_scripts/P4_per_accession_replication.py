# -*- coding: utf-8 -*-
"""评论 4（修正版）：按归档口径 n_pos（系数为正的 strata 数）重算，
并给出对应的**独立 accession 数**（ThomasAM_2019_a/_b 归并为同一 accession）。

对照归档 species_meta_fixed_effect.csv 的 n_pos 列做一致性校验。
"""
import csv
import io
import os

BASE = ("F:/Project_Design/Colorectal_Gut_Macrophage/OSF_CCF_BiomniRunning_materials/"
        "00_experiment/03_outputs/M1_microbiome")
PER = os.path.join(BASE, "per_cohort_species_results.csv")
META = os.path.join(BASE, "species_meta_fixed_effect.csv")
OUT = "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/output/P4_per_accession_replication.csv"

STRATUM_TO_ACC = {
    "FengQ_2015": "FengQ_2015",
    "HanniganGD_2017": "HanniganGD_2017",
    "ThomasAM_2019_a": "ThomasAM_2019",
    "ThomasAM_2019_b": "ThomasAM_2019",
    "VogtmannE_2016": "VogtmannE_2016",
    "WirbelJ_2018": "WirbelJ_2018",
    "YachidaS_2019": "YachidaS_2019",
    "YuJ_2015": "YuJ_2015",
    "ZellerG_2014": "ZellerG_2014",
}

# 归档 meta 表
meta = {}
with io.open(META, "r", encoding="utf-8", errors="replace") as f:
    for rec in csv.DictReader(f):
        meta[rec["feature"]] = rec

# 逐 cohort 结果
per = {}
with io.open(PER, "r", encoding="utf-8", errors="replace") as f:
    for rec in csv.DictReader(f):
        per.setdefault(rec["feature"], {})[rec["cohort"]] = (float(rec["coef"]), float(rec["qval"]))

# 文稿头条 CRC 富集物种（P069）—— 用归档 meta 表中 CRC 富集且 q 最小者定位
# 已知头条：Parvimonas micra, Gemella morbillorum, F. nucleatum subsp. animalis,
#           Peptostreptococcus stomatis, Clostridium symbiosum
TARGETS = ["Parvimonas micra", "Gemella morbillorum", "Clostridium symbiosum",
           "Peptostreptococcus stomatis", "Fusobacterium nucleatum"]

def find_feature(target):
    hits = [f for f in per if f.split(" [")[0].lower().startswith(target.lower())]
    return hits[0] if hits else None

rows = []
for tgt in TARGETS:
    feat = find_feature(tgt)
    if feat is None:
        rows.append(dict(species=tgt, feature="", arch_n_pos="", local_n_pos="",
                         match="NO MATCH", n_acc_positive="", accs=""))
        continue
    co = per.get(feat, {})
    pos = sorted([c for c in co if co[c][0] > 0])
    neg = sorted([c for c in co if co[c][0] < 0])
    arch_npos = meta.get(feat, {}).get("n_pos", "")
    accs = sorted(set(STRATUM_TO_ACC[c] for c in pos))
    # 去重后的独立 accession 数（每个 accession 只计一次）
    n_acc = len(accs)
    rows.append(dict(species=feat.split(" [")[0], feature=feat,
                     arch_n_pos=arch_npos, local_n_pos=len(pos),
                     match="OK" if str(arch_npos) == str(len(pos)) else "MISMATCH",
                     n_acc_positive=n_acc, accs=";".join(accs),
                     n_strata_negative=len(neg)))

with io.open(OUT, "w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()) + ["n_strata_negative"])
    w.writeheader()
    for r in rows:
        w.writerow(r)

print("%-46s %8s %8s %6s  %s" % ("species", "arch_n+", "local_n+", "n_acc", "accessions"))
for r in rows:
    print("%-46s %8s %8s %6s  %s [%s]" % (r["species"][:46], r["arch_n_pos"],
                                           r["local_n_pos"], r["n_acc_positive"],
                                           r["accs"][:70], r["match"]))
print("\nwrote", OUT)
