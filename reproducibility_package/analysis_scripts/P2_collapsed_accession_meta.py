# -*- coding: utf-8 -*-
"""#2 修正主分析：ThomasAM_2019_a/_b 合并为一个 accession（8 个分析单位），
保留归档 9-stratum 结果为标注的敏感性分析。

方法学基础（已验证）：逆方差加权固定效应 meta + BH 复现归档输出
  max |Δβ| = 6.7e-15，max |Δp| = 5.8e-15，BH q 与 P6 fe_q 一致。
因此同一实现用于"一个 accession 一个估计"的修正主模型是可比的。

合并定义：同一 accession 的两个子样本估计按逆方差合并
  w = 1/se²，β_acc = Σwβ/Σw，se_acc = √(1/Σw)，p 由 z 得出；
  再对 8 个 accession 估计做固定效应 meta。
输入（归档，只读）：
  00_experiment/03_outputs/M1_microbiome/per_cohort_species_results.csv
  00_experiment/03_outputs/M1_microbiome/species_meta_fixed_effect.csv
校验（本地 P6）：
  D:/AIwork/OSF/mSystems/P6/P6_random_effects_vs_fixed_main497set.csv
输出：
  D:/AIwork/OSF/mSystems/output/P2_collapsed_accession_meta.csv
  D:/AIwork/OSF/mSystems/output/P2_headline_comparison.csv
  D:/AIwork/OSF/mSystems/output/P2_accession_weight_shares.csv
"""
import csv
import io
import math
import os

ARCH = ("F:/Project_Design/Colorectal_Gut_Macrophage/OSF_CCF_BiomniRunning_materials/"
        "00_experiment/03_outputs/M1_microbiome")
P6 = r"D:\AIwork\OSF\mSystems\P6\P6_random_effects_vs_fixed_main497set.csv"
OUT = r"D:\AIwork\OSF\mSystems\output\P2_collapsed_accession_meta.csv"
OUT2 = r"D:\AIwork\OSF\mSystems\output\P2_headline_comparison.csv"
OUT3 = r"D:\AIwork\OSF\mSystems\output\P2_accession_weight_shares.csv"

norm_sf = lambda z: 0.5 * math.erfc(abs(z) / math.sqrt(2.0))


def fe_combine(coefs, ses):
    ok = [i for i in range(len(coefs)) if ses[i] > 0 and math.isfinite(coefs[i])]
    if not ok:
        return None, None, None, 0.0
    w = [1.0 / (ses[i] ** 2) for i in ok]
    sw = sum(w)
    b = sum(wi * coefs[i] for wi, i in zip(w, ok)) / sw
    se = math.sqrt(1.0 / sw)
    return b, se, 2.0 * norm_sf(abs(b / se)), sw


def bh(pairs):
    vals = [(k, p) for k, p in pairs if p is not None and math.isfinite(p)]
    out = {}
    if not vals:
        return out
    vals.sort(key=lambda x: x[1])
    n = len(vals)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        k, p = vals[i]
        prev = min(prev, p * n / (i + 1))
        out[k] = min(1.0, prev)
    return out


per = {}
with io.open(ARCH + "/per_cohort_species_results.csv", "r", encoding="utf-8", errors="replace") as f:
    for r in csv.DictReader(f):
        per.setdefault(r["feature"], {})[r["cohort"]] = (float(r["coef"]), float(r["stderr"]))

arch_meta = {}
with io.open(ARCH + "/species_meta_fixed_effect.csv", "r", encoding="utf-8", errors="replace") as f:
    for r in csv.DictReader(f):
        arch_meta[r["feature"]] = r

p6 = {}
with io.open(P6, "r", encoding="utf-8", errors="replace") as f:
    for r in csv.DictReader(f):
        p6[r["feature"]] = r

STRATA = ["FengQ_2015", "HanniganGD_2017", "ThomasAM_2019_a", "ThomasAM_2019_b",
          "VogtmannE_2016", "WirbelJ_2018", "YachidaS_2019", "YuJ_2015", "ZellerG_2014"]
ACC_OF = {s: ("ThomasAM_2019" if s.startswith("ThomasAM_2019") else s) for s in STRATA}

rows = []
for feat, am in arch_meta.items():
    d = per.get(feat, {})
    strata = [s for s in STRATA if s in d]
    if not strata:
        continue
    # ---- 敏感性：9-stratum（可用的）FE meta，与归档逐位对照
    sb, sse, sp, sw9 = fe_combine([d[s][0] for s in strata], [d[s][1] for s in strata])
    n_pos_s = sum(1 for s in strata if d[s][0] > 0)
    n_neg_s = sum(1 for s in strata if d[s][0] < 0)
    # ---- 主分析：按 accession 合并后做 8 单位 FE meta
    acc_est = {}
    for s in strata:
        acc_est.setdefault(ACC_OF[s], []).append((d[s][0], d[s][1]))
    acc_b, acc_se = {}, {}
    for acc, lst in acc_est.items():
        b, se, _, _ = fe_combine([x[0] for x in lst], [x[1] for x in lst])
        acc_b[acc], acc_se[acc] = b, se
    accs = sorted(acc_b)
    pb, pse, pp, sw8 = fe_combine([acc_b[a] for a in accs], [acc_se[a] for a in accs])
    n_pos_acc = sum(1 for a in accs if acc_b[a] > 0)
    n_neg_acc = sum(1 for a in accs if acc_b[a] < 0)
    n_conc_acc = sum(1 for a in accs if acc_b[a] * pb > 0)
    rows.append(dict(feature=feat, k_strata=len(strata), k_accessions=len(accs),
                     primary8_coef=pb, primary8_se=pse, primary8_p=pp,
                     primary8_n_pos_acc=n_pos_acc, primary8_n_neg_acc=n_neg_acc,
                     primary8_n_concordant_acc=n_conc_acc,
                     sens9_coef=sb, sens9_se=sse, sens9_p=sp,
                     sens9_n_pos_strata=n_pos_s, sens9_n_neg_strata=n_neg_s,
                     arch_coef=float(am["fe_coef"]), arch_p=float(am["fe_p"]),
                     arch_n_pos=int(am["n_pos"]), arch_k=int(am["k"]),
                     p6_fe_q=float(p6[feat]["fe_q"]) if feat in p6 else None))

q8 = bh([(r["feature"], r["primary8_p"]) for r in rows])
q9 = bh([(r["feature"], r["sens9_p"]) for r in rows])
for r in rows:
    r["primary8_q"] = q8.get(r["feature"])
    r["sens9_q"] = q9.get(r["feature"])


def md(a, b):
    v = [abs(x - y) for x, y in zip(a, b) if x is not None and y is not None]
    return max(v) if v else float("nan")


print("=== 校验 1：敏感性（9-stratum）逐位复现归档 ===")
print("  特征数 %d | max |Δβ| = %.3e | max |Δp| = %.3e | max |Δn_pos| = %s"
      % (len(rows), md([r["sens9_coef"] for r in rows], [r["arch_coef"] for r in rows]),
         md([r["sens9_p"] for r in rows], [r["arch_p"] for r in rows]),
         md([float(r["sens9_n_pos_strata"]) for r in rows], [float(r["arch_n_pos"]) for r in rows])))
pq = [r for r in rows if r["p6_fe_q"] is not None]
print("=== 校验 2：BH q 对照 P6 fe_q ===")
print("  特征数 %d | max |Δq| = %.3e" % (len(pq), md([r["sens9_q"] for r in pq], [r["p6_fe_q"] for r in pq])))

sig8 = [r for r in rows if r["primary8_q"] is not None and r["primary8_q"] < 0.05]
sig9 = [r for r in rows if r["sens9_q"] is not None and r["sens9_q"] < 0.05]
print()
print("=== 显著性（BH q<0.05，族 = %d 个特征）===" % len(rows))
print("  主分析（8 accession）：%d 显著，其中 CRC 富集 %d"
      % (len(sig8), sum(1 for r in sig8 if r["primary8_coef"] > 0)))
print("  敏感性（9 stratum）：  %d 显著，其中 CRC 富集 %d"
      % (len(sig9), sum(1 for r in sig9 if r["sens9_coef"] > 0)))
lost = [r for r in sig9 if r["primary8_q"] is None or r["primary8_q"] >= 0.05]
gained = [r for r in sig8 if r["sens9_q"] is None or r["sens9_q"] >= 0.05]
print("  修正后失去显著性 %d 个；新增显著 %d 个" % (len(lost), len(gained)))

with io.open(OUT, "w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["feature", "k_strata", "k_accessions", "primary8_coef",
                                      "primary8_se", "primary8_p", "primary8_q",
                                      "primary8_n_pos_acc", "primary8_n_neg_acc",
                                      "primary8_n_concordant_acc", "sens9_coef", "sens9_se",
                                      "sens9_p", "sens9_q", "sens9_n_pos_strata",
                                      "sens9_n_neg_strata", "arch_coef", "arch_p", "arch_n_pos",
                                      "arch_k", "p6_fe_q"])
    w.writeheader()
    for r in sorted(rows, key=lambda x: x["feature"]):
        w.writerow({k: (("%.6g" % v) if isinstance(v, float) else v) for k, v in r.items()})

HEADLINE = ["Parvimonas micra", "Gemella morbillorum", "Fusobacterium nucleatum",
            "Peptostreptococcus stomatis", "Clostridium symbiosum"]
hl = []
for tgt in HEADLINE:
    cands = [r for r in rows if r["feature"].split(" [")[0].lower().startswith(tgt.lower())]
    if not cands:
        print("  [warn] headline not matched:", tgt)
        continue
    r = cands[0]
    hl.append(dict(species=r["feature"].split(" [")[0], feature=r["feature"],
                   primary8_beta=r["primary8_coef"], primary8_q=r["primary8_q"],
                   primary8_n_pos_acc=r["primary8_n_pos_acc"],
                   primary8_n_concordant_acc=r["primary8_n_concordant_acc"],
                   primary8_k=r["k_accessions"], sens9_beta=r["sens9_coef"],
                   sens9_q=r["sens9_q"], sens9_n_pos_strata=r["sens9_n_pos_strata"],
                   arch_beta=r["arch_coef"], arch_q=r["p6_fe_q"], arch_n_pos=r["arch_n_pos"]))
if hl:
    with io.open(OUT2, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(hl[0].keys()))
        w.writeheader()
        for r in hl:
            w.writerow({k: (("%.6g" % v) if isinstance(v, float) else v) for k, v in r.items()})
    print()
    print("=== 头条物种：主分析（8 accession）vs 敏感性（9 stratum）vs 归档 ===")
    for r in hl:
        print("  %-38s b8=%.4f q8=%.3g nacc+=%d | b9=%.4f q9=%.3g nstr+=%d | b_arch=%.4f q_arch=%.3g"
              % (r["species"][:38], r["primary8_beta"], r["primary8_q"], r["primary8_n_pos_acc"],
                 r["sens9_beta"], r["sens9_q"], r["sens9_n_pos_strata"],
                 r["arch_beta"], r["arch_q"]))

# ---------- accession 权重份额（以头条物种与全族平均为例）----------
wrows = []
for feat in ["Parvimonas micra", "Gemella morbillorum", "Clostridium symbiosum",
             "Peptostreptococcus stomatis", "Fusobacterium nucleatum"]:
    cand = [r for r in rows if r["feature"].split(" [")[0].lower().startswith(feat.lower())]
    if not cand:
        continue
    d = per[cand[0]["feature"]]
    acc_est = {}
    for s in STRATA:
        if s in d:
            acc_est.setdefault(ACC_OF[s], []).append((d[s][0], d[s][1]))
    ab, ase = {}, {}
    for acc, lst in acc_est.items():
        b, se, _, _ = fe_combine([x[0] for x in lst], [x[1] for x in lst])
        ab[acc], ase[acc] = b, se
    tot = sum(1.0 / (v ** 2) for v in ase.values())
    for acc in sorted(ab):
        wrows.append(dict(species=feat, accession=acc, weight_share=1.0 / (ase[acc] ** 2) / tot,
                          beta=ab[acc], se=ase[acc],
                          n_strata_pooled=len(acc_est[acc])))
with io.open(OUT3, "w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["species", "accession", "weight_share", "beta", "se",
                                      "n_strata_pooled"])
    w.writeheader()
    for r in wrows:
        w.writerow({k: (("%.6g" % v) if isinstance(v, float) else v) for k, v in r.items()})
print()
print("=== accession 权重份额（头条 5 物种）===")
for feat in HEADLINE:
    sub = [r for r in wrows if r["species"] == feat]
    if not sub:
        continue
    t = sub[0]
    print("  %-38s ThomasAM share = %.3f ; max other share = %.3f ; n acc = %d"
          % (feat[:38],
             [r["weight_share"] for r in sub if r["accession"] == "ThomasAM_2019"][0],
             max([r["weight_share"] for r in sub if r["accession"] != "ThomasAM_2019"]), len(sub)))
print()
print("wrote:", OUT)
print("wrote:", OUT2)
print("wrote:", OUT3)
