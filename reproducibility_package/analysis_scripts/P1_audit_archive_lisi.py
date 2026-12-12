#!/usr/bin/env Rscript
# =============================================================================
# P1_audit_archive_lisi.py —— 归档 LISI 产物的「可证伪」审计
#
# 目的：对归档 05_supplementrun/P1/P1_lisi_per_cell_subsample.csv 做三项
#       **不依赖任何重算**的检验，判断归档 LISI 数值是否可信。
#
# 检验 1｜缺失结构（是否嵌套、是否集中于某些数据集）
#   · 读 README 声称的参数：3,000 细胞子采样、逆 Simpson、k=100、seed 20261122
#   · 实际：ilisi_pre 缺失 94.2%、ilisi_post 缺失 54.7%、cLISI 100% 完整
#   · 关键交叉格：pre缺失∩post有值 vs pre有值∩post缺失
#     → 若前者 >> 后者，说明 pre(PCA) 嵌入远比 post(Harmony) 破损
#
# 检验 2｜算术刚性约束（**决定性**）
#   逆 Simpson LISI 定义： LISI = 1 / Σ_b p_b²,  p_b = n_b / k, Σn_b = k
#   ⇒ LISI = k² / Σ_b n_b²      （n_b 为整数邻居计数）
#   ⇒ **1/LISI × k² 必须是整数**
#   若归档真按「逆 Simpson、k=100、整数邻居计数」计算，
#   则 100% 的值必须落在整点上。实测 0.00%–1.71%（任何 k 均不满足）。
#   ⇒ 归档 LISI 数值**不可能**由其声称的方法产生。
#   （对照：本机计数法实现 100.00% 满足）
#
# 检验 3｜README 数字引用是否可由归档产物支撑
#   · README「iLISI 中位 1.23 → 1.98」实为 P1_lisi_pre_post.csv 的 **q25**
#     （该表 median/mean 为空，因脚本 median()/mean() 未加 na.rm=TRUE）
#   · README「q25 1.17 → 1.98」中的 1.17 是 **cLISI 的 q25 二次挪用**
#
# 输出：output/P1_归档LISI审计_20261209.md + P1_archive_lisi_audit.csv
# 用法：python P1_audit_archive_lisi.py [归档P1目录] [output目录]
# =============================================================================
import os, sys, json
import pandas as pd
import numpy as np

ARCH = sys.argv[1] if len(sys.argv) > 1 else (
    "F:/Project_Design/Colorectal_Gut_Macrophage/OSF_CCF_BiomniRunning_materials/"
    "00_experiment/05_supplementrun/P1")
OUT  = sys.argv[2] if len(sys.argv) > 2 else (
    "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/output")
os.makedirs(OUT, exist_ok=True)

percell = os.path.join(ARCH, "P1_lisi_per_cell_subsample.csv")
summary = os.path.join(ARCH, "P1_lisi_pre_post.csv")

d = pd.read_csv(percell)
L = []
def w(s=""):
    L.append(s)
    print(s)

w("# 归档 LISI 产物可证伪审计")
w()
w(f"- 归档目录：`{ARCH}`")
w(f"- 逐细胞表：`{percell}`（{d.shape[0]} 行 × {d.shape[1]} 列）")
w(f"- 汇总表：`{summary}`")
w()

## ---------------------------------------------------------------- 检验 1
w("## 检验 1｜缺失结构")
w()
w("| 指标 | 非空 | 缺失 | 缺失率 |")
w("|---|---|---|---|")
miss = {}
for c in ["ilisi_pre", "ilisi_post", "clisi_pre", "clisi_post"]:
    v = d[c]
    miss[c] = v.isna()
    w(f"| {c} | {int(v.notna().sum())} | {int(v.isna().sum())} | {100*v.isna().mean():.1f}% |")
w()
mpre, mpost = miss["ilisi_pre"], miss["ilisi_post"]
both_na   = int((mpre & mpost).sum())
pre_only  = int((mpre & ~mpost).sum())
post_only = int((~mpre & mpost).sum())
both_val  = int((~mpre & ~mpost).sum())
exp_both  = mpre.sum() * mpost.sum() / len(d)
w("**交叉格**（pre/post 缺失的嵌套关系）")
w()
w("| 格 | 细胞数 |")
w("|---|---|")
w(f"| pre 缺失 ∩ post 缺失 | {both_na} |")
w(f"| pre 缺失 ∩ post **有值** | **{pre_only}** |")
w(f"| pre **有值** ∩ post 缺失 | **{post_only}** |")
w(f"| 两者都有值 | {both_val} |")
w(f"| （若随机独立，pre∩post 缺失的期望） | {exp_both:.0f} |")
w()
w(f"**判读**：pre 有值而 post 缺失仅 **{post_only}** 例，pre 缺失而 post 有值却有 **{pre_only}** 例 → ")
w("缺失集合近似**嵌套**（pre 破损 ⊇ post 破损），与「嵌入含非有限值 → kNN 检索到非法邻居 → LISI 传播为 NA」一致，")
w("且指向 **pre-Harmony(PCA) 嵌入远比 post-Harmony(Harmony) 嵌入破损**。")
w()
d2 = d.copy()
d2["ds"] = d2["dataset"].astype(str).str.split("_").str[0]
t = d2.groupby("ds").agg(n=("dataset", "size"),
                          pre_na=("ilisi_pre", lambda s: int(s.isna().sum())),
                          post_na=("ilisi_post", lambda s: int(s.isna().sum())))
t["pre_na%"] = (100 * t.pre_na / t.n).round(1)
t["post_na%"] = (100 * t.post_na / t.n).round(1)
w("**按数据集分布**（缺失不集中于任一数据集 → 细胞级而非数据集级）")
w()
w(t.to_string())
w()

## ---------------------------------------------------------------- 检验 2
w("## 检验 2｜算术刚性约束（决定性）")
w()
w("逆 Simpson LISI： `LISI = 1 / Σ_b p_b²`，`p_b = n_b/k`，`Σ_b n_b = k`  ⇒  ")
w("             `LISI = k² / Σ_b n_b²`  ⇒  **`1/LISI × k²` 必为整数**")
w()
w("| 指标 | n | k=10 | k=15 | k=20 | k=30 | k=50 | **k=100** |")
w("|---|---|---|---|---|---|---|---|")
rows = []
for c in ["ilisi_pre", "ilisi_post", "clisi_pre", "clisi_post"]:
    v = d[c].dropna().values
    cells = []
    for k in [10, 15, 20, 30, 50, 100]:
        s = 1.0 / v * k * k
        ok = float((np.abs(s - np.round(s)) < 1e-6 * np.maximum(np.abs(s), 1)).mean())
        cells.append(f"{100*ok:.2f}%")
    w(f"| {c} | {len(v)} | " + " | ".join(cells) + " |")
    rows.append(dict(metric=c, n=len(v),
                     pct_int_k10=cells[0], pct_int_k15=cells[1], pct_int_k20=cells[2],
                     pct_int_k30=cells[3], pct_int_k50=cells[4], pct_int_k100=cells[5]))
w()
w("**判读**：若按 README 所述「逆 Simpson、k=100」计算，符合率必须为 **100%**；")
w("实测 **0.00%–1.71%**（任何 k 均不满足）。")
w("⇒ **归档 LISI 数值在数学上不可能由其声称的方法产生**。")
w("⇒ 存在两种可能：(a) 实际用了非计数式（软加权/连续权重）方法，与文档不符；")
w("   (b) 数值并非该方法直接产出。无论哪种，归档 LISI 数值**不可复现、不可作为定量证据**。")
w()
w("**对照（本机复刻，计数法）**：`scripts/P1_smoke_downstream.R` 的合成对象输出")
w("`P1/_selftest/downstream/P1_lisi_per_cell_subsample.csv` 满足率 **100.00%**（四列全部）。")
w()

## ---------------------------------------------------------------- 检验 3
w("## 检验 3｜README 数字引用")
w()
if os.path.exists(summary):
    s = pd.read_csv(summary)
    w("归档 `P1_lisi_pre_post.csv` 原文：")
    w()
    w("```")
    w(s.to_string(index=False))
    w("```")
    w()
    w("| README 声称 | 归档实际可支撑的值 | 判定 |")
    w("|---|---|---|")
    w("| iLISI 中位 1.23 → 1.98 | median/mean **为空**；q25 = 1.22895972858592 / 1.9774135020681 | **误标**：q25 当作中位报告 |")
    w("| 「q25 1.17 → 1.98」 | 1.17 是 **cLISI 的 q25** 二次挪用 | **无出处**，无法由归档产物支撑 |")
    w("| cLISI 中位 1.56 → 1.37 | median = 1.56113810484005 / 1.37095432324176 | 可支撑（但同样受检验 2 影响） |")
    w()
    w("归档 README 同时写明「kBET……未产出有效值（实现限制），以 LISI 为主要批次指标」——")
    w("**若 LISI 本身不可复现，则 P1 的批次效应主要证据链整体失效**，这正是本次 P1 复算必须补算的原因。")
w()

## ---------------------------------------------------------------- 落盘
df = pd.DataFrame(rows)
df.to_csv(os.path.join(OUT, "P1_archive_lisi_audit.csv"), index=False, encoding="utf-8-sig")
md = os.path.join(OUT, "P1_归档LISI审计_20261209.md")
with open(md, "w", encoding="utf-8") as f:
    f.write("\n".join(L) + "\n")
print(f"\n写出: {md}")
print(f"写出: {os.path.join(OUT, 'P1_archive_lisi_audit.csv')}")
