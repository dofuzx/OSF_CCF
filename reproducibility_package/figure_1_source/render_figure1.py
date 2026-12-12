# Academic Figure Skill Asset Confirmation (verified against assets/figures/)
# (a) forest plot → cross-type inherit from Bar (Class A/B/C params) → param inherit
# (b) concordance histogram → cross-type inherit from Bar → param inherit
# RULE: "native run" = load pre-rendered PNG via Image.open().ax.imshow().
#       "param inherit" = drawing function below that copies Class A/B/C values.
#       If a panel says "native run" and you write a drawing function, you broke the contract.
# -*- coding: utf-8 -*-
"""Regenerate Figure 1 from the deposited eight-accession primary meta-analysis tables."""
import os
import numpy as np
import pandas as pd

# Academic Figure Skill Typography Baseline — COPY VERBATIM, place at TOP of script
import matplotlib as mpl
mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans"],
    "font.size": 8,
    "axes.titlesize": 8,
    "axes.labelsize": 8,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "legend.fontsize": 8,
    "figure.titlesize": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.6,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "legend.frameon": False,
})

# Academic Figure Skill Nature/Cell/Science Color Palette -- COPY VERBATIM
CATEGORICAL = ["#2166AC", "#B2182B", "#1B7837", "#F1A340", "#762A83", "#666666"]
CATEGORICAL_EXTENDED = [
    "#2166AC", "#B2182B", "#1B7837", "#F1A340", "#762A83", "#666666",
    "#4393C3", "#D6604D", "#5AAE61", "#B35806", "#9970AB", "#999999",
]
DIVERGING   = ["#2166AC", "#F7F7F7", "#B2182B"]
SEQUENTIAL  = ["#F7FBFF", "#6BAED6", "#08306B"]
ACCENT_RED  = "#B2182B"
GREY        = "#999999"
BLACK       = "#222222"

# Academic Figure Skill Export Baseline — COPY VERBATIM
mpl.rcParams.update({
    "pdf.fonttype": 42,         # TrueType font embedding
    "svg.fonttype": "none",     # editable text in SVG
    "savefig.bbox": "tight",    # trim whitespace
    "savefig.dpi": 300,
})

def save_cns_figure(fig, filename):
    """Standard Academic Figure Skill export: vector PDF + 300dpi PNG preview."""
    fig.savefig(f"{filename}.pdf", bbox_inches="tight", dpi=300)
    fig.savefig(f"{filename}.png", bbox_inches="tight", dpi=300)


HERE = os.path.dirname(os.path.abspath(__file__))
META = os.path.join(HERE, "P2_collapsed_accession_meta.csv")
OUTDIR = os.path.abspath(os.path.join(HERE, "..", "figures"))
os.makedirs(OUTDIR, exist_ok=True)

# Exact 12 species displayed in the archived Figure 1 panel A, now re-estimated
# from the one-accession-one-estimate primary model.
KEYS = [
    "ref_mOTU_v2_1145", "ref_mOTU_v2_4513", "ref_mOTU_v2_0776",
    "ref_mOTU_v2_4614", "meta_mOTU_v2_5867", "ref_mOTU_v2_0531",
    "ref_mOTU_v2_1475", "meta_mOTU_v2_6105", "ref_mOTU_v2_0882",
    "ref_mOTU_v2_0887", "meta_mOTU_v2_6009", "ref_mOTU_v2_1376",
]
LABELS = [
    "Parvimonas micra", "Gemella morbillorum", "Fusobacterium nucleatum s. animalis",
    "Peptostreptococcus stomatis", "unknown Dialister", "Solobacterium moorei",
    "Clostridium symbiosum", "unknown Clostridiales (mOTU_v2_6105)",
    "Hungatella hathewayi", "Lachnospiraceae bacterium 3_1_57FAA_CT1",
    "unknown Clostridiales (mOTU_v2_6009)", "Ruminococcus torques",
]

df = pd.read_csv(META)
rows = []
for key, label in zip(KEYS, LABELS):
    hit = df[df["feature"].str.contains(key, regex=False)]
    assert len(hit) == 1, (key, len(hit))
    r = hit.iloc[0]
    rows.append({
        "label": label,
        "beta": float(r.primary8_coef),
        "se": float(r.primary8_se),
        "conc": int(r.primary8_n_concordant_acc),
    })
forest = pd.DataFrame(rows)

sig = df[df["primary8_q"] < 0.05].copy()
assert len(sig) == 134, len(sig)
dist = sig["primary8_n_concordant_acc"].value_counts().sort_index()
dist = dist.reindex(range(4, 9), fill_value=0).astype(int)
assert int(dist.sum()) == 134

import matplotlib.pyplot as plt
fig, (ax1, ax2) = plt.subplots(
    1, 2, figsize=(141 / 25.4, 65 / 25.4),
    gridspec_kw={"width_ratios": [1.35, 1.0], "wspace": 0.30},
)

# Panel A — primary eight-accession fixed-effect forest plot
y = np.arange(len(forest))[::-1]
beta = forest["beta"].to_numpy()
lo = beta - 1.96 * forest["se"].to_numpy()
hi = beta + 1.96 * forest["se"].to_numpy()
qual = forest["conc"].to_numpy() >= 7
for yi, b, l, h, ok in zip(y, beta, lo, hi, qual):
    ax1.plot([l, h], [yi, yi], color=GREY, linewidth=0.8, zorder=1)
    ax1.scatter([b], [yi], s=22 if ok else 14,
                color=CATEGORICAL[0] if ok else GREY,
                edgecolors="white", linewidths=0.3, zorder=2)
ax1.axvline(0, color="#BBBBBB", linestyle="--", linewidth=0.6, zorder=0)
ax1.set_yticks(y)
ax1.set_yticklabels(forest["label"].tolist(), fontsize=6.5)
ax1.set_xlabel("Fixed-effect coefficient (CRC vs control)")
ax1.set_xlim(-0.15, max(2.0, hi.max() + 0.15))
ax1.set_title("A  Eight-accession primary model (n=824)", loc="left", fontsize=8, fontweight="bold")
ax1.text(0.02, 0.95, "filled blue: concordant in ≥7/8 accessions",
         transform=ax1.transAxes, ha="left", va="top",
         fontsize=6, color=CATEGORICAL[0])

# Panel B — accession-level concordance distribution
x = np.arange(len(dist))
colors = [CATEGORICAL[0] if int(c) >= 7 else GREY for c in dist.index]
ax2.bar(x, dist.to_numpy(), color=colors, width=0.72)
ax2.axvline(2.5, color=ACCENT_RED, linestyle="--", linewidth=0.8)
ax2.text(2.62, max(dist.to_numpy()) * 0.55, "≥7/8",
         color=ACCENT_RED, fontsize=6.5, va="center",
         bbox=dict(facecolor="white", edgecolor="none", alpha=0.8, pad=0.5))
ax2.set_xticks(x)
ax2.set_xticklabels([str(v) for v in dist.index])
ax2.set_xlabel("Concordant accessions (of 8)")
ax2.set_ylabel("Number of BH-significant species")
ax2.set_ylim(0, max(dist.to_numpy()) * 1.12)
ax2.set_title("B  Accession-level concordance (134 species)", loc="left", fontsize=8, fontweight="bold")
ax2.text(0.99, 0.96, "65/134 (49%) reach ≥7/8",
         transform=ax2.transAxes, ha="right", va="top", fontsize=6.5)

fig.subplots_adjust(left=0.20, right=0.98, bottom=0.18, top=0.88)
outbase = os.path.join(OUTDIR, "Figure_1")
save_cns_figure(fig, outbase)
plt.close(fig)
print("WROTE", outbase + ".png")
print("WROTE", outbase + ".pdf")
print("dist", dist.to_dict())
