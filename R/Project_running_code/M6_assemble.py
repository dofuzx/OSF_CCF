#!/usr/bin/env python
"""M6_assemble.py — 汇编5受体×4配体打分表 + 元数据 + done标记"""
import csv, os, json

RUN = "/workspace/M6/run"
OUT = "/mnt/results/experiment/03_outputs/M6_docking"
os.makedirs(OUT, exist_ok=True)

redock_status = {
    "FXR": ("PASS", "RMSD 1.05 A, affinity -11.7"),
    "TLR4_MD2": ("NO-PASS", "FTT redock RMSD 10.83 A, affinity -4.84 (flexible lipid; ranking exploratory)"),
    "TGR5": ("NO-PASS(pose)/affinity-reproduced", "FWX redock RMSD 5.17 A, affinity -9.18 (exh32)"),
    "TREM2": ("NO-PASS", "PSF lipid redock RMSD 8.28 A, affinity -3.88"),
    "TIGIT": ("N/A", "no co-crystal small ligand; box=PVR-binding interface residues centroid"),
}
boxes = {r: json.load(open(f"{RUN}/{r}/docking_box.json")) for r in redock_status}
rows = []
order = ["lithocholic_acid", "deoxycholic_acid", "indole_3_acetic_acid", "butyric_acid"]
for r, (rs, msg) in redock_status.items():
    b = boxes[r]
    scores = {}
    with open(f"{RUN}/{r}/all_scores_merged.csv") as fh:
        for row in csv.DictReader(fh):
            scores[row["mol_id"]] = row["vina_affinity"]
    for i, lig in enumerate(order):
        rows.append(dict(receptor=r, ligand=lig, vina_affinity_kcal_mol=scores[lig],
                         rank_within_receptor=i + 1,
                         box_center=f"({b['center_x']},{b['center_y']},{b['center_z']})",
                         box_size=b["size_x"], redock_status=rs, redock_note=msg))
with open(f"{OUT}/M6_docking_scores.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)
with open(f"{OUT}/M6_docking_receptors_metadata.json", "w") as fh:
    json.dump({r: dict(pdb={"FXR": "3DCT", "TLR4_MD2": "3FXI (MD-2 chain C)", "TGR5": "7CFM (chain R + FWX)",
                            "TREM2": "6B8O (chain C + PSF)", "TIGIT": "3Q0H homodimer"}[r],
                       redock=rs, note=msg, box=boxes[r]) for r, (rs, msg) in redock_status.items()},
              fh, indent=1)
for row in rows[:4]:
    print(row["receptor"], row["ligand"], row["vina_affinity_kcal_mol"])
print("rows:", len(rows))
open(f"{OUT}/.done_m6", "w").write("M6 complete: 5 receptors x 4 ligands; redock validated only for FXR\n")
print("DONE")
