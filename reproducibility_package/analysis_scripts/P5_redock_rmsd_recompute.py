#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
P5 —— 重对接 pose RMSD 重算（原子最优匹配版）

背景
----
复算脚本按原子顺序比对对接构象与共晶配体，但 OpenBabel 在 PDB→PDBQT 转换中
会重排/重命名原子（3DCT 的 064 原名 C1/N4/C5 → 输出 C18/C20/C21），
顺序比对因此失效，RMSD 被高估（FXR: 7.17 Å，而 affinity −11.31 与归档 −11.7 高度一致）。

本脚本改用最优匹配（匈牙利算法）：以元素兼容性为硬约束、以坐标距离为代价，
建立对接构象原子 ↔ 共晶配体原子的对应，再做 Kabsch 叠合后计算 RMSD。

输入
----
  P5_vina_rerun/docking_raw/<受体>_redock.pdbqt     对接构象（Vina 输出）
  P5_vina_rerun/ligands/<受体>_<配体>_crystal.pdb    共晶配体原始坐标

输出
----
  P5_redock_rmsd_recomputed.csv   每个受体的 RMSD / affinity / PASS 判定
"""
from __future__ import annotations

import csv
import pathlib
import re

import numpy as np
from scipy.optimize import linear_sum_assignment

RUN = pathlib.Path(r"D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P5/P5_vina_rerun")
RAW = RUN / "docking_raw"
LIG = RUN / "ligands"

PAIRS = [
    ("FXR", "3DCT", "064"),
    ("TLR4_MD2", "3FXI", "FTT"),
    ("TGR5", "7CFM", "FWX"),
    ("TREM2", "6B8O", "PSF"),
]

ARCHIVE = {  # 归档 M6_docking_scores.csv 的 redock_note
    "FXR": ("PASS", 1.05, -11.7),
    "TLR4_MD2": ("NO-PASS", 10.83, -4.84),
    "TGR5": ("NO-PASS(pose)/affinity-reproduced", 5.17, -9.18),
    "TREM2": ("NO-PASS", 8.28, -3.88),
}


def kabsch_rmsd(P: np.ndarray, Q: np.ndarray) -> float:
    Pc, Qc = P - P.mean(0), Q - Q.mean(0)
    H = Pc.T @ Qc
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    Pr = (R @ Pc.T).T
    return float(np.sqrt(((Pr - Qc) ** 2).sum(axis=1).mean()))


def elem_of(line: str) -> str:
    e = line[76:78].strip().upper() if len(line) >= 78 else ""
    if not e:
        nm = line[12:16].strip()
        e = (nm[:2].upper() if nm[:2].upper() in
             ("CL", "BR", "NA", "MG", "ZN", "FE", "CA", "MN", "CU", "NI", "CO",
              "SE", "CD", "HG", "PT", "AU", "AG", "SN", "PB", "LI", "AL", "SI",
              "CS", "RB", "SR", "BA", "CR", "MO") else nm[:1].upper())
    return e


def read_model1(path: pathlib.Path):
    coords, elems = [], []
    in_model = False
    for line in path.read_text(errors="ignore").splitlines():
        if line.startswith("MODEL"):
            if in_model:
                break
            in_model = True
            continue
        if line.startswith("ENDMDL"):
            break
        if not in_model or not line.startswith(("ATOM", "HETATM")):
            continue
        try:
            coords.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
        except ValueError:
            continue
        elems.append(elem_of(line))
    return np.array(coords) if coords else np.zeros((0, 3)), elems


def read_crystal(path: pathlib.Path):
    coords, elems = [], []
    for line in path.read_text(errors="ignore").splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        try:
            coords.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
        except ValueError:
            continue
        elems.append(elem_of(line))
    return np.array(coords) if coords else np.zeros((0, 3)), elems


def match_rmsd(docked, d_elems, cryst, c_elems):
    """元素兼容为硬约束的最小代价匹配 + Kabsch RMSD。"""
    n, m = len(docked), len(cryst)
    if n == 0 or m == 0:
        return float("nan"), 0
    cost = np.linalg.norm(docked[:, None, :] - cryst[None, :, :], axis=2)
    big = 1e6
    for i in range(n):
        for j in range(m):
            if d_elems[i] != c_elems[j]:
                cost[i, j] = big
    ri, ci = linear_sum_assignment(cost)
    keep = cost[ri, ci] < big
    if keep.sum() < 3:
        return float("nan"), int(keep.sum())
    P = docked[ri[keep]]
    Q = cryst[ci[keep]]
    return kabsch_rmsd(P, Q), int(keep.sum())


def parse_affinity(txt: str):
    """定位 mode 表头后取第一行数据（避免误读 grid 参数行）。"""
    lines = txt.splitlines()
    start = None
    for i, ln in enumerate(lines):
        if "mode" in ln and "affinity" in ln:
            start = i
            break
    if start is None:
        return None
    for ln in lines[start:]:
        s = ln.strip()
        if not s or s.startswith(("mode", "(kcal", "---", "*", "|")):
            continue
        parts = s.split()
        if len(parts) >= 2 and parts[0].isdigit():
            try:
                return float(parts[1])
            except ValueError:
                continue
    return None


def main():
    rows = []
    for rec, pdb, lig in PAIRS:
        docked_f = RAW / f"{rec}_redock.pdbqt"
        crystal_f = LIG / f"{rec}_{lig}_crystal.pdb"
        txt_f = RAW / f"{rec}_redock.txt"
        row = {"receptor": rec, "pdb": pdb, "cocrystal_ligand": lig}
        if not docked_f.exists() or not crystal_f.exists():
            row["status"] = "NOT_EXECUTED"
            row["note"] = "本机未产出 redock（见运行日志）"
            rows.append(row)
            continue
        d, de = read_model1(docked_f)
        c, ce = read_crystal(crystal_f)
        rmsd, nmatch = match_rmsd(d, de, c, ce)
        aff = parse_affinity(txt_f.read_text(errors="ignore")) if txt_f.exists() else None
        a_st, a_rmsd, a_aff = ARCHIVE.get(rec, ("", None, None))
        row.update({
            "n_docked_atoms": len(d), "n_crystal_atoms": len(c), "n_matched": nmatch,
            "rmsd_recomputed_A": round(rmsd, 2),
            "affinity_recomputed": aff,
            "verdict_recomputed": "PASS" if rmsd < 2.0 else "NO-PASS",
            "archived_redock_status": a_st,
            "archived_rmsd_A": a_rmsd,
            "archived_affinity": a_aff,
        })
        if aff is not None and a_aff is not None:
            row["affinity_delta_vs_archive"] = round(aff - a_aff, 3)
        rows.append(row)

    out = RUN / "P5_redock_rmsd_recomputed.csv"
    with open(out, "w", newline="", encoding="utf-8") as fh:
        keys = sorted({k for r in rows for k in r})
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in keys})
    print(f"写出: {out}\n")
    hdr = f"{'受体':<10}{'复算RMSD':>10}{'归档RMSD':>10}{'复算aff':>10}{'归档aff':>10}{'判定':>10}"
    print(hdr)
    print("-" * len(hdr))
    for r in rows:
        print(f"{r['receptor']:<10}"
              f"{str(r.get('rmsd_recomputed_A', 'NA')):>10}"
              f"{str(r.get('archived_rmsd_A', 'NA')):>10}"
              f"{str(r.get('affinity_recomputed', 'NA')):>10}"
              f"{str(r.get('archived_affinity', 'NA')):>10}"
              f"{str(r.get('verdict_recomputed', r.get('status', ''))):>10}")


if __name__ == "__main__":
    main()
