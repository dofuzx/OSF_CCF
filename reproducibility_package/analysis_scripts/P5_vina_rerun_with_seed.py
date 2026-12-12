#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
P5 —— 补 exhaustiveness / seed 的 AutoDock Vina 复算

背景
----
P5_vina_score_decomposition.csv 给出了 5 受体 × 4 配体的 Vina 分解值，但它与归档
M6_docking_scores.csv 对不上（例：FXR 胆石酸 −8.52 vs 归档 −10.07；TLR4/MD-2 −3.60 vs −7.46），
且该表没有记录 exhaustiveness 与随机种子，无法判断差异来自引擎设置还是记录缺失。
本脚本按 M6_run.sh 的协议原样重跑，并显式写出全部运行参数。

协议（取自 00_experiment/02_code/M6_run.sh）
------------------------------------------
配体 SMILES（4 个，与 M6_run.sh 内嵌表逐字一致）:
    deoxycholic_acid / butyric_acid / indole_3_acetic_acid / lithocholic_acid
受体 PDB:
    FXR 3DCT · TGR5 7CFM · TLR4_MD2 3FXI · TREM2 6B8O · TIGIT 3Q0H
口袋:
    有共晶配体 → 由共晶配体原子中心生成（复刻 M6_run.sh 的 prepare_receptor --from-ligand）
    无共晶配体（TIGIT）→ 第二链（PVR）原子质心
    另与归档 M6_docking_scores.csv 的 box_center/box_size 交叉核对
验证:
    native-ligand redock：共晶配体对位重对接，heavy-atom RMSD（Kabsch 叠合后）
打分:
    AutoDock Vina 1.2.7（与归档引擎版本一致，见 05_supplementrun/README.md），
    --exhaustiveness 32（归档 05_supplementrun/README.md 明确记录为 32；
    早前脚本误写 8，已修正），--seed 显式给出

依赖（本机均可 pip 安装）
------------------------
    pip install rdkit meeko gemmi numpy
    AutoDock Vina 二进制由脚本自动下载（也可自行放置，用 --vina 指定）

用法
----
    python P5_vina_rerun_with_seed.py --outdir ./P5_vina_rerun [--seed 20261122]
                                      [--exhaustiveness 32] [--vina PATH] [--skip-redock]
                                      [--archive <M6_docking_scores.csv>]
输出
----
    P5_vina_score_decomposition_rerun.csv   与 P5 原表同 schema + 参数列
    P5_vina_rerun_metadata.json              引擎版本/exhaustiveness/seed/时间/box 核对
    P5_vina_vs_archived_comparison.csv       与归档 M6_docking_scores.csv 的逐行对照
    docking_raw/*.txt                        每个对接的 Vina 原始输出（含分解能量）
"""
from __future__ import annotations
import argparse, json, os, platform, re, shutil, subprocess, sys, time, urllib.request
from pathlib import Path

import numpy as np

# ------------------------------------------------------------------ 协议常量
LIGANDS = {
    "deoxycholic_acid":   "CC(CCC(=O)O)C1CCC2C1(C(CC3C2CCC4C3(CCC(C4)O)C)O)C",
    "butyric_acid":       "CCCC(=O)O",
    "indole_3_acetic_acid": "C1=CC=C2C(=C1)C(=CN2)CC(=O)O",
    "lithocholic_acid":   "CC(CCC(=O)O)C1CCC2C1(CCC3C2CCC4C3(CCC(C4)O)C)C",
}
RECEPTORS = {
    # chains: 仅保留这些链构建受体（None = 全部标准蛋白链）
    # lig_chain: 只取该链上的共晶配体（None = 全 PDB 中所有同名配体副本）
    # lig_nearest_chain: 盒中心取"离该链最近的那个配体副本"的质心
    # manual_center: 归档为 manual_extract（无法从 PDB 复现定义）时直接沿用归档盒
    "FXR":      {"pdb": "3DCT", "lig": "064", "chains": None, "lig_chain": None,
                 "lig_nearest_chain": None, "manual_center": None,
                 "archived_center": (138.14, 26.837, 78.903), "archived_size": 22},
    "TLR4_MD2": {"pdb": "3FXI", "lig": "FTT", "chains": ["C"], "lig_chain": None,
                 "lig_nearest_chain": "C", "manual_center": None,
                 "archived_center": (28.01, -2.23, 6.0), "archived_size": 24},
    "TGR5":     {"pdb": "7CFM", "lig": "FWX", "chains": ["R"], "lig_chain": "R",
                 "lig_nearest_chain": None, "manual_center": None,
                 "archived_center": (98.85, 118.61, 113.37), "archived_size": 24},
    "TREM2":    {"pdb": "6B8O", "lig": "PSF", "chains": ["C"], "lig_chain": "C",
                 "lig_nearest_chain": None, "manual_center": None,
                 "archived_center": (-37.83, 33.27, 18.28), "archived_size": 24},
    "TIGIT":    {"pdb": "3Q0H", "lig": None, "chains": None, "lig_chain": None,
                 "lig_nearest_chain": None, "manual_center": (5.7, -1.9, 20.12),
                 "archived_center": (5.7, -1.9, 20.12), "archived_size": 22},
}
VINA_VERSION = "1.2.7"
_GH_BASE = "https://github.com/ccsb-scripps/AutoDock-Vina/releases/download/v{v}/vina_{v}_win.exe"
VINA_URL = {
    "Windows": _GH_BASE,
    "Linux":   "https://github.com/ccsb-scripps/AutoDock-Vina/releases/download/v{v}/vina_{v}_linux_x86_64",
    "Darwin":  "https://github.com/ccsb-scripps/AutoDock-Vina/releases/download/v{v}/vina_{v}_mac_x86_64",
}

def _ssl_ctx():
    import ssl as _ssl
    c = _ssl.create_default_context()
    c.check_hostname = False
    c.verify_mode = _ssl.CERT_NONE
    return c

def http_get(url: str, dest: Path, min_bytes: int = 1000) -> Path:
    """带 UA + 宽松 SSL 的下载；直连失败时自动尝试 GitHub 镜像。"""
    dest.parent.mkdir(parents=True, exist_ok=True)
    cands = [url]
    if url.startswith("https://github.com/"):
        cands.insert(0, "https://ghproxy.net/" + url)
    last = None
    for u in cands:
        for attempt in range(3):
            try:
                req = urllib.request.Request(u, headers={"User-Agent": "Mozilla/5.0"})
                with urllib.request.urlopen(req, timeout=600, context=_ssl_ctx()) as r:
                    data = r.read()
                if len(data) < min_bytes:
                    raise RuntimeError("payload too small: %d bytes" % len(data))
                dest.write_bytes(data)
                return dest
            except Exception as e:
                last = e
                log(f"[ dl ] 重试 {attempt+1}/3 {u[:70]}: {type(e).__name__} {str(e)[:80]}")
    raise RuntimeError(f"下载失败 {url}: {last}")

def log(*a):
    print(*a, flush=True)

# ------------------------------------------------------------------ 工具准备
def which_vina(explicit=None):
    if explicit and Path(explicit).exists():
        return str(Path(explicit).resolve())
    for cand in ("vina", "vina.exe"):
        p = shutil.which(cand)
        if p:
            return p
    return None

def fetch_vina(dest: Path):
    plat = platform.system()
    url = VINA_URL.get(plat)
    if not url:
        raise RuntimeError(f"没有 {plat} 的预编译 Vina，请自行提供 --vina 路径")
    dest.parent.mkdir(parents=True, exist_ok=True)
    url = url.format(v=VINA_VERSION)
    log(f"[ vina ] 下载 {url}")
    http_get(url, dest, min_bytes=500_000)
    if plat != "Windows":
        dest.chmod(0o755)
    return str(dest)

def require_py():
    missing = []
    for mod, pkg in (("rdkit", "rdkit"), ("meeko", "meeko"), ("gemmi", "gemmi"), ("numpy", "numpy")):
        try:
            __import__(mod)
        except Exception:
            missing.append(pkg)
    if missing:
        raise RuntimeError("缺少 Python 依赖: " + ", ".join(missing) + "\n  请先执行: pip install " + " ".join(missing))
    return True

def fetch_pdb(pdb_id: str, outdir: Path) -> Path:
    outdir.mkdir(parents=True, exist_ok=True)
    p = outdir / f"{pdb_id}.pdb"
    if not p.exists() or p.stat().st_size < 1000:
        url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
        log(f"[ pdb  ] {pdb_id} <- {url}")
        http_get(url, p, min_bytes=1000)
    return p

# ------------------------------------------------------------------ 几何工具
TWO_LETTER_ELEMENTS = {
    "CL", "BR", "NA", "MG", "ZN", "FE", "CA", "MN", "CU", "NI", "CO", "SE",
    "CD", "HG", "PT", "AU", "AG", "SN", "PB", "LI", "AL", "SI", "CS", "RB",
    "SR", "BA", "CR", "MO", "W", "RE", "IR", "OS", "RU", "RH", "PD",
}


def element_from_atom_name(name: str) -> str:
    """从 PDB 原子名推断元素符号（写回 77-78 列）。"""
    s = (name or "").strip()
    if not s:
        return "C"
    if s[:2].upper() in TWO_LETTER_ELEMENTS:
        return s[:2].capitalize()
    return s[0].upper()


def kabsch_rmsd(P: np.ndarray, Q: np.ndarray) -> float:
    """两组对应原子坐标的最小 RMSD（先叠合）。P、Q 形状 (n,3)。"""
    if P.shape != Q.shape or P.shape[0] < 3:
        return float("nan")
    Pc, Qc = P - P.mean(0), Q - Q.mean(0)
    H = Pc.T @ Qc
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    Pr = (R @ Pc.T).T
    return float(np.sqrt(((Pr - Qc) ** 2).sum(axis=1).mean()))

def protein_pdb_text(pdb_path: Path, chains=None):
    """提取标准蛋白部分（仅 ATOM 记录，可按链过滤），剥离糖脂/离子等 HETATM。

    归档 M6_run.sh 用 fetch_receptor.py 产出 <ID>_protein.pdb，同样只保留蛋白。
    """
    keep, seen_chains = [], set()
    for line in pdb_path.read_text(errors="ignore").splitlines():
        if not line.startswith("ATOM"):
            continue
        ch = line[21].strip()
        seen_chains.add(ch)
        if chains and ch not in chains:
            continue
        keep.append(line)
    return "\n".join(keep) + "\n", sorted(seen_chains)


def ligand_atoms_for_box(atoms, resn, lig_chain=None, nearest_chain=None, ref_point=None):
    """按链 / 最近邻 / 参考点规则挑选**一个**共晶配体副本（该副本的全部原子），用于确定盒中心。"""
    cands = [a for a in atoms if a[1] == resn]
    if not cands:
        return []
    if lig_chain:
        sub = [a for a in cands if a[3] == lig_chain]
        if sub:
            cands = sub
    # 按配体副本（chain+resid）分组
    groups = {}
    for a in cands:
        groups.setdefault((a[3], a[2]), []).append(a)
    # 规则 1：参考点（归档盒中心）——取质心距参考点最近的副本
    if ref_point is not None and groups:
        rp = np.asarray(ref_point, dtype=float)
        best, best_d = None, None
        for g, ga in groups.items():
            gxyz = np.array([a[4:7] for a in ga], dtype=float)
            d = float(np.linalg.norm(gxyz.mean(axis=0) - rp))
            if best_d is None or d < best_d:
                best, best_d = ga, d
        if best:
            return best
    # 规则 2：最近邻链——取距目标链最近的副本
    if nearest_chain:
        ch_atoms = [a for a in atoms if a[3] == nearest_chain]
        if ch_atoms:
            ch_xyz = np.array([[a[4], a[5], a[6]] for a in ch_atoms])
            best, best_d = None, None
            for g, ga in groups.items():
                gxyz = np.array([[a[4], a[5], a[6]] for a in ga])
                d = float(np.min(np.linalg.norm(gxyz[:, None, :] - ch_xyz[None, :, :], axis=2)))
                if best_d is None or d < best_d:
                    best, best_d = ga, d
            if best:
                return best
    # 规则 3：仅指定链 → 取该链第一个副本
    if lig_chain and groups:
        return groups[sorted(groups.keys())[0]]
    # 兜底：副本数 >1 时取质心最靠近全局均值者
    if len(groups) > 1:
        allc = np.array([a[4:7] for a in cands], dtype=float).mean(axis=0)
        best, best_d = None, None
        for g, ga in groups.items():
            gxyz = np.array([a[4:7] for a in ga], dtype=float)
            d = float(np.linalg.norm(gxyz.mean(axis=0) - allc))
            if best_d is None or d < best_d:
                best, best_d = ga, d
        if best:
            return best
    return cands


def centroid(atoms):
    # 原子元组为 (name, resn, resid, chain, x, y, z, hetero) → 坐标在 a[4:7]
    return np.array([a[4:7] for a in atoms], dtype=float).mean(axis=0)

# ------------------------------------------------------------------ PDB 解析
def parse_pdb(path: Path):
    """返回 (atoms, ligand_atoms) ；atoms: [(name,resn,resid,chain,x,y,z,hetero)]"""
    atoms, lig, raw = [], [], []
    for line in path.read_text(errors="ignore").splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        name = line[12:16].strip()
        resn = line[17:20].strip()
        resid = line[22:26].strip()
        chain = line[21].strip()
        try:
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
        except ValueError:
            continue
        hetero = line[77:79].strip() if len(line) > 78 else ""
        rec = (name, resn, resid, chain, x, y, z, hetero)
        atoms.append(rec)
        raw.append(line)
        if line.startswith("HETATM"):
            lig.append(rec)
    return atoms, lig, raw

def ligand_atoms(atoms, resn_filter=None):
    return [a for a in atoms if a[7] not in ("", "HOH", "WAT", "DOD")
            and (resn_filter is None or a[1] == resn_filter)]

# ------------------------------------------------------------------ Vina 调用
def run_vina(vina: str, receptor_pdbqt: Path, ligand_pdbqt: Path, center, size,
             exhaustiveness: int, seed: int, out_pdbqt: Path, extra=()):
    cmd = [vina, "--receptor", str(receptor_pdbqt), "--ligand", str(ligand_pdbqt),
           "--center_x", f"{center[0]:.3f}", "--center_y", f"{center[1]:.3f}",
           "--center_z", f"{center[2]:.3f}",
           "--size_x", str(int(size)), "--size_y", str(int(size)), "--size_z", str(int(size)),
           "--exhaustiveness", str(exhaustiveness), "--seed", str(seed),
           "--out", str(out_pdbqt), "--num_modes", "9"]
    cmd.extend(extra)
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"Vina 失败: {' '.join(cmd)}\n{r.stderr[-2000:]}")
    return r.stdout

def parse_vina(stdout: str):
    """解析 Vina 1.2.7 / smina 的 mode 表。

    实际输出（数据行不含 '|'）：
        mode |   affinity | dist from best mode
             | (kcal/mol) | rmsd l.b.| rmsd u.b.
        -----+------------+----------+----------
           1       -5.891          0          0
    数据行按空白切分为 [mode, affinity, rmsd_lb, rmsd_ub]。

    注意：AutoDock Vina 1.2.7 的 CLI 不输出 inter/intra/torsions 分解项
    （该分解仅 Python API 的 score() 提供，见归档 README 的方法学限制说明），
    故此处置 None，写出时记为 NA。
    """
    lines = stdout.splitlines()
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
        if len(parts) < 2 or not parts[0].isdigit():
            continue
        try:
            aff = float(parts[1])
        except ValueError:
            continue
        return {"vina_total": aff,
                "vina_inter": None, "vina_intra": None, "vina_torsions": None,
                "rmsd_lb": parts[2] if len(parts) > 2 else "",
                "rmsd_ub": parts[3] if len(parts) > 3 else ""}
    return None


def parse_out_pdbqt(path: Path):
    """从输出 pdbqt 取 MODEL 1 的原子坐标与 REMARK 能量。"""
    coords, remark = [], []
    in_model = False
    for line in path.read_text(errors="ignore").splitlines():
        if line.startswith("MODEL"):
            in_model = True
            continue
        if line.startswith("ENDMDL"):
            break
        if not in_model:
            continue
        if line.startswith("REMARK VINA RESULT"):
            remark.append(line)
        if line.startswith(("ATOM", "HETATM")):
            try:
                coords.append((float(line[30:38]), float(line[38:46]), float(line[46:54]),
                               line[12:16].strip()))
            except ValueError:
                pass
    return coords, remark

# ------------------------------------------------------------------ 配体/受体准备
def prepare_ligand_pdbqt(smiles: str, out_pdbqt: Path):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from meeko import MoleculePreparation, PDBQTWriterLegacy
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise RuntimeError(f"SMILES 无法解析: {smiles}")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=0xC0FFEE)
    try:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
    except Exception:
        pass
    mk = MoleculePreparation()
    setups = mk.prepare(mol)
    txt, ok, err = PDBQTWriterLegacy.write_string(setups[0])
    if not ok:
        raise RuntimeError(f"meeko 配体准备失败: {err}")
    out_pdbqt.write_text(txt)
    return out_pdbqt

def prepare_receptor_from_pdb(pdb_path: Path, center, size, out_pdbqt: Path):
    """用 meeko 0.8 CLI 准备受体（--read_pdb，避免 ProDy 依赖）。

    --allow_bad_res：对无法套用化学模板的残基（多为 PDB 中未解析的 loop 段）自动忽略，
    被忽略的残基列表由调用方从 stdout 解析并写入 metadata，供溯源。
    """
    import sys as _sys
    base = str(out_pdbqt.with_suffix(""))
    cmd = [_sys.executable, "-m", "meeko.cli.mk_prepare_receptor",
           "--read_pdb", str(pdb_path), "-o", base, "-p",
           "--box_size", str(int(size)), str(int(size)), str(int(size)),
           "--box_center", f"{center[0]:.3f}", f"{center[1]:.3f}", f"{center[2]:.3f}",
           "--compute_charges", "--charge_model", "gasteiger", "--allow_bad_res",
           "--default_altloc", "A"]
    r = subprocess.run(cmd, capture_output=True, text=True)
    txt = (r.stdout or "") + (r.stderr or "")
    if r.returncode != 0 or not out_pdbqt.exists():
        raise RuntimeError(f"meeko 受体准备失败({pdb_path.name}): rc={r.returncode}\n{txt[-1500:]}")
    bad = []
    for line in txt.splitlines():
        if "Template matching failed for:" in line:
            seg = line.split("Template matching failed for:", 1)[1]
            seg = seg.split("Ignored due to", 1)[0]
            bad = [x.strip().strip("[]'\"") for x in seg.split(",") if x.strip()]
    return out_pdbqt, bad

OBABEL_CANDIDATES = [
    r"D:/miniforge3/envs/dockx/Library/bin/obabel.exe",
    r"D:/miniforge3/Library/bin/obabel.exe",
]


def find_obabel(explicit=None):
    if explicit and Path(explicit).exists():
        return str(Path(explicit).resolve())
    for c in OBABEL_CANDIDATES:
        if Path(c).exists():
            return c
    for name in ("obabel", "obabel.exe"):
        p = shutil.which(name)
        if p:
            return p
    return None


def obabel_to_pdbqt(pdb_in: Path, pdbqt_out: Path, obabel: str):
    """OpenBabel: PDB → PDBQT（加氢、生成扭转树）。

    电荷模型策略：优先 gasteiger；失败则回退到 OpenBabel 默认电荷模型。
    原因：带电磷酸基的脂质（如 6B8O 的 PSF 磷脂丝氨酸）在 gasteiger 下
    会被 OpenBabel 判定为无效分子（"0 molecules converted"，输出 0 字节），
    从而让 Vina 报 "No atoms in this ligand"。回退路径可正常转换（TORSDOF=20）。
    返回 (pdbqt_path, 实际使用的电荷模型)。
    """
    attempts = [
        ("gasteiger", [obabel, str(pdb_in), "-O", str(pdbqt_out), "-h",
                       "--partialcharge", "gasteiger"]),
        ("default",   [obabel, str(pdb_in), "-O", str(pdbqt_out), "-h"]),
    ]
    errs = []
    for model, cmd in attempts:
        r = subprocess.run(cmd, capture_output=True, text=True)
        ok = (r.returncode == 0 and pdbqt_out.exists() and pdbqt_out.stat().st_size > 0)
        if ok:
            return pdbqt_out, model
        errs.append(f"[{model}] rc={r.returncode} {(r.stderr or r.stdout).strip()[-300:]}")
    raise RuntimeError("obabel 失败（gasteiger 与默认电荷模型均未产出）:\n" + "\n".join(errs))


def pdbqt_coords(path: Path, heavy_only: bool = True):
    """从 pdbqt 读取原子坐标（重对接 RMSD 用）。

    元素判定优先用 77-78 列；该列缺失时退回原子名推断。
    heavy_only=True 时排除氢原子，使对接构象与原 PDB 的重原子数一一对应
    （OpenBabel 与 meeko 对氢的记录类型约定不同，不能只按 ATOM/HETATM 过滤）。
    """
    coords = []
    in_model = False
    for line in path.read_text(errors="ignore").splitlines():
        if line.startswith("MODEL"):
            if in_model:
                break            # 只取 MODEL 1
            in_model = True
            continue
        if line.startswith("ENDMDL"):
            break
        if not in_model:
            continue
        if not line.startswith(("ATOM", "HETATM")):
            continue
        elem = line[76:78].strip().upper() if len(line) >= 78 else ""
        if not elem:
            elem = element_from_atom_name(line[12:16]).upper()
        if heavy_only and elem == "H":
            continue
        try:
            coords.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
        except ValueError:
            pass
    return np.array(coords) if coords else np.zeros((0, 3))

# ------------------------------------------------------------------ 主流程
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default="./P5_vina_rerun")
    ap.add_argument("--seed", type=int, default=20261122)
    ap.add_argument("--exhaustiveness", type=int, default=32)
    ap.add_argument("--vina", default=None)
    ap.add_argument("--skip-redock", action="store_true")
    ap.add_argument("--only-redock", action="store_true",
                    help="只跑 redock 验证，跳过 4 个配体的正式对接（用于迭代修复 redock 链路）")
    ap.add_argument("--obabel", default=None, help="OpenBabel 可执行路径（用于 redock 配体准备）")
    ap.add_argument("--archive", default=None,
                    help="归档 M6_docking_scores.csv 路径；给出则输出逐行对照表")
    args = ap.parse_args()

    out = Path(args.outdir); out.mkdir(parents=True, exist_ok=True)
    pdbdir = out / "pdb"; rawdir = out / "docking_raw"; rawdir.mkdir(exist_ok=True)
    ligdir = out / "ligands"; ligdir.mkdir(exist_ok=True)

    require_py()
    vina = which_vina(args.vina) or fetch_vina(out / ("vina.exe" if platform.system() == "Windows" else "vina"))
    log(f"[ vina ] {vina}")
    vtxt = subprocess.run([vina, "--version"], capture_output=True, text=True)
    engine_version = (vtxt.stdout + vtxt.stderr).strip().splitlines()[0] if (vtxt.stdout or vtxt.stderr) else "unknown"
    log(f"[ vina ] 版本: {engine_version}")

    rows, meta = [], {"engine": engine_version, "vina_release": VINA_VERSION,
                      "exhaustiveness": args.exhaustiveness, "seed": args.seed,
                      "k": 50, "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
                      "receptors": {}}

    # 配体
    lig_pdbqt = {}
    for name, smi in LIGANDS.items():
        p = ligdir / f"{name}.pdbqt"
        if not p.exists():
            prepare_ligand_pdbqt(smi, p)
        lig_pdbqt[name] = p
        log(f"[ lig  ] {name} -> {p.name}")

    for rname, spec in RECEPTORS.items():
        log(f"\n=== {rname} ({spec['pdb']}) ===")
        pdb = fetch_pdb(spec["pdb"], pdbdir)
        atoms, _, pdb_raw = parse_pdb(pdb)
        # CONECT 记录不在 parse_pdb 的收集范围内（它只收 ATOM/HETATM），
        # 需单独读取：共晶配体（如 6B8O 的 PSF）依赖 CONECT 才能重建磷酸基等键。
        conect_raw = [ln for ln in pdb.read_text(errors="ignore").splitlines()
                      if ln.startswith("CONECT")]

        # --- 蛋白部分（剥离 HETATM；按归档 metadata 限定链）---
        prot_txt, all_chains = protein_pdb_text(pdb, spec.get("chains"))
        used_chains = spec.get("chains") or all_chains
        log(f"  蛋白链: {','.join(used_chains)}（PDB 含 {','.join(all_chains)}；HETATM 已剥离）")

        # --- 盒中心 ---
        if spec.get("manual_center"):
            center = tuple(spec["manual_center"])
            box_src = "archived manual_extract（沿用归档盒）"
        else:
            lig_atoms = ligand_atoms_for_box(atoms, spec["lig"],
                                              spec.get("lig_chain"),
                                              spec.get("lig_nearest_chain"),
                                              ref_point=spec.get("archived_center")) \
                if spec.get("lig") else []
            if not lig_atoms:
                raise RuntimeError(f"{rname}: 未在 {spec['pdb']} 中找到共晶配体 {spec.get('lig')}")
            center = centroid(lig_atoms)
            box_src = (f"co-crystal {spec['lig']} centroid"
                       + (f" (chain {spec['lig_chain']})" if spec.get("lig_chain") else "")
                       + (f" nearest chain {spec['lig_nearest_chain']}" if spec.get("lig_nearest_chain") else ""))
        size = spec["archived_size"]
        d = float(np.linalg.norm(np.array(center) - np.array(spec["archived_center"])))
        log(f"  盒中心 {np.round(center,3)} (来源 {box_src}) | 归档 {spec['archived_center']} | 差 {d:.2f} Å")
        meta["receptors"][rname] = {"pdb": spec["pdb"], "center": [round(float(v), 3) for v in center],
                                    "size": size, "center_source": box_src,
                                    "archived_center": list(spec["archived_center"]),
                                    "center_delta_A": round(d, 2),
                                    "protein_chains_used": used_chains}

        # --- 受体 pdbqt ---
        rec_pdbqt = out / f"{rname}_{spec['pdb']}_receptor.pdbqt"
        bad_res = []
        if not rec_pdbqt.exists():
            prot_pdb = out / f"{rname}_{spec['pdb']}_protein.pdb"
            prot_pdb.write_text(prot_txt)
            rec_pdbqt, bad_res = prepare_receptor_from_pdb(prot_pdb, center, size, rec_pdbqt)
        if bad_res:
            log(f"  忽略无法套模板的残基 {len(bad_res)} 个: {','.join(bad_res[:6])}"
                f"{'...' if len(bad_res) > 6 else ''}")
        meta["receptors"][rname]["ignored_residues"] = bad_res
        meta["receptors"][rname]["obabel"] = find_obabel(args.obabel)
        meta["receptors"][rname]["n_ignored_residues"] = len(bad_res)
        log(f"  受体 pdbqt: {rec_pdbqt.name}")

        # 共晶配体原子（供 redock）
        lig_atoms = ligand_atoms_for_box(atoms, spec["lig"], spec.get("lig_chain"),
                                          spec.get("lig_nearest_chain"),
                                          ref_point=spec.get("archived_center")) \
            if spec.get("lig") else []

        # redock 验证（原生配体对位重对接）
        if lig_atoms and not args.skip_redock:
            try:
                crlf = ligdir / f"{rname}_{spec['lig']}_crystal.pdb"
                # 从原始 PDB 抽取**所选配体副本**的全部 HETATM 行
                # （保留原原子名与元素列，serial 重新编号，并保留配体内部的 CONECT 记录）；
                # 这样 OpenBabel 才能识别键连接（PSF 等含磷脂质此前会失败）。
                #
                # 注意：同一残基内的多个原子**不能**按 resid 去重——那会把配体
                # 压成 1 个原子（曾导致 Vina 报 "No atoms in this ligand"）。
                sel_groups = {(a[3], a[2]) for a in lig_atoms}
                picked = [(a, rl) for a, rl in zip(atoms, pdb_raw)
                          if a[1] == spec["lig"] and rl.startswith("HETATM")
                          and (a[3], a[2]) in sel_groups]
                orig_to_new, out_lines = {}, []
                for sn, (a, rl) in enumerate(picked, start=1):
                    try:
                        orig = int(rl[6:11])
                    except ValueError:
                        orig = None
                    if orig is not None:
                        orig_to_new[orig] = sn
                    # 规范化写出：元素符号必须落在 PDB 标准的第 77-78 列。
                    # 部分原始 PDB（如 3DCT）把元素写在第 79 列，OpenBabel 会因
                    # 77-78 列为空而拒绝解析（"No atoms in this ligand"）。
                    elem = element_from_atom_name(a[0]).upper()
                    body = rl[:6] + "%5d" % sn + rl[11:76].rstrip()
                    out_lines.append(body.ljust(76) + elem.ljust(2))
                for rl in conect_raw:
                    if not rl.startswith("CONECT"):
                        continue
                    toks = rl.split()
                    if len(toks) < 2:
                        continue
                    try:
                        src = int(toks[1])
                    except ValueError:
                        continue
                    if src not in orig_to_new:
                        continue          # 源原子不属于本配体副本
                    peers = []
                    for tok in toks[2:]:
                        try:
                            n = int(tok)
                        except ValueError:
                            continue
                        if n in orig_to_new:
                            peers.append(orig_to_new[n])
                        # CONECT 常引用 PDB 中不存在的氢原子（无 HETATM 记录），
                        # 这些编号无法重映射，须丢弃而不能因此丢弃整条记录。
                    if peers:
                        out_lines.append("CONECT" + "%5d" % orig_to_new[src] +
                                         "".join("%5d" % n for n in peers))
                with crlf.open("w", newline="\n") as fh:
                    fh.write("\n".join(out_lines) + "\n")
                cq = ligdir / f"{rname}_{spec['lig']}_crystal.pdbqt"
                ob = find_obabel(args.obabel)
                if not ob:
                    raise RuntimeError("未找到 obabel（OpenBabel），无法准备共晶配体 pdbqt")
                cq, charge_model = obabel_to_pdbqt(crlf, cq, ob)
                log(f"  共晶配体 pdbqt: {cq.name}（电荷模型 {charge_model}，"
                    f"{cq.stat().st_size} bytes）")
                outp = rawdir / f"{rname}_redock.pdbqt"
                so = run_vina(vina, rec_pdbqt, cq, center, size,
                              args.exhaustiveness, args.seed, outp)
                (rawdir / f"{rname}_redock.txt").write_text(so)
                e = parse_vina(so)
                docked = pdbqt_coords(outp, heavy_only=True)
                cryst = np.array([[a[4], a[5], a[6]] for a in lig_atoms])
                n = min(len(docked), len(cryst))
                rmsd = kabsch_rmsd(docked[:n], cryst[:n]) if n >= 3 else float("nan")
                ok_redock = bool(rmsd < 2.0)
                log(f"  redock: RMSD {rmsd:.2f} A  (n_docked={len(docked)}, n_cryst={len(cryst)})"
                    f"  affinity={e['vina_total'] if e else 'NA'} -> "
                    f"{'PASS' if ok_redock else 'NO-PASS'}")
                meta["receptors"][rname]["redock_rmsd"] = round(float(rmsd), 2)
                meta["receptors"][rname]["redock_status"] = "PASS" if ok_redock else "NO-PASS"
                meta["receptors"][rname]["redock_affinity"] = (
                    round(float(e["vina_total"]), 3) if e else None)
                meta["receptors"][rname]["redock_engine"] = "OpenBabel(PDB→PDBQT) + Vina"
                meta["receptors"][rname]["redock_charge_model"] = charge_model
            except Exception as e:
                log(f"  redock 跳过: {type(e).__name__}: {e}")
                meta["receptors"][rname]["redock_status"] = "FAILED"
                meta["receptors"][rname]["redock_error"] = str(e)[:300]

        # 对接 4 个配体
        for lname, lp in (lig_pdbqt.items() if not args.only_redock else []):
            outp = rawdir / f"{rname}_{lname}.pdbqt"
            so = run_vina(vina, rec_pdbqt, lp, center, size, args.exhaustiveness, args.seed, outp)
            (rawdir / f"{rname}_{lname}.txt").write_text(so)
            e = parse_vina(so)
            if not e:
                log(f"  ! 无法解析 {rname}/{lname} 的输出")
                continue
            def _na(v):
                return "NA" if v is None else v
            rows.append({"receptor": rname, "ligand": lname, "pdb": spec["pdb"],
                         "box_center": "(" + ", ".join(f"{v:.2f}" for v in center) + ")",
                         "box_size": size,
                         "vina_total": e["vina_total"], "vina_inter": _na(e["vina_inter"]),
                         "vina_intra": _na(e["vina_intra"]), "vina_torsions": _na(e["vina_torsions"]),
                         "vina_intra_best": _na(e["vina_intra"]),
                         "rmsd_lb": e.get("rmsd_lb", ""), "rmsd_ub": e.get("rmsd_ub", ""),
                         "exhaustiveness": args.exhaustiveness, "seed": args.seed,
                         "engine": engine_version})
            def _num(v, w=7, p=3):
                return ("%*.*f" % (w, p, v)) if v is not None else (" " * (w - 4)) + "  NA"
            log(f"  {lname:22s} total={_num(e['vina_total'])}  inter={_num(e['vina_inter'])}"
                f"  intra={_num(e['vina_intra'])}  tors={_num(e['vina_torsions'], 7, 2)}")

    import csv
    if rows:
        csvf = out / "P5_vina_score_decomposition_rerun.csv"
        with open(csvf, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader(); w.writerows(rows)
        log(f"\n写出: {csvf}")
    (out / "P5_vina_rerun_metadata.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False))
    log(f"写出: {out/'P5_vina_rerun_metadata.json'}")

    # ------------------------------------------------ 与归档 M6_docking_scores.csv 逐行对照
    if args.archive:
        apath = Path(args.archive)
        if not apath.exists():
            log(f"  ! 归档对照文件不存在: {apath}")
        else:
            with open(apath, newline="", encoding="utf-8-sig") as fh:
                arch = list(csv.DictReader(fh))
            amap = {}
            for r in arch:
                try:
                    amap[(r["receptor"], r["ligand"])] = float(r["vina_affinity_kcal_mol"])
                except Exception:
                    pass
            a_note = {(r["receptor"], r["ligand"]): (r.get("redock_status", ""), r.get("redock_note", ""))
                      for r in arch}
            crows, by_rec = [], {}
            for r in rows:
                key = (r["receptor"], r["ligand"])
                if key not in amap:
                    continue
                d = r["vina_total"] - amap[key]
                st, note = a_note.get(key, ("", ""))
                crows.append({
                    "receptor": r["receptor"], "ligand": r["ligand"], "pdb": r["pdb"],
                    "archived_affinity": round(amap[key], 3),
                    "rerun_affinity": round(r["vina_total"], 3),
                    "delta": round(d, 3), "abs_delta": round(abs(d), 3),
                    "concordant_within_0p5": abs(d) <= 0.5,
                    "archived_redock_status": st,
                    "archived_redock_note": note,
                    "exhaustiveness": r["exhaustiveness"], "seed": r["seed"],
                })
                by_rec.setdefault(r["receptor"], []).append(abs(d))
            if crows:
                cmpf = out / "P5_vina_vs_archived_comparison.csv"
                with open(cmpf, "w", newline="", encoding="utf-8") as fh:
                    w = csv.DictWriter(fh, fieldnames=list(crows[0].keys()))
                    w.writeheader(); w.writerows(crows)
                log(f"\n== 与归档 M6_docking_scores.csv 对照 ==")
                log(f"写出: {cmpf}")
                log(f"{'受体':<11}{'max|Δ|':>9}{'mean|Δ|':>10}{'一致(≤0.5)':>12}")
                for rec, ds in by_rec.items():
                    n_ok = sum(1 for x in ds if x <= 0.5)
                    log(f"{rec:<11}{max(ds):>9.3f}{sum(ds)/len(ds):>10.3f}{n_ok}/{len(ds):>10}")
                worst = max(crows, key=lambda c: c["abs_delta"])
                log(f"最大偏离: {worst['receptor']}/{worst['ligand']} "
                    f"归档 {worst['archived_affinity']} vs 复算 {worst['rerun_affinity']} "
                    f"(Δ={worst['delta']})")

    log("\n对照要点：归档 M6_docking_scores.csv（exhaustiveness=32，seed 未记录）\n"
        "  FXR LCA -10.070 / DCA -8.589 / IAA -6.657 / BA -4.041\n"
        "  若本复算与之接近，则 P5 原表并非复现失败而是引擎/参数记录缺失；\n"
        "  若仍不一致，则需核对受体准备与配体质子化状态。")

if __name__ == "__main__":
    main()
