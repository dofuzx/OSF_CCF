#!/usr/bin/env python
"""M6_fix3_extract.py — gemmi规范提取受体链与原配体"""
import gemmi, numpy as np, json

RUN = "/workspace/M6/run"

def extract(raw_pdb, chain_id, skip_lig, out_prot, out_lig, lig_name):
    st = gemmi.read_structure(raw_pdb)
    st.remove_alternative_conformations(); st.remove_hydrogens()
    model = st[0]
    chain = model[chain_id]
    # 受体：规范Structure写法
    new_st = gemmi.Structure()
    new_model = gemmi.Model("1")
    new_chain = gemmi.Chain("A")
    n_res = 0
    for res in chain:
        if res.name in skip_lig or res.name in ("HOH",):
            continue
        new_chain.add_residue(res)
        n_res += 1
    new_model.add_chain(new_chain)
    new_st.add_model(new_model)
    new_st.setup_entities()
    new_st.write_pdb(out_prot)
    # 原配体
    coords = []
    lines = []
    ser = 1
    for res in chain:
        if res.name != lig_name:
            continue
        for at in res:
            lines.append(f"ATOM  {ser:5d} {at.name:<4s}{'LIG':>4} A 999    "
                         f"{at.pos.x:8.3f}{at.pos.y:8.3f}{at.pos.z:8.3f}  1.00  0.00           {at.element.name:>2}")
            coords.append([at.pos.x, at.pos.y, at.pos.z]); ser += 1
    open(out_lig, "w").write("\n".join(lines) + "\n")
    c = np.array(coords).mean(axis=0)
    print(f"{raw_pdb} chain {chain_id}: {n_res} residues -> {out_prot}; {lig_name} {len(coords)} atoms, center {np.round(c,2)}")
    return c

tasks = [
    ("TGR5",     f"{RUN}/TGR5/raw_7CFM.pdb",     "R", {"FWX","CLR","NAG","BMA","MAN","FUC"}, f"{RUN}/TGR5/7CFM_R_protein.pdb",     f"{RUN}/TGR5/FWX_native.pdb",     "FWX"),
    ("TREM2",    f"{RUN}/TREM2/raw_6B8O.pdb",    "C", {"PSF","NAG","BMA","MAN","FUC"},       f"{RUN}/TREM2/6B8O_C_protein.pdb",    f"{RUN}/TREM2/PSF_native.pdb",    "PSF"),
    ("TLR4_MD2", f"{RUN}/TLR4_MD2/raw_3FXI.pdb", "C", {"FTT","BOG","MES"},                   f"{RUN}/TLR4_MD2/3FXI_C_protein.pdb", f"{RUN}/TLR4_MD2/FTT_native.pdb", "FTT"),
]
centers = {}
for name, raw, ch, skip, op, ol, lg in tasks:
    centers[name] = extract(raw, ch, skip, op, ol, lg)

for name, c in centers.items():
    json.dump({"center_x": round(float(c[0]),2), "center_y": round(float(c[1]),2),
               "center_z": round(float(c[2]),2), "size_x": 24, "size_y": 24, "size_z": 24,
               "source": "native_ligand_centroid"},
              open(f"{RUN}/{name}/docking_box.json", "w"), indent=1)
print("boxes written")
