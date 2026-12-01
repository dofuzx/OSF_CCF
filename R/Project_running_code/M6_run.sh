#!/bin/bash
# M6_run.sh — 微生物代谢物×免疫受体对接（AutoDock Vina，本地模式）
set -x
export PATH=/opt/conda/bin:/usr/local/bin:$PATH
PY=/workspace/.conda/envs/persist/bin/python
SCRIPTS=/mnt/skills/system/large-scale-virtual-screening/scripts
RUN=/workspace/M6/run
mkdir -p $RUN
cd $SCRIPTS

# 1. 配体库（一次）
cat > /workspace/M6/ligands.csv <<'EOF'
name,smiles
deoxycholic_acid,CC(CCC(=O)O)C1CCC2C1(C(CC3C2CCC4C3(CCC(C4)O)C)O)C
butyric_acid,CCCC(=O)O
indole_3_acetic_acid,C1=CC=C2C(=C1)C(=CN2)CC(=O)O
lithocholic_acid,CC(CCC(=O)O)C1CCC2C1(CCC3C2CCC4C3(CCC(C4)O)C)C
EOF
$PY build_library.py --smiles-csv /workspace/M6/ligands.csv --outdir $RUN/library || exit 1
$PY prepare_ligands.py --library $RUN/library/master_library.csv --outdir $RUN/ligands --nproc 8 || exit 1

# 2. 受体循环（TIGIT 3Q0H无小分子共晶配体，用显式box在PVR接口）
declare -A PDB=( [TLR4_MD2]=3FXI [TGR5]=7CFM [FXR]=3DCT [TREM2]=6B8O [TIGIT]=3Q0H )
for R in TLR4_MD2 TGR5 FXR TREM2 TIGIT; do
  ID=${PDB[$R]}
  $PY fetch_receptor.py --pdb-id $ID --outdir $RUN/$R/receptor 2>&1 | tail -3
  PROTEIN=$(ls $RUN/$R/receptor/${ID}_protein.pdb 2>/dev/null)
  LIG=$(ls $RUN/$R/receptor/${ID}_ligand.pdb 2>/dev/null)
  if [ -n "$LIG" ]; then
    $PY prepare_receptor.py --protein-pdb $PROTEIN --from-ligand $LIG --outdir $RUN/$R/receptor 2>&1 | tail -3
  else
    # 无共晶配体（TIGIT）：接口盒 = 第二条链（PVR）质心
    CENTER=$($PY - <<EOF
import gemmi, numpy as np, json
st = gemmi.read_structure("$RUN/$R/receptor/${ID}_protein.pdb")
model = st[0]; chains = list(model)
print("chains:", [c.name for c in chains], file=__import__('sys').stderr)
c2 = chains[1] if len(chains) > 1 else chains[0]
xyz = np.array([[at.pos.x, at.pos.y, at.pos.z] for res in c2 for at in res])
center = xyz.mean(axis=0)
print(" ".join(f"{v:.2f}" for v in center))
EOF
)
    $PY prepare_receptor.py --protein-pdb $PROTEIN --center $CENTER --size 22 --outdir $RUN/$R/receptor 2>&1 | tail -3
  fi
  # 3. redock验证（有共晶配体时）
  if [ -n "$LIG" ]; then
    $PY redock_validate.py --receptor-pdbqt $RUN/$R/receptor/${ID}.pdbqt \
        --receptor-pdb $PROTEIN --ligand-pdb $LIG \
        --box $RUN/$R/receptor/docking_box.json --outdir $RUN/$R/redock 2>&1 | tail -5
  fi
  # 4. 对接
  $PY run_docking.py --mode local --library $RUN/library/master_library.csv \
      --pdbqt-dir $RUN/ligands/pdbqt --receptor-pdbqt $RUN/$R/receptor/${ID}.pdbqt \
      --box $RUN/$R/receptor/docking_box.json --scores-dir $RUN/$R/scores 2>&1 | tail -5
  # 5. 合并（每受体单独collect）
  $PY run_docking.py --mode collect --library $RUN/library/master_library.csv \
      --scores-dir $RUN/$R/scores --outdir $RUN/$R 2>&1 | tail -5
done
echo "M6 DOCKING DONE"
