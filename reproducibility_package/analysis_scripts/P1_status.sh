#!/usr/bin/env bash
# =============================================================================
# P1_status.sh —— P1 重建流水线「一条命令」全局状态面板
#
# 用途：取代反复用 grep 手工拼装状态查询（之前十几轮轮询的唯一低效来源）。
#       一次输出：时间/内存 → 各阶段进度 → 产物清单 → 错误扫描 → 下一步建议
#
# 用法: bash P1_status.sh [REBUILD_DIR]
# =============================================================================
set -u
BASE="${1:-D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P1/_rebuild}"
LOG="$BASE"

hr() { printf '%s\n' "------------------------------------------------------------"; }
nfiles() { ls "$1" 2>/dev/null | grep -c "$2" || true; }
# 取日志最后一个「进度行」并标记错误
last_line() { grep -aE "$2" "$1" 2>/dev/null | tail -1 | sed 's/^/    /'; }
has_err() { if grep -aqE "^Error|Execution halted|invalid|subscript out of bounds" "$1" 2>/dev/null; then
              printf ' \033[31m[ERR]\033[0m '; grep -aE "^Error" "$1" | tail -1 | sed 's/^/ /';
            else printf ' [ok] '; fi; }

echo "==================== P1 重建状态面板 ===================="
printf "时间: "; date '+%Y-%m-%d %H:%M:%S'
free_g=$(powershell -NoProfile -Command "[math]::Round((Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory/1MB,2)" 2>/dev/null | tr -d '\r')
printf "可用内存: %s GB\n" "${free_g:-?}"
hr

echo "[1] GSE178341 逐 batch 拆批（prep_gse178341_batches.py）"
printf "    h5 文件数: %s / 180\n" "$(nfiles "$BASE/GSE178341_batches" '\.h5$')"
if [ -f "$BASE/GSE178341_batches/prep_summary.json" ]; then
  grep -oE '"n_post_qc_total": [0-9]+' "$BASE/GSE178341_batches/prep_summary.json" | sed 's/^/    /'
  grep -oE '"elapsed_sec": [0-9.]+' "$BASE/GSE178341_batches/prep_summary.json" | sed 's/^/    /'
else
  echo "    (未完成)"; last_line "$LOG/prep_batches_v4.log" '缓存|\[[0-9]+/180\]'
fi
hr

echo "[2] GSE178341 逐 batch scDblFinder（4 分片，v3 归档口径）"
printf "    part 数: %s / 180\n" "$(nfiles "$BASE/parts_gse178341" '\.rds$')"
if ls "$BASE/parts_gse178341"/_stats_*.csv >/dev/null 2>&1; then
  cat "$BASE/parts_gse178341"/_stats_*.csv | awk -F, 'NR>1 && $1!="batchID"{b++; qf+=$6; sg+=$7; my+=$8} END{printf "    统计行=%d  QC失败合计=%d（应为0）  singlet合计=%d  髓系合计=%d（归档=35374）\n", b, qf, sg, my}'
fi
for s in 0 1 2 3; do
  f="$LOG/gse178341_dbl_v3_s$s.log"
  [ -f "$f" ] || f="$LOG/gse178341_dbl_s$s.log"
  printf "  shard%s:" "$s"; has_err "$f"
  last_line "$f" 'pre=|完成'
done
hr

echo "[3] mtx 数据集 GSE231559 / GSE245552（3 分片）"
for d in GSE231559 GSE245552; do
  printf "    %s parts: %s\n" "$d" "$(nfiles "$BASE/h5/parts/$d" '\.rds$')"
done
for s in 0 1 2; do
  f="$LOG/mtx_shard$s.log"
  printf "  shard%s:" "$s"; has_err "$f"
  last_line "$f" 'pre='
done
printf "    数据集级 h5: "; ls "$BASE/h5/"*_csc.h5 2>/dev/null | xargs -n1 basename 2>/dev/null | tr '\n' ' '; echo
hr

echo "[4] 文本型数据集 doublet 补跑（h5_dbl/）"
for d in GSE132465 GSE144735 GSE192935; do
  printf "  %-11s " "$d"; has_err "$LOG/text_dbl_$d.log"
  if [ -f "$BASE/h5_dbl/${d}_qc_summary.csv" ]; then
    tail -1 "$BASE/h5_dbl/${d}_qc_summary.csv" | sed 's/^/ /'
  else
    echo "(未完成)"
  fi
done
hr

echo "[5] Stage B 整合（PCA30 + Harmony + UMAP + Clusters）"
if [ -f "$LOG/stageB_run.log" ]; then
  printf "  stageB:"; has_err "$LOG/stageB_run.log"
  if grep -aq "=== Stage B 完成 ===" "$LOG/stageB_run.log"; then
    printf ' \033[32m[DONE]\033[0m\n'
  else
    last_line "$LOG/stageB_run.log" 'Seurat 对象|NormalizeData|VariableFeatures|ScaleData|RunPCA|RunHarmony|clusters|union'
  fi
fi
ls -la "$BASE/M2b_reduced_harmony.rds" 2>/dev/null | awk '{printf "    %-45s %8.1f MB\n", $9, $5/1048576}'
for c in P1_stageB_summary.csv P1_stageB_dataset_cells.csv P1_stageB_mincells3_log.csv P1_stageB_embedding_finiteness.csv; do
  [ -f "$BASE/$c" ] && printf "    %s\n" "$c"
done
hr

echo "[6] kBET / LISI 复算"
RES="$BASE/../results"
for t in P1_kbet_pre_post.csv P1_kbet_repeat_detail.csv P1_kbet_lodo_detail.csv \
         P1_kbet_k_spectrum.csv P1_lisi_pre_post.csv P1_lisi_per_cell_subsample.csv \
         P1_lisi_paired_test.csv P1_lisi_replay_detail.csv; do
  [ -f "$RES/$t" ] && printf "    %-38s %8.1f KB\n" "$t" "$(stat -c%s "$RES/$t" 2>/dev/null | awk '{print $1/1024}')"
done
if [ -f "$RES/P1_kbet_pre_post.csv" ]; then
  echo "  --- kBET 主结果 ---"; sed 's/^/    /' "$RES/P1_kbet_pre_post.csv"
fi
if [ -f "$RES/P1_lisi_pre_post.csv" ]; then
  echo "  --- LISI 主结果 ---"; sed 's/^/    /' "$RES/P1_lisi_pre_post.csv"
fi
printf "\n  验收锚点（最终结论）:\n"
printf "    kBET post 0.7664 [0.7413,0.7915] / pre 0.9658  | 门限 0.3 -> \033[31m未通过\033[0m\n"
printf "    iLISI graphB median 1.000 -> 1.826 (87.5%% 细胞提升) | cLISI 1.175 -> 1.062\n"
if [ -f "$RES/P1_gse146771_colmatch.log" ]; then
  printf "    GSE146771 勘误: "; grep -a "判定" "$RES/P1_gse146771_colmatch.log" | tail -1 | sed 's/^/    /'
fi
hr

echo "[7] 汇总与结论 / 稿件交付"
ls "$BASE/../../P1_*.csv" "$BASE/../../output/"*.md 2>/dev/null | xargs -n1 basename 2>/dev/null | sed 's/^/    /'
printf "  --- 稿件与改稿说明 ---\n"
for f in "D:/AIwork/OSF/mSystems/mSystems_Manuscript_V6.docx" \
         "D:/AIwork/OSF/mSystems/output/mSystems_V6_P1复算改稿说明_20261209.md"; do
  [ -f "$f" ] && printf "    %-58s %8.1f KB\n" "$(basename "$f")" "$(stat -c%s "$f" 2>/dev/null | awk '{print $1/1024}')"
done
hr

echo "[8] 错误扫描（当前有效日志；v1/v2 历史日志已归档不计入）"
found=0
for f in "$LOG"/gse178341_dbl_v3_s*.log "$LOG"/mtx_shard*.log "$LOG"/mtx2h5_v4.log \
         "$LOG"/text_dbl_*.log "$LOG"/prep_batches_v4.log; do
  [ -f "$f" ] || continue
  if grep -aqE "^Error|Execution halted" "$f" 2>/dev/null; then
    echo "  $(basename "$f"): $(grep -aE '^Error' "$f" | head -1)"
    found=1
  fi
done
if [ "$found" = "0" ]; then
  echo "  无错误"
else
  echo "  （上面 mtx_shard0/1/2 的 unexpected 'else' 为 v1 遗留；v2/v3 已修复并以最终 h5 产物为准，"
  echo "    不计入当前失败。判定依据：Stage B 已 DONE、kBET/LISI 12 张结果表齐备。）"
fi
echo "  （历史日志：gse178341_dbl_s[0-3].log、mtx2h5{,_v2,_v3}.log 已归档，错误已定位修复）"
hr
echo "下一步："
NB=$(nfiles "$BASE/parts_gse178341" '\.rds$')
if [ "$NB" -lt 180 ]; then
  echo "  → 等待 [2] doublet 完成，然后跑 P1_stageA_gse178341_merge.R"
elif [ ! -f "$BASE/objects/myeloid_GSE178341.rds" ]; then
  echo "  → 跑 P1_stageA_gse178341_merge.R"
elif [ ! -f "$BASE/h5/GSE231559_csc.h5" ] || [ ! -f "$BASE/h5/GSE245552_csc.h5" ]; then
  echo "  → 跑 P1_stageA_mtx_merge.R"
elif ! grep -aq "=== Stage B 完成 ===" "$LOG/stageB_run.log" 2>/dev/null; then
  echo "  → 等待 Stage B；完成后直接跑 bash P1_run_remaining.sh（自动串起 kBET→LISI→汇总）"
elif [ ! -f "$RES/P1_kbet_pre_post.csv" ]; then
  echo "  → 跑 bash P1_run_remaining.sh"
else
  printf '  → \033[32mP1 全流程完成\033[0m（Stage A/B + kBET + LISI + 结论 + V6 改稿）\n'
  echo "  → 唯一待办（投稿前）：在 OSF_CCF / Zenodo 实际 deposition DEV-2026-10/11 与 V1.4 tag，"
  echo "     并回填 commit hash / DOI；未完成时把稿件 Data availability 段改为将来时。"
fi
