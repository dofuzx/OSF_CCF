#!/usr/bin/env bash
# =============================================================================
# P1_run_remaining.sh —— P1 重建「剩余全流程」一条命令编排
#
# 用途：Stage B 完成后，kBET / LISI / 结果汇总三步原本要手工逐个敲，
#       每次都要重新组织路径与等待逻辑。改为一次启动、串行自动衔接，
#       失败即停并打印断点，避免"跑一半发现前一步没成"的空转。
#
# 前置：Stage B（M2b_reduced_harmony.rds）已在跑或已完成。
# 用法: bash P1_run_remaining.sh [REBUILD_DIR] [RESULTS_DIR]
#   REBUILD_DIR  默认 P1/_rebuild
#   RESULTS_DIR  默认 P1/results   （kBET/LISI 产物落此目录）
# =============================================================================
set -u
BASE="${1:-D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P1/_rebuild}"
RES="${2:-D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P1/results}"
SCR="D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/scripts"
RSCRIPT="D:/R/R-4.4.3/R-4.4.3/bin/x64/Rscript.exe"
CKPT="$BASE/M2b_reduced_harmony.rds"
STAGELOG="$BASE/stageB_run.log"

mkdir -p "$RES"
stamp() { date '+%H:%M:%S'; }
say()  { printf "[%s] %s\n" "$(stamp)" "$1"; }

## ---------------------------------------------------------------- 0. 等待 Stage B
say "检查 Stage B 状态 ..."
if [ -f "$STAGELOG" ] && grep -aq "=== Stage B 完成 ===" "$STAGELOG"; then
  say "Stage B 已完成，跳过等待"
else
  say "等待 Stage B 完成（每 30 s 轮询一次，超时 180 min 自动放弃）..."
  waited=0
  grace=0
  while [ "$waited" -lt 10800 ]; do
    if grep -aq "=== Stage B 完成 ===" "$STAGELOG" 2>/dev/null; then
      say "Stage B 完成"; break
    fi
    if grep -aqE "^Error|Execution halted" "$STAGELOG" 2>/dev/null; then
      say "!! Stage B 报错终止："; grep -aE "^Error" "$STAGELOG" | tail -3
      exit 2
    fi
    # 进程已退出但没有完成标记 → 判为异常终止。
    # 宽限 5 次（~2.5 min）：日志文件可能被移动/重建，
    # 或 Stage B 刚退出、新进程尚未启动 —— 此时不能立刻判死。
    if ! ps -W 2>/dev/null | grep -q Rscript; then
      grace=$((grace + 1))
      if [ "$grace" -ge 5 ]; then
        say "!! 无 Rscript 进程且无完成标记（宽限 ${grace} 次后）—— Stage B 异常终止，末尾日志："
        tail -15 "$STAGELOG" 2>/dev/null
        exit 3
      fi
      sleep 30; waited=$((waited + 30)); continue
    fi
    grace=0
    sleep 30; waited=$((waited + 30))
  done
  if [ "$waited" -ge 10800 ]; then say "!! 等待超时"; exit 4; fi
fi

if [ ! -f "$CKPT" ]; then say "!! 缺少 checkpoint: $CKPT"; exit 5; fi
say "checkpoint: $(stat -c%s "$CKPT" | awk '{printf "%.1f MB", $1/1048576}')"

## ---------------------------------------------------------------- 1. kBET
say "启动 P1_kbet_prepost.R（pre/post Harmony × 20 次重复 + LODO）..."
"$RSCRIPT" "$SCR/P1_kbet_prepost.R" "$CKPT" "$RES" 20261122 20 \
  > "$BASE/kbet_run.log" 2>&1
rc=$?
if [ $rc -ne 0 ]; then
  say "!! kBET 失败 (exit=$rc)，末尾日志："; tail -20 "$BASE/kbet_run.log"; exit 6
fi
say "kBET 完成"
grep -aE "归档口径|标准口径" "$BASE/kbet_run.log" | tail -4 | sed 's/^/    /'

## ---------------------------------------------------------------- 2. LISI
say "启动 P1_lisi_prepost.R（双 graph_id × 20 次子采样 + 配对检验）..."
"$RSCRIPT" "$SCR/P1_lisi_prepost.R" "$CKPT" "$RES" 20261122 3000 100 20 \
  > "$BASE/lisi_run.log" 2>&1
rc=$?
if [ $rc -ne 0 ]; then
  say "!! LISI 失败 (exit=$rc)，末尾日志："; tail -20 "$BASE/lisi_run.log"; exit 7
fi
say "LISI 完成"

## ---------------------------------------------------------------- 3. 结果汇总
say "启动 P1_collect_results.R ..."
"$RSCRIPT" "$SCR/P1_collect_results.R" "$BASE" \
  "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207/P1" \
  > "$BASE/collect_run.log" 2>&1
rc=$?
if [ $rc -ne 0 ]; then
  say "!! 汇总失败 (exit=$rc)，末尾日志："; tail -15 "$BASE/collect_run.log"; exit 8
fi
say "汇总完成"

## ---------------------------------------------------------------- 4. 产物清单
say "=== 产物清单 ($RES) ==="
ls -la "$RES" 2>/dev/null | awk 'NR>3 {printf "    %-42s %8.1f KB\n", $9, $5/1024}'
say "=== 全流程完成 ==="
