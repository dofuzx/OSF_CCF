#!/bin/sh
# ---------------------------------------------------------------------------
# gdc_download.sh —— GDC STAR-Counts 串行下载（断点续传）
#
# 实测要点（本机 2026-12-08）
#   - GDC 单连接约 250-300 KB/s（4.2 MB / 15-20 s）
#   - 并发 >= 3 路会被 GDC 拒绝或挂起 -> 必须串行
#   - 长连接会被掐断 -> 每轮 --max-time 60，靠 -C - 续传累加
#
# 用法
#   sh gdc_download.sh <file_ids.txt> <输出目录>
# ---------------------------------------------------------------------------

IDS="$1"
OUT="$2"
MIN_OK=3000000

if [ -z "$IDS" ] || [ -z "$OUT" ]; then
  echo "用法: sh gdc_download.sh <file_ids.txt> <输出目录>"
  exit 1
fi
mkdir -p "$OUT"

TOTAL=$(wc -l < "$IDS" | tr -d ' ')
DONE=0
FAILED=0
START=$(date +%s)

while read -r FID; do
  FID=$(printf "%s" "$FID" | tr -d "\r")
  [ -z "$FID" ] && continue
  DEST="$OUT/$FID.tsv"

  # 已完成则跳过
  if [ -f "$DEST" ]; then
    SZ=$(wc -c < "$DEST" | tr -d ' ')
    if [ "$SZ" -gt "$MIN_OK" ]; then
      DONE=$((DONE+1))
      continue
    fi
  fi

  # 最多 15 轮续传
  K=0
  while [ $K -lt 15 ]; do
    curl.exe -sL --ssl-no-revoke --connect-timeout 15 --max-time 60 \
             -C - -o "$DEST" \
             "https://api.gdc.cancer.gov/data/$FID" >/dev/null 2>&1
    SZ=$(wc -c < "$DEST" 2>/dev/null | tr -d ' ')
    [ -z "$SZ" ] && SZ=0
    [ "$SZ" -gt "$MIN_OK" ] && break
    K=$((K+1))
  done

  SZ=$(wc -c < "$DEST" 2>/dev/null | tr -d ' ')
  [ -z "$SZ" ] && SZ=0
  if [ "$SZ" -gt "$MIN_OK" ]; then
    DONE=$((DONE+1))
  else
    FAILED=$((FAILED+1))
    echo "  FAIL $FID (${SZ}B)"
  fi

  N=$((DONE+FAILED))
  if [ $((N % 25)) -eq 0 ] || [ "$N" -eq "$TOTAL" ]; then
    EL=$(( $(date +%s) - START ))
    echo "  $N/$TOTAL  ok=$DONE fail=$FAILED  elapsed=$((EL/60))m"
  fi
done < "$IDS"

echo "下载完成: ok=$DONE fail=$FAILED / $TOTAL  用时 $(( ($(date +%s)-START)/60 )) 分钟"
[ "$DONE" -eq "$TOTAL" ]
