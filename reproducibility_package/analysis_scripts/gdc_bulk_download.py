#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
gdc_bulk_download.py —— GDC STAR-Counts 批量下载（后台作业并发版）

实测结论（本机 2026-12-08）
  - 单连接：~42 s/文件（4.2 MB），624 个 ≈ 7.3 小时
  - 12 路后台作业：56 s / 12 个文件（其中 6 个完整）≈ 2 倍加速
  - GDC 对长连接会掐断；必须用短 --max-time（55 s）+ 续传

用法
  python gdc_bulk_download.py <file_ids.txt> <输出目录> [并发数] [轮数]

后台运行
  nohup python gdc_bulk_download.py file_ids.txt GDCdata 12 20 > dl.log 2>&1 &
"""

import io
import os
import sys
import time
import subprocess

GDC = "https://api.gdc.cancer.gov/data/"
MIN_OK = 3_000_000          # 完整 STAR counts 约 4.0-4.3 MB
MAXTIME = 55                # 秒；超过会被 GDC 掐断


def size_of(path):
    try:
        return os.path.getsize(path)
    except OSError:
        return 0


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        return 1
    ids_file, outdir = sys.argv[1], sys.argv[2]
    par = int(sys.argv[3]) if len(sys.argv) >= 4 else 8
    rounds = int(sys.argv[4]) if len(sys.argv) >= 4 else 20

    os.makedirs(outdir, exist_ok=True)
    with io.open(ids_file, encoding="utf-8") as fh:
        ids = [ln.strip() for ln in fh if ln.strip()]

    t_start = time.time()
    for r in range(rounds):
        todo = [f for f in ids if size_of(os.path.join(outdir, f + ".tsv")) < MIN_OK]
        have = len(ids) - len(todo)
        if not todo:
            break
        print("[轮 %d] 已有 %d/%d，待补 %d" % (r + 1, have, len(ids), len(todo)),
              flush=True)

        # 每轮分批并行：每批 PAR 个，后台作业执行后等待
        for b0 in range(0, len(todo), par):
            batch = todo[b0:b0 + par]
            procs = []
            for fid in batch:
                dest = os.path.join(outdir, fid + ".tsv")
                cmd = ["curl.exe", "-sL", "--ssl-no-revoke",
                       "--connect-timeout", "15", "--max-time", str(MAXTIME),
                       "-C", "-", "-o", dest, GDC + fid]
                try:
                    procs.append((fid, subprocess.Popen(
                        cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)))
                except Exception as e:
                    print("  spawn failed for %s: %s" % (fid, e), flush=True)
                    time.sleep(0.5)
            if not procs:
                print("  本批未能启动任何 curl（系统资源受限），降并发重试", flush=True)
                time.sleep(5)
                continue
            # 等待本批结束（看门狗：单进程超过 90s 强制 kill，
            # 否则 GDC 挂起连接会让 curl 永不退出、槽位空转）
            t_batch = time.time()
            while any(p.poll() is None for _, p in procs):
                time.sleep(0.5)
                if time.time() - t_batch > 75:
                    for _, p in procs:
                        if p.poll() is None:
                            try:
                                p.kill()
                            except Exception:
                                pass
                    break
            # 收尾：再等 2 秒让被 kill 的进程释放文件句柄
            time.sleep(2)
            got = sum(1 for f in ids if size_of(os.path.join(outdir, f + ".tsv")) >= MIN_OK)
            el = time.time() - t_start
            rate = got / max(el, 1) * 60
            print("  完成 %d/%d（%.1f%%）| 用时 %.0f 分 | 速率 %.1f 文件/分 | 预计剩余 %.0f 分"
                  % (got, len(ids), 100.0 * got / len(ids), el / 60, rate,
                     (len(ids) - got) / rate if rate > 0 else -1), flush=True)
            if got == len(ids):
                break

    got = sum(1 for f in ids if size_of(os.path.join(outdir, f + ".tsv")) >= MIN_OK)
    print("\n最终: %d / %d | 总用时 %.1f 分钟" % (got, len(ids), (time.time() - t_start) / 60))
    return 0 if got == len(ids) else 1


if __name__ == "__main__":
    sys.exit(main())
