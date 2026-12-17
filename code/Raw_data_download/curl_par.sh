#!/usr/bin/env bash
# curl_par.sh — 分段并行 curl 下载 + 断点续传 + 合并 + md5 校验
#
# 为什么需要它：单连接直连 datasets.cellxgene.cziscience.com 实测仅 ~180 KB/s
# （28.75 GiB 需约 48 小时）；8 路 ~2.0 MB/s，16 路 ~5.5 MB/s。瓶颈在单连接，
# 不提高并发就下不完。
#
# 用法：
#   bash curl_par.sh <URL> <DEST> <TOTAL_BYTES> <EXPECT_MD5> [NPARTS]
#
# 退出码：0 成功（大小与 md5 均通过）；1 失败
set -uo pipefail

URL="$1"; DEST="$2"; TOTAL="$3"; WANT_MD5="$4"; NP="${5:-16}"

mkdir -p "$(dirname "$DEST")"

if [ -f "$DEST" ] && [ "$(stat -c%s "$DEST")" -eq "$TOTAL" ]; then
    echo "[skip] 已存在且大小相符：$DEST"
    exit 0
fi

per=$(( (TOTAL + NP - 1) / NP ))
echo "[start] $(date -u +%FT%TZ)  $DEST"
echo "        total=$TOTAL  nparts=$NP  per=$per"

pids=()
for i in $(seq 0 $((NP - 1))); do
    s=$((per * i)); e=$((per * (i + 1) - 1))
    [ "$e" -ge "$TOTAL" ] && e=$((TOTAL - 1))
    want=$((e - s + 1))
    part="$DEST.part$i"
    (
        have=0
        [ -f "$part" ] && have=$(stat -c%s "$part" 2>/dev/null || echo 0)
        if [ "$have" -eq "$want" ]; then
            echo "[ok] part$i 已完成 $have B"
            exit 0
        fi
        if [ "$have" -gt "$want" ]; then
            echo "[warn] part$i 超长（$have > $want），丢弃重下"
            rm -f "$part"; have=0
        fi
        for try in 1 2 3 4 5; do
            # curl 的 -C - 与 -r 互斥（实测报 "option -r: is badly used here"），
            # 所以自己算续传起点 s+have，下到 .tmp 再二进制追加。
            s2=$((s + have))
            need=$((e - s2 + 1))
            # --max-filesize 挡「服务器忽略 Range 返回 200 整文件」的灾难
            curl -sL --ssl-no-revoke --connect-timeout 20 --max-time 7200 \
                 --max-filesize "$need" -r "$s2-$e" -o "$part.tmp" "$URL"
            if [ -f "$part.tmp" ]; then
                cat "$part.tmp" >> "$part"
                rm -f "$part.tmp"
            fi
            have=$(stat -c%s "$part" 2>/dev/null || echo 0)
            if [ "$have" -eq "$want" ]; then
                echo "[ok] part$i $have/$want"
                exit 0
            fi
            if [ "$have" -gt "$want" ]; then
                echo "[warn] part$i 第 $try 次超长（$have），丢弃"
                rm -f "$part"; have=0
            fi
            sleep $((try * 2))
        done
        echo "[FAIL] part$i 只拿到 $have / $want"
        exit 1
    ) &
    pids+=($!)
done

fail=0
for p in "${pids[@]}"; do wait "$p" || fail=1; done
if [ "$fail" -ne 0 ]; then
    echo "[FAIL] 有分片未完成，保留 .part 供续传：$DEST"
    exit 1
fi

echo "[merge] $(date -u +%FT%TZ)  合并 $NP 片"
: > "$DEST.merge"
for i in $(seq 0 $((NP - 1))); do cat "$DEST.part$i" >> "$DEST.merge"; done
sz=$(stat -c%s "$DEST.merge")
if [ "$sz" -ne "$TOTAL" ]; then
    echo "[FAIL] 合并大小 $sz != $TOTAL"
    exit 1
fi
mv "$DEST.merge" "$DEST"
rm -f "$DEST".part*

echo "[md5] 计算中：$DEST"
got=$(md5sum "$DEST" | awk '{print $1}')
if [ "$got" != "$WANT_MD5" ]; then
    echo "[FAIL] md5 不符：$got != $WANT_MD5"
    exit 1
fi
echo "[DONE] $(date -u +%FT%TZ)  $DEST  $(stat -c%s "$DEST") B  md5=$got"
exit 0
