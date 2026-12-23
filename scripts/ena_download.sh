#!/usr/bin/env bash
# ena_download.sh <url> <out> [md5] [connections]
#
# Parallel ranged download from ENA. NCBI/ENA throttle each TCP connection
# (~100 KB/s here) while the link sustains several MB/s in aggregate, so the
# file is split into N ranges fetched concurrently. ENA also drops connections
# mid-transfer, so each range is resumed where it stopped and retried until it
# arrives complete. The assembled file is md5-checked when an md5 is given.
set -euo pipefail

url="$1"
out="$2"
md5="${3:-}"
conns="${4:-8}"

size=$(curl -sIL --retry 5 --retry-delay 2 "$url" | tr -d '\r' \
       | awk 'tolower($1)=="content-length:"{v=$2} END{print v}')
if [ -z "$size" ]; then
  echo "ena_download: could not read Content-Length for $url" >&2
  exit 1
fi

tmp=$(mktemp -d "${out}.parts.XXXXXX")
trap 'rm -rf "$tmp"' EXIT

chunk=$(( (size + conns - 1) / conns ))
pids=()
for i in $(seq 0 $((conns - 1))); do
  s=$(( i * chunk ))
  e=$(( s + chunk - 1 ))
  if [ "$e" -ge "$size" ]; then e=$(( size - 1 )); fi
  want=$(( e - s + 1 ))
  part="$tmp/part.$(printf %03d "$i")"
  (
    for attempt in 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15; do
      have=$(stat -f%z "$part" 2>/dev/null || echo 0)
      if [ "$have" -ge "$want" ]; then exit 0; fi
      curl -sSL --connect-timeout 30 --max-time 1800 \
        -r "$((s + have))-$e" "$url" >> "$part" || true
      sleep 1
    done
    have=$(stat -f%z "$part" 2>/dev/null || echo 0)
    if [ "$have" -ge "$want" ]; then exit 0; fi
    echo "ena_download: range $s-$e stopped at $have/$want bytes" >&2
    exit 1
  ) &
  pids+=($!)
done

fail=0
for p in "${pids[@]}"; do wait "$p" || fail=1; done
[ "$fail" = 0 ] || exit 1

actual=$(cat "$tmp"/part.* | wc -c | tr -d ' ')
if [ "$actual" != "$size" ]; then
  echo "ena_download: assembled size $actual != $size" >&2
  exit 1
fi

cat "$tmp"/part.* > "$out"

if [ -n "$md5" ]; then
  got=$(md5 -q "$out")
  if [ "$got" != "$md5" ]; then
    echo "ena_download: md5 mismatch for $out ($got != $md5)" >&2
    exit 1
  fi
fi
