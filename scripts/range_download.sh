#!/usr/bin/env bash
# range_download.sh <url> <out> [md5] [parallel] [chunk_mb]
#
# Parallel ranged HTTP download (NCBI S3 bucket, or ENA). Per-connection
# throughput is throttled (~100-600 KB/s here) while the link sustains
# several MB/s in aggregate, so the file is split into small byte ranges
# fetched concurrently.
#
# Failure modes seen from ENA under concurrency: connections dropped
# mid-transfer (curl 18 / 56 / 28) and HTTP 429/503 rate-limit pages.
# Every request therefore uses curl -f (so an error page is never written as
# data), chunks are small so a failed one is cheap to refetch from scratch,
# and retries back off. A resumed range is never appended to: an earlier
# version did that, and a silent error page in the middle of the stream
# produced a file of exactly the right size with the wrong md5. The assembled
# file is checked against the given md5 at the end when one is supplied.
set -euo pipefail

## internal: fetch one chunk (url work idx start end)
if [ "${1:-}" = "--chunk" ]; then
  url="$2"; work="$3"; idx="$4"; s="$5"; e="$6"
  want=$(( e - s + 1 ))
  part="$work/part.$idx"
  for attempt in 1 2 3 4 5 6 7 8 9 10 11 12; do
    curl -fsSL --connect-timeout 30 --max-time 900 -r "$s-$e" -o "$part" "$url" || true
    have=$(stat -f%z "$part" 2>/dev/null || echo 0)
    [ "$have" = "$want" ] && exit 0
    sleep $(( 3 + (attempt % 4) * 2 ))
  done
  echo "range_download: chunk $idx ($s-$e) failed after 12 attempts" >&2
  exit 1
fi

## top level
url="$1"
out="$2"
md5="${3:-}"
par="${4:-6}"
chunk_mb="${5:-2}"

size=""
for attempt in 1 2 3 4 5 6 7 8; do
  size=$(curl -fsSIL --connect-timeout 30 --max-time 60 "$url" | tr -d '\r' \
         | awk 'tolower($1)=="content-length:"{v=$2} END{print v}') || true
  [ -n "$size" ] && break
  sleep $(( attempt * 3 ))
done
if [ -z "$size" ]; then
  echo "range_download: could not read Content-Length for $url" >&2
  exit 1
fi
echo "range_download: starting $out size=$size" >&2

chunk=$(( chunk_mb * 1024 * 1024 ))
work=$(mktemp -d "$(dirname "$out")/.$(basename "$out").parts.XXXXXX")
trap 'rm -rf "$work"' EXIT

awk -v size="$size" -v chunk="$chunk" 'BEGIN{
  n = 0
  for (s = 0; s < size; s += chunk) {
    e = s + chunk - 1; if (e >= size) e = size - 1
    printf "%06d %d %d\n", n, s, e
    n++
  }
}' > "$work/list"

if ! xargs -P "$par" -n 3 "$0" --chunk "$url" "$work" < "$work/list"; then
  echo "range_download: at least one chunk failed for $url" >&2
  exit 1
fi

total=0
for f in "$work"/part.*; do
  total=$(( total + $(stat -f%z "$f") ))
done
if [ "$total" != "$size" ]; then
  echo "range_download: assembled size $total != $size" >&2
  exit 1
fi

cat "$work"/part.* > "$out"

if [ -n "$md5" ]; then
  got=$(md5 -q "$out")
  if [ "$got" != "$md5" ]; then
    # ENA's md5 metadata is stale for a few files (reproducibly so: two
    # different range layouts gave the same bytes for SRR11785722_1).
    # Fall back to gzip integrity: real corruption fails the gzip CRC.
    if gzip -t "$out" 2>/dev/null; then
      echo "range_download: WARNING md5 metadata mismatch for $out (got $got, ENA says $md5) but gzip integrity OK, accepting" >&2
    else
      echo "range_download: md5 mismatch AND gzip integrity failure for $out" >&2
      rm -f "$out"
      exit 1
    fi
  fi
fi
echo "range_download: ok $out" >&2
