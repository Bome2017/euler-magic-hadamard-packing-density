#!/bin/sh
set -eu
cd "$(dirname "$0")"
export LC_ALL=C
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
digest() {
    if command -v sha256sum >/dev/null; then sha256sum "$@"
    else shasum -a 256 "$@"
    fi
}
if test -f SHA256SUMS; then digest -c SHA256SUMS >/dev/null; fi
compile() {
    "${CXX:-c++}" -std=c++17 -O3 -Wall -Wextra -fsanitize=undefined -fno-sanitize-recover=all "$1" -o "$2"
}
compile ../simultaneous/cover.cpp "$tmp/cover"
compile ../checkers/general_local.cpp "$tmp/local"
compile refine.cpp "$tmp/refine"
"$tmp/cover" > "$tmp/original"
"$tmp/refine" < "$tmp/original" > "$tmp/refined"
(cd "$tmp"; digest original refined)
STRICT=1 "$tmp/local" stdin < "$tmp/refined" > "$tmp/codes"
python3 -B - "$tmp/codes" <<'PY'
import sys
with open(sys.argv[1]) as c: codes=c.read().splitlines()
if codes!=['0']*3742: raise SystemExit('strict test failed or stream incomplete')
print('PASS strict local arithmetic',len(codes))
PY
python3 -B doubled.py > "$tmp/double"
STRICT=1 "$tmp/local" stdin < "$tmp/double" > "$tmp/double-code"
test "$(cat "$tmp/double-code")" = 0
python3 -B geometry.py "$tmp/original" "$tmp/refined" "$tmp/double"
python3 -B small.py
python3 -B construct.py "${1:-../controls/m_p2_20.txt}" "$tmp/original" "$tmp/refined" ${2:+"$2"}
