#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export LC_ALL=C.UTF-8 PYTHONDONTWRITEBYTECODE=1
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

reject() {
    local rc=0
    "$@" >"$work/rejection" 2>&1 || rc=$?
    if [[ $rc != 10 ]] || ! grep -q '^VIOLATION:' "$work/rejection"; then
        cat "$work/rejection" >&2
        echo "Expected a planted fault to exit 10: $*" >&2
        exit 1
    fi
    cat "$work/rejection"
}

sha256sum --check --quiet SHA256SUMS
python3 verify.py --write-constants "$work/constants.json"
cmp constants.json "$work/constants.json"
reject python3 verify.py --self-test-violation
python3 verify.py --self-test
python3 independent/crosscheck.py
cc -O3 solve475.c -o "$work/solve"
cc -O3 independent/verify475_stream.c -o "$work/check"
python3 independent/replay_all.py "$work"

cc -O3 gate0/small/graham_475.c -o "$work/small"
reject "$work/small" --plant
"$work/small" --control
"$work/small" 19
reject python3 gate0/small/graham_475_crosscheck.py --plant
python3 gate0/small/graham_475_crosscheck.py --control
python3 gate0/small/graham_475_crosscheck.py 13

g++ -std=c++20 -O3 gate0/r1/search.cpp -o "$work/search"
reject "$work/search" --self-test
"$work/search" --control
"$work/search" --calibrate | cmp - gate0/r1/small.tsv
"$work/search" | cmp - gate0/r1/orders.tsv
g++ -std=c++20 -O3 -fopenmp gate0/campaign/solver_475.cpp -o "$work/campaign"
OMP_NUM_THREADS=2 "$work/campaign" --self-test
python3 gate0/replay.py
sha256sum --check --quiet SHA256SUMS
echo "All 28 streams, Gate-0 packets and controls passed."
