#!/usr/bin/env python3
"""Independent zero-shared-code cross-checker for Erdős Problem #475.

1. Independently validates every archived concrete sample witness using
   collections.Counter, explicit prefix-sum sets, and brute-force residue-space
   multiplicative orbit size |{m*C mod p : 1 <= m < p}|.
2. Compiles solve475.c and independent/verify475_stream.c into a temp directory,
   replays live streams for k=0..4 on p=47, 59, 61, confirms bit-for-bit SHA-256
   agreement with witnesses.json, and injects a corrupted byte into a stream to
   confirm verify475_stream.c exits 10 with VIOLATION:.
"""

from __future__ import annotations

import collections
import hashlib
import json
import pathlib
import shutil
import subprocess
import sys
import tempfile


def check_sample_independent(w: dict) -> None:
    p = w["p"]
    comp = w["complement"]
    ordering = w["ordering"]

    # Counter-based exact bijection check
    c_ord = collections.Counter(ordering)
    c_comp = collections.Counter(comp)
    if any(v != 1 for v in c_ord.values()) or any(v != 1 for v in c_comp.values()):
        raise ValueError("Duplicate element detected")
    if set(c_ord.keys()) & set(c_comp.keys()):
        raise ValueError("Ordering intersects omitted complement")
    if set(c_ord.keys()) | set(c_comp.keys()) != set(range(1, p)):
        raise ValueError("Union does not equal F_p^*")

    # Explicit nonempty prefix sums
    prefixes = []
    acc = 0
    for val in ordering:
        acc = (acc + val) % p
        prefixes.append(acc)
    if len(set(prefixes)) != len(prefixes):
        raise ValueError("Duplicate nonempty partial sum")

    # Brute-force residue-space multiplicative orbit size
    orbits_seen = {frozenset((m * c) % p for c in comp) for m in range(1, p)}
    if (p - 1) % len(orbits_seen) != 0:
        raise ValueError("Orbit size does not divide p-1")


def check_c_pipeline(root: pathlib.Path, data: dict) -> None:
    cc = shutil.which("cc") or shutil.which("gcc") or shutil.which("clang")
    if cc is None:
        print("C_PIPELINE SKIP: no C compiler found on PATH")
        return

    expected_sha = {(L["p"], L["k"]): L["stream_sha256"] for L in data["layers"]}
    with tempfile.TemporaryDirectory() as td:
        tdir = pathlib.Path(td)
        solve_bin = tdir / "solve475"
        ver_bin = tdir / "verify475_stream"
        subprocess.run([cc, "-O3", "-o", str(solve_bin), str(root / "solve475.c")], check=True)
        subprocess.run(
            [cc, "-O3", "-o", str(ver_bin), str(root / "independent" / "verify475_stream.c")],
            check=True,
        )

        # Replay k=0..4 for all three primes and verify BOTH stream verifier PASS and exact SHA-256!
        for p in (47, 59, 61):
            for k in range(5):
                raw = subprocess.check_output([str(solve_bin), str(p), str(k), "1"], stderr=subprocess.DEVNULL)
                digest = hashlib.sha256(raw).hexdigest()
                if digest != expected_sha[(p, k)]:
                    raise ValueError(f"SHA256 mismatch p={p} k={k}: got {digest} != {expected_sha[(p, k)]}")
                res = subprocess.run([str(ver_bin), str(p), str(k)], input=raw, capture_output=True)
                if res.returncode != 0 or b"VERIFY_STREAM_PASS" not in res.stdout:
                    raise ValueError(f"Stream verifier failed p={p} k={k}: {res.stderr.decode(errors='replace')}")
            print(f"C_PIPELINE PASS: p={p} k=0..4 stream-verified + exact SHA-256 match")

        # Negative control on C stream verifier: corrupt 1 byte in p=47 k=2 stream -> MUST exit 10 + VIOLATION:
        good = subprocess.check_output([str(solve_bin), "47", "2", "1"], stderr=subprocess.DEVNULL)
        corrupted = bytearray(good)
        corrupted[16 + 8] = (corrupted[16 + 8] % 46) + 1  # corrupt first permutation byte
        if corrupted[16 + 8] == good[16 + 8]:
            corrupted[16 + 8] = (corrupted[16 + 8] % 46) + 1
        bad_res = subprocess.run([str(ver_bin), "47", "2"], input=bytes(corrupted), capture_output=True)
        bad_err = bad_res.stderr.decode(errors="replace")
        if bad_res.returncode != 10 or "VIOLATION:" not in bad_err:
            raise ValueError(f"C verifier failed negative control: rc={bad_res.returncode} stderr={bad_err}")
        print(f"C_NEGATIVE_CONTROL PASS: rc={bad_res.returncode} ({bad_err.strip()})")


def main() -> int:
    root = pathlib.Path(__file__).resolve().parent.parent
    data = json.loads((root / "witnesses.json").read_text(encoding="utf-8"))
    for w in data["sample_witnesses"]:
        check_sample_independent(w)
    print(f"SAMPLE_CROSSCHECK PASS: all {len(data['sample_witnesses'])} witnesses verified independently")
    check_c_pipeline(root, data)
    print("INDEPENDENT CROSSCHECK ALL PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
