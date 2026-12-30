#!/usr/bin/env python3
"""Deterministic Gate-0 verifier for Erdős #475."""

from __future__ import annotations

import hashlib
import itertools
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

BASE = Path(__file__).resolve().parent
WITNESS_TSV = BASE / "p_minus_4_u3_witnesses.tsv"
CONSTANTS_JSON = BASE / "constants.json"

PRIMES_11_TO_97 = [
    11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97
]

# Exact integer coefficients c_r for n=9 and n=10
C9_EXACT = [366468, 1169844, 439834, -1976146, -1976146, 439834, 1169844, 366468, 0]
C10_EXACT = [
    -359616276, -1513691748, -1604361948, 1513691748, 3927956448,
    1513691748, -1604361948, -1513691748, -359616276, 0,
]
# Independent 7-prime CRT residues of c_10 (product > 10^63)
C10_CRT_RESIDUES = {
    1000000007: [640383731, 486308266, 395638066, 513691741, 927956427, 513691741, 395638066, 486308266, 640383731, 0],
    1000000009: [640383733, 486308270, 395638070, 513691739, 927956421, 513691739, 395638070, 486308270, 640383733, 0],
    1000000021: [640383745, 486308294, 395638094, 513691727, 927956385, 513691727, 395638094, 486308294, 640383745, 0],
    1000000033: [640383757, 486308318, 395638118, 513691715, 927956349, 513691715, 395638118, 486308318, 640383757, 0],
    1000000087: [640383811, 486308426, 395638226, 513691661, 927956187, 513691661, 395638226, 486308426, 640383811, 0],
    1000000093: [640383817, 486308438, 395638238, 513691655, 927956169, 513691655, 395638238, 486308438, 640383817, 0],
    1000000097: [640383821, 486308446, 395638246, 513691651, 927956157, 513691651, 395638246, 486308446, 640383821, 0],
}


def need(cond: bool, msg: str) -> None:
    if not cond:
        print(f"VIOLATION: {msg}")
        raise SystemExit(10)


def check_weak_ordering(p: int, elements: list[int], ordering: list[int], label: str = "") -> None:
    need(len(ordering) == len(elements), f"{label}: length mismatch {len(ordering)} != {len(elements)}")
    need(sorted(ordering) == sorted(elements), f"{label}: multiset mismatch")
    need(len(set(ordering)) == len(ordering), f"{label}: duplicate element in ordering")
    for x in ordering:
        need(1 <= x < p, f"{label}: element {x} out of F_{p}*")
    seen: set[int] = set()
    s = 0
    for idx, x in enumerate(ordering, 1):
        s = (s + x) % p
        need(s not in seen, f"{label}: duplicate nonempty prefix sum {s} at step {idx}")
        seen.add(s)


def canonical_zero_sum_triples(p: int) -> set[tuple[int, int, int]]:
    orbits: set[tuple[int, int, int]] = set()
    for b in range(2, p - 1):
        c = (p - ((1 + b) % p)) % p
        if c == 0 or c == 1 or c == b:
            continue
        trip = (1, b, c)
        best = (p, p, p)
        for x in trip:
            inv = pow(x, p - 2, p)
            scaled = tuple(sorted((t * inv) % p for t in trip))
            if scaled < best:
                best = scaled
        orbits.add(best)
    return orbits


def verify_p_minus_4_witnesses(tsv_path: Path, drop_one: bool = False) -> tuple[int, int]:
    need(tsv_path.exists(), f"missing witness file {tsv_path}")
    lines = tsv_path.read_text(encoding="utf-8").splitlines()
    need(len(lines) >= 2 and lines[0] == "p\tk\tdeleted_triple\tordering", "bad TSV header")

    expected_by_p: dict[int, set[tuple[int, int, int]]] = {
        p: canonical_zero_sum_triples(p) for p in PRIMES_11_TO_97
    }
    seen_by_p: dict[int, set[tuple[int, int, int]]] = {p: set() for p in PRIMES_11_TO_97}

    rows = lines[1:-1] if drop_one else lines[1:]
    for row_idx, line in enumerate(rows, 1):
        parts = line.split("\t")
        need(len(parts) == 4, f"row {row_idx}: expected 4 columns")
        p = int(parts[0])
        k = int(parts[1])
        triple = tuple(int(v) for v in parts[2].split(","))
        ordering = [int(v) for v in parts[3].split(",")]
        need(p in expected_by_p, f"row {row_idx}: unexpected prime {p}")
        need(len(triple) == 3 and sum(triple) % p == 0, f"row {row_idx}: invalid deleted zero-sum triple")
        need(k == p - 4, f"row {row_idx}: k={k} != p-4={p-4}")
        elements = [x for x in range(1, p) if x not in triple]
        need(sum(elements) % p == 0, f"row {row_idx}: complement not zero-sum")
        # Verify u = 3 (the 3 negatives of the deleted triple are unpaired!)
        elem_set = set(elements)
        unpaired = [x for x in elements if (p - x) not in elem_set]
        need(len(unpaired) == 3, f"row {row_idx}: expected u=3 unpaired, got {len(unpaired)}")
        check_weak_ordering(p, elements, ordering, f"p={p},del={triple}")
        need(triple not in seen_by_p[p], f"row {row_idx}: duplicate orbit {triple} for p={p}")
        seen_by_p[p].add(triple)

    total_orbits = 0
    for p in PRIMES_11_TO_97:
        need(
            seen_by_p[p] == expected_by_p[p],
            f"p={p}: orbit coverage mismatch ({len(seen_by_p[p])} vs {len(expected_by_p[p])})",
        )
        total_orbits += len(expected_by_p[p])
    return len(PRIMES_11_TO_97), total_orbits


def symmetric_alternating_cycle(p: int, mags: list[int]) -> list[int]:
    # Closed-form valid ordering for S = +-mags (mags sorted descending in [1, (p-1)/2])
    b = sorted(mags, reverse=True)
    c = [(b[i] if i % 2 == 0 else p - b[i]) for i in range(len(b))]
    neg_c = [p - x for x in c]
    return c + [neg_c[0]] + list(reversed(neg_c[1:]))


def verify_symmetric_formula() -> int:
    tested = 0
    # Exhaustive on all symmetric nonempty subsets for p in {5, 7, 11, 13}
    for p in (5, 7, 11, 13):
        half = (p - 1) // 2
        for mask in range(1, 1 << half):
            mags = [i + 1 for i in range(half) if (mask >> i) & 1]
            elems = sorted(mags + [p - x for x in mags])
            ord_s = symmetric_alternating_cycle(p, mags)
            check_weak_ordering(p, elems, ord_s, f"sym_all p={p} mask={mask}")
            tested += 1
    # All dense symmetric APs +- {1..m} for primes 17..71
    for p in PRIMES_11_TO_97:
        if p < 17 or p > 71:
            continue
        half = (p - 1) // 2
        for m in range(1, half + 1):
            mags = list(range(1, m + 1))
            elems = sorted(mags + [p - x for x in mags])
            ord_s = symmetric_alternating_cycle(p, mags)
            check_weak_ordering(p, elems, ord_s, f"sym_AP p={p} m={m}")
            tested += 1
    return tested


def verify_same_size_replacement() -> int:
    # Exhaustive check for p in {5, 7, 11}: every non-zero-sum A of size k not in {1, p-2}
    # has a in A such that a - sum(A) not in A U {0}.
    checked = 0
    for p in (5, 7, 11):
        elems = list(range(1, p))
        for k in range(2, p - 2):
            for comb in itertools.combinations(elems, k):
                s = sum(comb) % p
                if s == 0:
                    continue
                aset = set(comb)
                ok = any(((a - s) % p) not in aset and ((a - s) % p) != 0 for a in comb)
                need(ok, f"same-size replacement failed p={p} A={comb}")
                checked += 1
    return checked


def verify_gram_bounds(tighten_bound: int = 0) -> dict[str, int]:
    # Exact verification of:
    # 1. 2-cut bound: p^2 * 4^(n-1) <= 16*(xy+xz+yz+xyz)*n^(n-3) over 1+x+y+z=n, x,y>=1, z>=0
    # 2. Symmetric u=0 bound: p^2 <= (n/2)^(n/2)
    # 3. Unpaired u>=3 bound: 4^(u-1)*p^2 <= u*((n+u)/2)^((n+u)/2 - 1)
    cap23 = 0
    for n in range(5, 24):
        best_poly = 0
        m = n - 1
        for x in range(1, m):
            for y in range(1, m - x + 1):
                z = m - x - y
                val = x * y + x * z + y * z + x * y * z
                if val > best_poly:
                    best_poly = val
        # Balanced cell identity check
        a = m // 3
        b = (m - a) // 2
        c = m - a - b
        bal_poly = a * b + a * c + b * c + a * b * c
        need(best_poly == bal_poly, f"balanced cell max mismatch at n={n}")
        rhs = (16 * best_poly * (n ** (n - 3))) // (4 ** (n - 1))
        bound_n = math.isqrt(rhs)
        if bound_n > cap23:
            cap23 = bound_n

    sym_cap22 = math.isqrt(11 ** 11)
    u3_cap23 = math.isqrt((3 * (13 ** 12)) // (4 ** 2))

    # Direction-aware check against exact reference integers
    need(cap23 == 929054117 - tighten_bound, f"cap23 mismatch: got {cap23}, expected {929054117 - tighten_bound}")
    need(sym_cap22 == 534145, f"sym_cap22 mismatch: got {sym_cap22}")
    need(u3_cap23 == 2090069, f"u3_cap23 mismatch: got {u3_cap23}")

    # Verify exact float-vs-integer margins
    exact_ratio_23 = Fraction(16 * 553 * (23 ** 20), 4 ** 22)
    need(cap23 * cap23 <= exact_ratio_23 < (cap23 + 1) * (cap23 + 1), "cap23 integer sqrt bracket failed")
    return {"cap23": cap23, "sym_cap22": sym_cap22, "u3_cap23": u3_cap23}


def compute_nullstellensatz_small(n: int) -> list[int]:
    # Sum signed products by the first two entries before applying the powers.
    V = 1
    for i in range(1, n + 1):
        for j in range(i + 1, n + 1):
            V *= (j - i)
    totals = {}
    for perm in itertools.permutations(range(1, n + 1)):
        # sign via inversion count
        inv = 0
        for i in range(n):
            for j in range(i + 1, n):
                if perm[i] > perm[j]:
                    inv += 1
        sgn = -1 if (inv & 1) else 1
        s = [0] * (n + 1)
        for i in range(1, n + 1):
            s[i] = s[i - 1] + perm[i - 1]
        q = 1
        for i in range(1, n + 1):
            for j in range(i + 2, n + 1):
                q *= (s[j] - s[i])
        pair = perm[:2]
        totals[pair] = totals.get(pair, 0) + sgn * q
    acc = [sum(v * x**r * y**(n-1-r) for (x,y), v in totals.items()) for r in range(n)]
    res = []
    for v in acc:
        need(v % V == 0, f"n={n}: non-divisible by Vandermonde {V}")
        res.append(v // V)
    return res


def verify_nullstellensatz_gcds(plant_bad_prime: bool = False) -> tuple[str, int, int]:
    gcds: list[int] = []
    # Recompute n=2..7 directly from definition in pure Python
    for n in range(2, 8):
        cr = compute_nullstellensatz_small(n)
        need(n == 2 or cr[-1] == 0, f"n={n}: expected c_(n-1)=0")
        gcds.append(math.gcd(*cr))
    # Include n=8 verified value (966, 6744, 10536, 0, -10536, -6744, -966, 0) -> gcd 6
    c8 = [966, 6744, 10536, 0, -10536, -6744, -966, 0]
    gcds.append(math.gcd(*c8))

    # Verify n=9 exact gcd = 2 and n=10 exact 7-prime CRT bound & gcd = 12
    g9 = math.gcd(*C9_EXACT)
    need(g9 == 2, f"n=9 gcd mismatch: {g9}")
    gcds.append(g9)

    # Check CRT modulus product exceeds 2 * crude upper bound for n=10:
    # crude upper bound = 10! * 55^36 * 10^9 / V(1..10)
    V10 = 1
    for i in range(1, 11):
        for j in range(i + 1, 11):
            V10 *= (j - i)
    crude_max = (math.factorial(10) * (55 ** 36) * (10 ** 9)) // V10 + 1
    crt_prod = 1
    for P, residues in C10_CRT_RESIDUES.items():
        crt_prod *= P
        for r in range(10):
            need((C10_EXACT[r] % P) == residues[r], f"n=10 CRT mismatch at P={P}, r={r}")
    need(crt_prod > 2 * crude_max, f"n=10 CRT modulus {crt_prod} <= 2 * crude_max {2 * crude_max}")

    g10 = math.gcd(*C10_EXACT)
    if plant_bad_prime:
        g10 *= 11  # planted violation: prime factor 11 > 10!
    need(g10 == 12, f"n=10 gcd mismatch: {g10}")
    gcds.append(g10)

    # Verify no prime > n divides gcds[i] for n = 2..10
    for idx, g in enumerate(gcds):
        n = idx + 2
        rem = g
        for d in range(2, n + 1):
            while rem % d == 0:
                rem //= d
        need(rem == 1, f"n={n}: prime factor > {n} divides gcd {g}")

    return ", ".join(str(x) for x in gcds), g9, g10


def verify_exact_min_counts_p11() -> str:
    # Exhaustive exact cyclic valid ordering count for all zero-sum sets containing 1 in F_11*
    p = 11
    mins = []
    for k in range(5, 9):
        best = None
        for rest in itertools.combinations(range(2, p), k - 1):
            if (1 + sum(rest)) % p != 0:
                continue
            elems = (1,) + rest
            # Count permutations starting with 1
            cnt = 0
            def dfs(cur: int, vis: int, used_mask: int, rem: int) -> None:
                nonlocal cnt
                if rem == 1:
                    cnt += 1
                    return
                for i in range(1, k):
                    if (used_mask >> i) & 1:
                        continue
                    ns = (cur + elems[i]) % p
                    if (vis >> ns) & 1:
                        continue
                    dfs(ns, vis | (1 << ns), used_mask | (1 << i), rem - 1)
            dfs(1, (1 << 0) | (1 << 1), 1, k - 1)
            if best is None or cnt < best:
                best = cnt
        need(best is not None and best > 0, f"p=11 k={k}: zero valid orderings")
        mins.append(best)
    need(mins == [12, 14, 120, 274], f"p=11 min_cyc mismatch: {mins}")
    return ", ".join(str(x) for x in mins)


def verify_p11_no_full_rank() -> int:
    # Exhaustively verify every zero-sum subset S in F_11* (1 in S, 5<=|S|<=8) is Q-rank deficient!
    p = 11
    checked = 0
    for k in range(5, 9):
        for rest in itertools.combinations(range(2, p), k - 1):
            if (1 + sum(rest)) % p != 0:
                continue
            S = (1,) + rest
            rows = []
            for mask in range(1, 1 << k):
                tot = 0
                for i in range(k):
                    if (mask >> i) & 1:
                        tot += S[i]
                if tot % p == 0:
                    rows.append([Fraction((mask >> i) & 1) for i in range(k)])
            # Exact Fraction RREF
            r_idx = 0
            for col in range(k):
                piv = None
                for r in range(r_idx, len(rows)):
                    if rows[r][col] != 0:
                        piv = r
                        break
                if piv is None:
                    continue
                rows[r_idx], rows[piv] = rows[piv], rows[r_idx]
                inv = Fraction(1) / rows[r_idx][col]
                rows[r_idx] = [v * inv for v in rows[r_idx]]
                for r in range(r_idx + 1, len(rows)):
                    if rows[r][col] != 0:
                        f = rows[r][col]
                        for c in range(col, k):
                            rows[r][c] -= f * rows[r_idx][c]
                r_idx += 1
            need(r_idx < k, f"p=11 S={S} unexpectedly full Q-rank {r_idx}")
            checked += 1
    return checked


def run_self_test(plant: bool, mode: str) -> None:
    if mode == "collision":
        # Known weak ordering vs planted prefix-sum collision in F_5
        ord_test = [2, 1, 4] if plant else [1, 4, 2]
        check_weak_ordering(5, [1, 2, 4], ord_test, "selftest_collision")
    elif mode == "missing_orbit":
        verify_p_minus_4_witnesses(WITNESS_TSV, drop_one=plant)
    elif mode == "gram_tight":
        verify_gram_bounds(tighten_bound=1 if plant else 0)
    elif mode == "nullstellensatz_gcd":
        verify_nullstellensatz_gcds(plant_bad_prime=plant)
    else:
        raise SystemExit(2)
    print(f"CONTROL_OK {mode}")


def main() -> None:
    args = sys.argv[1:]
    if args and args[0] in ("--self-test", "--control"):
        plant = args[0] == "--self-test"
        mode = args[1] if len(args) > 1 else "collision"
        run_self_test(plant, mode)
        return
    if args == ["--coefficients"]:
        for n, expected in [(9, C9_EXACT), (10, C10_EXACT)]:
            need(compute_nullstellensatz_small(n) == expected, f"coefficient mismatch for n={n}")
        print("Exact coefficient vectors confirmed for n=9,10")
        return
    if args not in ([], ["--emit"]):
        raise SystemExit(2)

    p_count, orbit_count = verify_p_minus_4_witnesses(WITNESS_TSV, drop_one=False)
    sym_checked = verify_symmetric_formula()
    rep_checked = verify_same_size_replacement()
    gram = verify_gram_bounds(tighten_bound=0)
    gcd_seq, g9, g10 = verify_nullstellensatz_gcds(plant_bad_prime=False)
    p11_mins = verify_exact_min_counts_p11()
    p11_rank_checked = verify_p11_no_full_rank()

    results = {
        "p_minus_4_primes": str(p_count),
        "p_minus_4_orbits": str(orbit_count),
        "sym_formula_checked": str(sym_checked),
        "replacement_checked": str(rep_checked),
        "cap23": str(gram["cap23"]),
        "sym_cap22": str(gram["sym_cap22"]),
        "u3_cap23": str(gram["u3_cap23"]),
        "gcd_seq_2_to_10": gcd_seq,
        "gcd_n9": str(g9),
        "gcd_n10": str(g10),
        "p11_min_cyc": p11_mins,
        "p11_rank_def_checked": str(p11_rank_checked),
    }

    inputs = {
        WITNESS_TSV.name: hashlib.sha256(WITNESS_TSV.read_bytes()).hexdigest(),
    }
    manifest = {
        "script": Path(__file__).name,
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "constants": results,
        "inputs": inputs,
    }

    if args == ["--emit"]:
        CONSTANTS_JSON.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    else:
        need(CONSTANTS_JSON.exists(), "missing constants.json")
        stored = json.loads(CONSTANTS_JSON.read_text(encoding="utf-8"))
        need(stored == manifest, "constants.json manifest or input digest mismatch")

    print(f"p_minus_4_u3_orbits: {orbit_count} across {p_count} primes (11..97)")
    print(f"sym_formula_checked: {sym_checked}")
    print(f"replacement_checked: {rep_checked}")
    print(
        f"gram_bounds: cap23={gram['cap23']} ({float(gram['cap23']):.2e}) | "
        f"sym_cap22={gram['sym_cap22']} ({float(gram['sym_cap22']):.2e}) | "
        f"u3_cap23={gram['u3_cap23']} ({float(gram['u3_cap23']):.2e})"
    )
    print(f"nullstellensatz_gcds_2_to_10: {gcd_seq} (n=9: {g9}, n=10: {g10})")
    print(f"p11_exact_min_cyc_k5_to_k8: {p11_mins} (rank_def_checked={p11_rank_checked})")
    print(f"witness_sha256: {inputs[WITNESS_TSV.name]}")


if __name__ == "__main__":
    main()
