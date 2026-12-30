#!/usr/bin/env python3
"""Deterministic Gate-0 verifier for Erdős #475, campaign 22.

Independently verifies in exact integer/rational arithmetic (pure Python stdlib):
  1. All 19 selected witness orderings across p in {29,37,43,53..127}
     from witnesses.json.
  2. P1 split-edge induction refutation witnesses (1-transposition failure at p=19
     and 2-transposition failure at p=37).
  3. P2 defect-<=1 adjacent-swap BFS closed-bad-component witnesses (p=29 comp_size=8;
     p=101 t=p-8 comp_size=42; p=101 t=p-6 comp_size=90) with zero defect-0 exits.
  4. P4 cyclic-shuffle UNSAT witnesses (m=5, m=7, and nonsymmetric individually-skew
     m=12 at p=53, 59) plus restricted double-cut failure at p=19 (6,7).
  5. P5 exact rational second-moment barrier at p=127, k=12 (X={1..12}):
     E[N^2]/(E N)^2 >= 2.008618 (exact Fraction arithmetic).
  6. P7 exterior-algebra checks: exact k=4 skew support count (11 > 10) on
     p=19 X=[1,10,11,17], plus F_2 exterior rank
     >= 1,717 (d=14) and >= 3,218 (d=15) on p=23 X={1,2,-3,4,5,-6,7,-9}.

Usage:
  python3 verify_475_camp22.py [--write-constants]
  python3 verify_475_camp22.py --self-test
"""

from __future__ import annotations

from collections import deque
from fractions import Fraction
import hashlib
import itertools
import json
from math import comb
import os
import sys

VIOLATION_EXIT = 10
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
WAVE1_JSON = os.path.join(SCRIPT_DIR, "witnesses.json")
CONSTANTS_JSON = os.path.join(SCRIPT_DIR, "constants.json")


def is_valid_ordering(p: int, A: list[int], order: list[int]) -> bool:
    """Exact check of Erdos475.IsValidOrdering(p, A, order) (positive-length prefix sums)."""
    if len(A) != len(order):
        return False
    set_A = set(A)
    if len(set_A) != len(A) or 0 in set_A:
        return False
    if set(order) != set_A:
        return False
    seen = 0
    cur = 0
    for x in order:
        if x <= 0 or x >= p:
            return False
        cur = (cur + x) % p
        bit = 1 << cur
        if seen & bit:
            return False
        seen |= bit
    return True


def verify_wave1_json(entries: list[dict]) -> int:
    primes = [29, 37, 43] + [n for n in range(53, 128) if all(n % d for d in range(2, n))]
    if [row["p"] for row in entries] != primes:
        raise ValueError("Unexpected prime list")
    for row in entries:
        p, A = row["p"], row["A"]
        if len(A) != row["t"] or sum(A) % p != row["sum_mod_p"]:
            raise ValueError(f"Witness metadata mismatch for p={p}")
        if not is_valid_ordering(p, A, row["witness_order"]):
            raise ValueError(f"Invalid witness ordering for p={p}")
    return len(entries)


def _any_1_swap_valid(p: int, W: list[int]) -> bool:
    """Exact bitmask check whether 0 or 1 arbitrary transposition on W gives a valid cyclic word."""
    t = len(W)
    p_mask = (1 << p) - 1
    s = []
    cur = 0
    seen = 0
    ok0 = True
    for x in W:
        cur = (cur + x) % p
        s.append(cur)
        b = 1 << cur
        if seen & b:
            ok0 = False
        seen |= b
    if ok0:
        return True
    pref_m = [0] * (t + 1)
    pref_ok = [True] * (t + 1)
    for idx in range(t):
        b = 1 << s[idx]
        pref_ok[idx + 1] = pref_ok[idx] and not (pref_m[idx] & b)
        pref_m[idx + 1] = pref_m[idx] | b
    suff_m = [0] * (t + 1)
    suff_ok = [True] * (t + 1)
    for idx in range(t - 1, -1, -1):
        b = 1 << s[idx]
        suff_ok[idx] = suff_ok[idx + 1] and not (suff_m[idx + 1] & b)
        suff_m[idx] = suff_m[idx + 1] | b
    for i in range(t - 1):
        if not pref_ok[i]:
            break
        in_m = 0
        for j in range(i + 1, t):
            b = 1 << s[j - 1]
            if in_m & b:
                break
            in_m |= b
            if not suff_ok[j]:
                continue
            if pref_m[i] & suff_m[j]:
                continue
            out_m = pref_m[i] | suff_m[j]
            d = (W[j] - W[i]) % p
            sh = ((in_m << d) | (in_m >> (p - d))) & p_mask if d else in_m
            if (out_m & sh) == 0:
                return True
    return False


def verify_p1_witness(p: int, B_order: list[int], c: int, a: int, b: int, max_trans: int) -> bool:
    """Return True iff splitting c -> (a,b) or (b,a) has ZERO valid words within <= max_trans swaps."""
    if not is_valid_ordering(p, B_order, B_order):
        return False
    if sum(B_order) % p != 0 or B_order[0] != c or (a + b) % p != c:
        return False
    if a in B_order or b in B_order or a == b or a <= 0 or b <= 0:
        return False
    W1 = [a, b] + B_order[1:]
    W2 = [b, a] + B_order[1:]
    for W0 in (W1, W2):
        if max_trans == 1:
            if _any_1_swap_valid(p, W0):
                return False
        elif max_trans == 2:
            if _any_1_swap_valid(p, W0):
                return False
            t = len(W0)
            W = list(W0)
            for i in range(t - 1):
                for j in range(i + 1, t):
                    W[i], W[j] = W[j], W[i]
                    if _any_1_swap_valid(p, W):
                        return False
                    W[i], W[j] = W[j], W[i]
        else:
            raise ValueError("Unsupported max_trans")
    return True


def verify_p2_closed_bad_component(p: int, B_order: list[int], c: int, a: int, b: int) -> int:
    """Run exact defect-<=1 adjacent-swap BFS; return exact component size if 0 valid exits, else -1."""
    if not is_valid_ordering(p, B_order, B_order):
        return -1
    if sum(B_order) % p != 0 or B_order[0] != c or (a + b) % p != c:
        return -1
    if a in B_order or b in B_order or a == b:
        return -1
    W1 = [a, b] + B_order[1:]
    W2 = [b, a] + B_order[1:]
    n = len(W1)
    mval = min(W1)

    def canon(w: list[int]) -> tuple[int, ...]:
        idx = w.index(mval)
        return tuple(w[idx:] + w[:idx])

    def compute_vertices(w: list[int]) -> tuple[list[int], int, int, int]:
        V = [0] * n
        first_pos = {}
        cur = 0
        dup1 = -1
        dup2 = -1
        occ = 0
        for idx, x in enumerate(w):
            cur = (cur + x) % p
            V[idx] = cur
            occ |= (1 << cur)
            if cur in first_pos:
                dup1 = first_pos[cur]
                dup2 = idx
            else:
                first_pos[cur] = idx
        return V, occ, dup1, dup2

    k1 = canon(W1)
    k2 = canon(W2)
    vis = {k1}
    q = deque([k1])
    while q:
        w = list(q.popleft())
        V, occ, dup1, dup2 = compute_vertices(w)
        if dup1 < 0:
            return -1
        for i in range(n):
            nxt_i = 0 if i + 1 == n else i + 1
            prv_i = n - 1 if i == 0 else i - 1
            new_v = (V[prv_i] + V[nxt_i] - V[i]) % p
            is_dup = (i == dup1 or i == dup2)
            new_empty = ((occ >> new_v) & 1) == 0
            if is_dup and new_empty:
                return -1
            if is_dup or new_empty:
                w[i], w[nxt_i] = w[nxt_i], w[i]
                cw = canon(w)
                if cw not in vis:
                    vis.add(cw)
                    q.append(cw)
                w[i], w[nxt_i] = w[nxt_i], w[i]
    if k2 not in vis:
        return -1
    return len(vis)


def verify_p4_no_cyclic_shuffle(p: int, C_raw: list[int], D_raw: list[int]) -> bool:
    """Return True iff disjoint zero-sum valid cycles C, D have ZERO valid cyclic shuffles (all orientations)."""
    C = [x % p for x in C_raw]
    D = [x % p for x in D_raw]
    m, n = len(C), len(D)
    if not is_valid_ordering(p, C, C) or not is_valid_ordering(p, D, D):
        return False
    if sum(C) % p != 0 or sum(D) % p != 0 or not set(C).isdisjoint(set(D)):
        return False
    sc = [0]
    for x in C:
        sc.append((sc[-1] + x) % p)
    for d_rev in (False, True):
        d_base = list(reversed(D)) if d_rev else list(D)
        for rot in range(n):
            d_seq = d_base[rot:] + d_base[:rot]
            sd = [0]
            for x in d_seq:
                sd.append((sd[-1] + x) % p)
            g = [[(sc[i] + sd[j]) % p for j in range(n + 1)] for i in range(m + 1)]
            if g[1][0] == 0:
                continue
            init_m = 1 | (1 << g[1][0])
            stack = [(1, 0, init_m)]
            while stack:
                i, j, mask = stack.pop()
                if i < m:
                    ni = i + 1
                    if ni == m and j == n:
                        return False
                    b = 1 << g[ni][j]
                    if not (mask & b):
                        stack.append((ni, j, mask | b))
                if j < n:
                    nj = j + 1
                    if i == m and nj == n:
                        return False
                    b = 1 << g[i][nj]
                    if not (mask & b):
                        stack.append((i, nj, mask | b))
    return True


def verify_p4_rdc_fails(p: int, C: list[int], D: list[int]) -> bool:
    """Return True iff restricted double-cut (c_rem + d_rem + [c_last, d_last]) fails over all rotations/reversals."""
    if not is_valid_ordering(p, C, C) or not is_valid_ordering(p, D, D):
        return False
    m, n = len(C), len(D)
    A = C + D
    for c_rev in (False, True):
        cb = list(reversed(C)) if c_rev else list(C)
        for d_rev in (False, True):
            db = list(reversed(D)) if d_rev else list(D)
            for rc in range(m):
                cc = cb[rc:] + cb[:rc]
                c_rem, c_last = cc[:-1], cc[-1]
                for rd in range(n):
                    dd = db[rd:] + db[:rd]
                    d_rem, d_last = dd[:-1], dd[-1]
                    if is_valid_ordering(p, A, c_rem + d_rem + [c_last, d_last]):
                        return False
    return True


def compute_p5_moment_barrier_p127_k12() -> tuple[Fraction, Fraction]:
    """Exact rational lower bound on E[N^2]/(E N)^2 for X={1..12} mod 127 (t alone, and t + E_1)."""
    p = 127
    h = (p - 1) // 2
    n_draw = h - 1
    N_tot = p - 2
    d = 77
    r = 11
    q11 = Fraction(comb(n_draw, r), comb(N_tot, r))
    tot_comb = comb(N_tot, n_draw)

    def e1_moments(t: int) -> tuple[Fraction, Fraction]:
        def pk(k: int) -> Fraction:
            return Fraction(comb(t, k), comb(d, k)) if t >= k else Fraction(0)
        mean = 2 * pk(1) + 76 * pk(2)
        m2 = 2 * pk(1) + 82 * pk(2) + 450 * pk(3) + 5550 * pk(4)
        return mean, m2 - mean * mean

    lb_t = Fraction(0)
    lb_t_e1 = Fraction(0)
    for t in range(max(0, n_draw - (N_tot - d)), min(d, n_draw) + 1):
        pt = Fraction(comb(d, t) * comb(N_tot - d, n_draw - t), tot_comb)
        en_t = Fraction(comb(t, r), comb(d, r)) / q11 if t >= r else Fraction(0)
        lb_t += pt * en_t * en_t
        if t >= r:
            me1, ve1 = e1_moments(t)
            me1_cond = Fraction(1) + Fraction(22 * (t - 11), 66) + Fraction(55 * (t - 11) * (t - 12), 66 * 65)
            cov = en_t * (me1_cond - me1)
            extra = (cov * cov / ve1) if ve1 > 0 else Fraction(0)
            lb_t_e1 += pt * (en_t * en_t + extra)
    return lb_t, lb_t_e1


def compute_p7_supports(p: int, X: list[int]) -> list[int]:
    """Exact bitmask list of all distinct interior (k-1)-element supports of valid 0->T paths on X."""
    k = len(X)
    T = sum(X) % p
    forb = 1 | (1 << T)
    full_idx = (1 << k) - 1
    layers = {(0, 0): 0}
    for _ in range(k - 1):
        nxt = {}
        for (um, vm), cur in layers.items():
            rem = full_idx ^ um
            while rem:
                lsb = rem & -rem
                idx = lsb.bit_length() - 1
                rem ^= lsb
                ns = (cur + X[idx]) % p
                b = 1 << ns
                if (vm | forb) & b:
                    continue
                nxt[(um | lsb, vm | b)] = ns
        layers = nxt
    return sorted({vm for (_, vm) in layers.keys()})


def verify_p7_f2_rank(p: int, X: list[int], d: int, extra_masks: list[int], target: int, sups: list[int] | None = None) -> tuple[int, int]:
    """Exact F_2 exterior rank lower bound (stopping upon reaching target). Returns (n_supports, rank)."""
    r = len(X) - 1
    if sups is None:
        sups = compute_p7_supports(p, X)
    vec = {v: (1 << (v - 2)) for v in range(2, d + 2)}
    for idx, v in enumerate(range(d + 2, p)):
        vec[v] = extra_masks[idx]

    comb_to_bit = {}
    for idx, ctuple in enumerate(itertools.combinations(range(d), r)):
        m = 0
        for c in ctuple:
            m |= (1 << c)
        comb_to_bit[m] = idx

    def f2_indep(rows: list[int]) -> bool:
        piv = []
        for x in rows:
            for b in piv:
                if (x ^ b) < x:
                    x ^= b
            if x == 0:
                return False
            piv.append(x)
        return True

    basis: dict[int, int] = {}
    rank = 0
    full_d = (1 << d) - 1
    extra_hi_mask = ((1 << p) - 1) ^ ((1 << (d + 2)) - 1)
    ordered_sups = sorted(sups, key=lambda vm: bin(vm & extra_hi_mask).count("1"))
    for vm in ordered_sups:
        coord_mask = 0
        extras = []
        m = vm
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            if v <= d + 1:
                coord_mask |= vec[v]
            else:
                extras.append(vec[v])
        ne = len(extras)
        inv_c = full_d ^ coord_mask
        proj = [e & inv_c for e in extras]
        if not f2_indep(proj):
            continue
        plucker = 0
        if ne == 0:
            plucker = 1 << comb_to_bit[coord_mask]
        else:
            avail = [c for c in range(d) if (inv_c >> c) & 1]
            for cols in itertools.combinations(avail, ne):
                ok = True
                piv = []
                for er in proj:
                    packed = 0
                    for bi, c in enumerate(cols):
                        if (er >> c) & 1:
                            packed |= (1 << bi)
                    for b in piv:
                        if (packed ^ b) < packed:
                            packed ^= b
                    if packed == 0:
                        ok = False
                        break
                    piv.append(packed)
                if ok:
                    cm = coord_mask
                    for c in cols:
                        cm |= (1 << c)
                    plucker |= (1 << comb_to_bit[cm])
        x = plucker
        while x:
            lsb = x & -x
            if lsb in basis:
                x ^= basis[lsb]
            else:
                basis[lsb] = x
                rank += 1
                break
        if rank >= target:
            return len(sups), rank
    return len(sups), rank


def run_all_checks(
    wave1_data: list[dict],
    p5_barrier_threshold: Fraction = Fraction(2, 1),
    p7_d14_target: int = 1717,
    p7_d15_target: int = 3218,
    write_constants: bool = False,
) -> dict:
    """Execute all deterministic checks; raise SystemExit(10) with VIOLATION: on any failure."""
    # 1. Wave 1
    try:
        w1 = verify_wave1_json(wave1_data)
    except ValueError as exc:
        print(f"VIOLATION: wave1 check failed: {exc}")
        raise SystemExit(VIOLATION_EXIT)

    # 2. P1 witnesses
    p1_w19 = [5, 11, 12, 4, 13, 16, 10, 6, 7, 14, 18, 17]
    if not verify_p1_witness(19, p1_w19, 5, 2, 3, max_trans=1):
        print("VIOLATION: P1 p=19 1-transposition refutation witness failed")
        raise SystemExit(VIOLATION_EXIT)
    p1_w37 = [7, 27, 28, 16, 9, 30, 23, 24, 4, 6, 2, 26, 21, 13, 17, 14, 32, 8, 1, 11, 29, 20, 35, 31, 5, 15, 12, 34, 18]
    if not verify_p1_witness(37, p1_w37, 7, 19, 25, max_trans=2):
        print("VIOLATION: P1 p=37 2-transposition refutation witness failed")
        raise SystemExit(VIOLATION_EXIT)

    # 3. P2 closed bad component witnesses
    p2_29 = [3, 19, 9, 28, 7, 17, 1, 13, 11, 27, 21, 12, 10, 20, 4, 16, 5, 22, 23, 2, 18, 14, 6, 25, 15]
    c29 = verify_p2_closed_bad_component(29, p2_29, 3, 8, 24)
    if c29 != 8:
        print(f"VIOLATION: P2 p=29 closed component expected 8, got {c29}")
        raise SystemExit(VIOLATION_EXIT)

    p2_101_92 = [26, 15, 34, 35, 54, 9, 1, 4, 43, 45, 22, 67, 48, 21, 19, 32, 77, 62, 96, 31, 60, 44, 47, 65, 49, 18, 71, 90, 73, 5, 86, 72, 3, 88, 61, 100, 66, 74, 75, 59, 41, 92, 81, 51, 11, 12, 82, 37, 13, 24, 50, 95, 78, 17, 16, 29, 89, 69, 6, 93, 39, 38, 7, 68, 64, 36, 63, 46, 25, 79, 97, 42, 40, 94, 98, 27, 20, 52, 23, 30, 10, 57, 85, 83, 84, 80, 2, 87, 58, 53, 70, 56]
    c101_92 = verify_p2_closed_bad_component(101, p2_101_92, 26, 28, 99)
    if c101_92 != 42:
        print(f"VIOLATION: P2 p=101 k=92 closed component expected 42, got {c101_92}")
        raise SystemExit(VIOLATION_EXIT)

    p2_101_94 = [48, 59, 28, 64, 2, 36, 68, 12, 98, 4, 62, 84, 66, 95, 63, 46, 18, 74, 87, 88, 90, 21, 67, 96, 26, 38, 57, 30, 9, 78, 80, 15, 16, 20, 42, 5, 72, 3, 37, 22, 29, 1, 27, 53, 13, 65, 54, 7, 89, 81, 44, 86, 93, 24, 92, 73, 23, 35, 85, 79, 6, 76, 43, 82, 41, 49, 32, 19, 71, 97, 99, 51, 75, 56, 52, 83, 33, 47, 17, 11, 34, 91, 14, 94, 61, 70, 39, 55, 100, 58, 31, 77, 45, 60]
    c101_94 = verify_p2_closed_bad_component(101, p2_101_94, 48, 8, 40)
    if c101_94 != 90:
        print(f"VIOLATION: P2 p=101 k=94 closed component expected 90, got {c101_94}")
        raise SystemExit(VIOLATION_EXIT)

    # 4. P4 cyclic-shuffle UNSAT + RDC refutation
    for pp in (19, 23, 53):
        if not verify_p4_no_cyclic_shuffle(pp, [6, -4, 2, -1, -3], [3, 1, -2, 4, -6]):
            print(f"VIOLATION: P4 Pair1 unexpectedly had shuffle mod {pp}")
            raise SystemExit(VIOLATION_EXIT)
        if not verify_p4_no_cyclic_shuffle(pp, [7, -6, 1, 4, -3, 2, -5], [5, -2, 3, -4, -1, 6, -7]):
            print(f"VIOLATION: P4 Pair2 unexpectedly had shuffle mod {pp}")
            raise SystemExit(VIOLATION_EXIT)
    for pp in (53, 59):
        if not verify_p4_no_cyclic_shuffle(
            pp,
            [12, -11, 10, -9, 8, -7, 6, -3, 2, -4, 1, -5],
            [5, -1, 4, -2, 3, -6, 7, -8, 9, -13, 14, -12],
        ):
            print(f"VIOLATION: P4 m=12 nonsymmetric pair unexpectedly had shuffle mod {pp}")
            raise SystemExit(VIOLATION_EXIT)
    if not verify_p4_rdc_fails(19, [7, 11, 3, 10, 2, 5], [6, 8, 15, 12, 4, 13, 18]):
        print("VIOLATION: P4 p=19 restricted double-cut witness unexpectedly succeeded")
        raise SystemExit(VIOLATION_EXIT)

    # 5. P5 exact rational second-moment barrier
    lb_t, lb_t_e1 = compute_p5_moment_barrier_p127_k12()
    if lb_t_e1 <= p5_barrier_threshold:
        print(
            f"VIOLATION: P5 moment barrier {float(lb_t_e1):.6f} ({lb_t_e1.numerator}/{lb_t_e1.denominator}) "
            f"<= threshold {float(p5_barrier_threshold):.6f}"
        )
        raise SystemExit(VIOLATION_EXIT)
    # Cross-check integer-scaled bound: floor(lb_t_e1 * 10^6) == 2008618
    scaled_lb = (lb_t_e1.numerator * 1_000_000) // lb_t_e1.denominator
    if scaled_lb != 2008618:
        print(f"VIOLATION: P5 scaled barrier expected 2008618, got {scaled_lb}")
        raise SystemExit(VIOLATION_EXIT)

    # 6. P7 exterior-algebra checks
    sups_k4 = compute_p7_supports(19, [1, 10, 11, 17])
    if len(sups_k4) != 11:
        print(f"VIOLATION: P7 p=19 k=4 supports expected 11, got {len(sups_k4)}")
        raise SystemExit(VIOLATION_EXIT)

    X_p23_k8 = sorted([x % 23 for x in [1, 2, -3, 4, 5, -6, 7, -9]])
    sups_p23_k8 = compute_p7_supports(23, X_p23_k8)
    ns14, r14 = verify_p7_f2_rank(23, X_p23_k8, 14, [12817, 8301, 3118, 12101, 6417, 14339, 12273], p7_d14_target, sups=sups_p23_k8)
    if ns14 != 6887 or r14 < p7_d14_target:
        print(f"VIOLATION: P7 d=14 F2 rank failed (supports={ns14}, rank={r14} < {p7_d14_target})")
        raise SystemExit(VIOLATION_EXIT)

    ns15, r15 = verify_p7_f2_rank(23, X_p23_k8, 15, [12817, 8301, 19502, 28485, 6417, 30723], p7_d15_target, sups=sups_p23_k8)
    if ns15 != 6887 or r15 < p7_d15_target:
        print(f"VIOLATION: P7 d=15 F2 rank failed (supports={ns15}, rank={r15} < {p7_d15_target})")
        raise SystemExit(VIOLATION_EXIT)

    constants = {
        "WAVE1_PRIMES": str(w1),
        "P2_COMP_P29": str(c29),
        "P2_COMP_P101_T93": str(c101_92),
        "P2_COMP_P101_T95": str(c101_94),
        "P5_MOMENT_BARRIER_T": f"{float(lb_t):.6f}",
        "P5_MOMENT_BARRIER_TE1": f"{float(lb_t_e1):.6f}",
        "P7_K4_SUPPORTS": str(len(sups_k4)),
        "P7_P23_K8_SUPPORTS": str(ns14),
        "P7_P23_D14_F2_RANK": str(r14),
        "P7_P23_D15_F2_RANK": str(r15),
    }

    if write_constants:
        with open(os.path.abspath(__file__), "rb") as sf:
            script_sha = hashlib.sha256(sf.read()).hexdigest()
        payload = {
            "script": os.path.basename(__file__),
            "script_sha256": script_sha,
            "constants": constants,
        }
        with open(CONSTANTS_JSON, "w", encoding="utf-8") as cf:
            json.dump(payload, cf, indent=2, sort_keys=True)
            cf.write("\n")

    print(
        f"PASS: {w1} selected witnesses; "
        f"P1(p=19 1-swap, p=37 2-swap); P2(comp={c29},{c101_92},{c101_94}); "
        f"P4(m=5,7,12 UNSAT + RDC fail); "
        f"P5(barrier={float(lb_t_e1):.6f}, scaled={scaled_lb}); "
        f"P7(k4={len(sups_k4)}, p23_k8={ns14}, F2_rank>={r14}/{r15})"
    )
    return constants


def run_self_test() -> int:
    """Direction-aware planted-violation + restored-control self-test calling real run_all_checks()."""
    with open(WAVE1_JSON, "r", encoding="utf-8") as f:
        base_data = json.load(f)

    # Planted violation 1: tighten P5 barrier threshold above 2.008618 (direction-aware)
    caught_p5 = False
    try:
        run_all_checks(base_data, p5_barrier_threshold=Fraction(201, 100), write_constants=False)
    except SystemExit as exc:
        if exc.code == VIOLATION_EXIT:
            caught_p5 = True
        else:
            print(f"SELF-TEST ERROR: unexpected exit code {exc.code} on P5 planted violation")
            return 1
    if not caught_p5:
        print("SELF-TEST ERROR: P5 planted violation did not fail!")
        return 1

    # Planted violation 2: corrupt one Wave-1 witness ordering by duplicating an element
    bad_data = json.loads(json.dumps(base_data))
    w0 = bad_data[0]["witness_order"]
    w0[0] = w0[1]  # duplicate element violates Nodup / set equality
    caught_w1 = False
    try:
        run_all_checks(bad_data, write_constants=False)
    except SystemExit as exc:
        if exc.code == VIOLATION_EXIT:
            caught_w1 = True
        else:
            print(f"SELF-TEST ERROR: unexpected exit code {exc.code} on Wave-1 planted violation")
            return 1
    if not caught_w1:
        print("SELF-TEST ERROR: Wave-1 planted violation did not fail!")
        return 1

    # Positive control: restore real data and threshold -> must pass cleanly!
    run_all_checks(base_data, write_constants=False)
    print("CONTROL_OK")
    return 0


def main() -> int:
    if "--self-test" in sys.argv:
        return run_self_test()
    write_const = "--write-constants" in sys.argv
    with open(WAVE1_JSON, "r", encoding="utf-8") as f:
        data = json.load(f)
    run_all_checks(data, write_constants=write_const)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
