#!/usr/bin/env python3
"""Erdos problem #475: second, independent checker (cross-check of graham_475.c).

Check all nonempty subsets directly with a memoized search. This asks for
the stronger condition of no zero before the end. The literal test below
compares nonempty prefix sums only.

Usage: python3 graham_475_crosscheck.py PMAX
"""
import sys


def valid_literal(p, order):
    s = 0
    seen = set()
    for a in order:
        s = (s + a) % p
        if s in seen:
            return False
        seen.add(s)
    return True


def has_valid_ordering(p, A):
    A = list(A)
    t = len(A)
    memo = {}

    def go2(rem, s, hist):
        if not rem:
            return True
        key = (rem, s, hist)
        if key in memo:
            return memo[key]
        res = False
        for i in range(t):
            if rem >> i & 1:
                ns = (s + A[i]) % p
                last = rem == 1 << i
                # a partial sum may repeat an earlier one only if it is the final one and equals 0
                if (hist >> ns & 1 and not (ns == 0 and last)) or (ns == 0 and not last):
                    continue
                if go2(rem ^ (1 << i), ns, hist | (1 << ns)):
                    res = True
                    break
        memo[key] = res
        return res

    return go2((1 << t) - 1, 0, 1)


def main():
    if sys.argv[1:] in (["--plant"], ["--control"]):
        if not valid_literal(5, [2, 1, 4] if sys.argv[1] == "--plant" else [1, 4, 2]):
            print("VIOLATION: duplicate prefix")
            raise SystemExit(10)
        print("CONTROL_OK")
        return
    pmax = int(sys.argv[1]) if len(sys.argv) > 1 else 13
    for p in [q for q in range(2, pmax + 1) if all(q % d for d in range(2, q))]:
        n_ok = 0
        n_all = 0
        for mask in range(1, 1 << (p - 1)):
            A = [a for a in range(1, p) if mask >> (a - 1) & 1]
            n_all += 1
            if has_valid_ordering(p, A):
                n_ok += 1
            else:
                print("NO VALID ORDERING: p=%d A=%s" % (p, A))
        if n_all != n_ok:
            raise SystemExit(10)
        print(f"p={p} subsets={n_all} with valid ordering")


if __name__ == "__main__":
    main()
