"""Arithmetic for the conditional second-moment bound and winding examples."""

import hashlib
import json
import sys
from fractions import Fraction as Q
from itertools import accumulate, combinations, permutations
from math import comb, isqrt
from pathlib import Path


def need(ok, explanation):
    if not ok:
        print("VIOLATION:", explanation, flush=True)
        raise SystemExit(10)


def prime(p):
    return p > 2 and all(p % q for q in range(2, isqrt(p) + 1))


def q(t, d, j):
    return Q(comb(t, j), comb(d, j))


def mean_variance(t, d):
    a, b, c, e = (q(t, d, j) for j in range(1, 5))
    mean = 2*a + (d-1)*b
    pairs = 3*b + 3*(d-2)*c + (comb(d-1, 2)-(d-2))*e
    return mean, mean + 2*pairs - mean*mean


def forced_mean(t, d, r):
    return 1 + 2*r*q(t-r, d-r, 1) + (d-2*r)*q(t-r, d-r, 2)


def small_test():
    for k in (3, 4):
        d = k*(k+1)//2 - 1
        for t in range(k-1, d+1):
            values = {}
            for subset in combinations(range(1, d+1), t):
                pts = (0,) + subset + (d+1,)
                values[frozenset(subset)] = sum(y-x == 1 for x,y in zip(pts, pts[1:]))
            mu = Q(sum(values.values()), len(values))
            var = Q(sum((v-mu)**2 for v in values.values()), len(values))
            need((mu, var) == mean_variance(t, d), "path edge statistics")
            for word in permutations(range(1, k+1)):
                support = frozenset(accumulate(word[:-1]))
                sample = [v for u,v in values.items() if support <= u]
                need(Q(sum(sample), len(sample)) == forced_mean(t, d, k-1), "conditional mean")


def moment_bound(k, p, threshold):
    d = k*(k+1)//2 - 1
    r = k - 1
    m, b = p-2, p//2-1
    need(prime(p) and r <= b < d <= m and k < p//2, "wrong regime")
    mass = first = lower = improved = Q(0)
    for t in range(max(0, b-(m-d)), min(b, d)+1):
        wt = Q(comb(d, t)*comb(m-d, b-t), comb(m, b))
        mass += wt
        if t < r:
            continue
        mu, var = mean_variance(t, d)
        need(var > 0, "degenerate conditional statistic")
        projected = forced_mean(t, d, r)
        a = q(t, d, r)
        first += wt*a
        lower += wt*a*a
        improved += wt*a*a*(1 + (projected-mu)**2/var)
    need(mass == 1 and first == q(b, m, r), "conditioning weights")
    base, result = lower/first**2, improved/first**2
    need(base < 2 and result > threshold, "projection does not reach required lower bound")
    return base, result


def path_witness():
    x = tuple(range(1,13))
    y = (26,24,27,35,22,30,28,31,23,25,29,32)
    word = x + tuple(-v for v in reversed(y))
    need(set(y) == set(range(22,33)) | {35}, "wrong other half")
    need(len({abs(v) for v in word}) == 24 and sum(word) % 127 == 0, "not a skew union")
    need(len({v % 127 for v in accumulate(word)}) == len(word), "glued witness")


def winding(p, steps):
    h = p//2
    need(prime(p) and 0 not in steps and sum(steps) % p == 0, "winding inputs")
    values = {sum((c*x+h) % p - h for x in steps) for c in range(1, p)}
    need(all(v % p == 0 for v in values), "net lift")
    return min(abs(v)//p for v in values)


def winding_examples():
    for p, x in [(59, 5), (83, 4), (107, 4)]:
        squares = {i*i % p for i in range(1,p)}
        triple = {1, x, p-1-x}
        need(triple < squares and len(triple) == 3, "missing zero triple")
        need(winding(p, squares) == 3, "quadratic residues")
        need(winding(p, squares - triple) >= 2, "deleting triple")
        need(winding(p, squares | {p-a for a in triple}) >= 2, "adding opposite triple")
    for p in (59, 83, 107):
        h = p//2
        for a in range(p):
            for b in range(p):
                diff = b-a
                if diff > h:
                    need(a <= h < b, "positive wrap")
                if diff < -h:
                    need(b <= h < a, "negative wrap")


def main():
    if "--plant" in sys.argv:
        moment_bound(12, 127, Q(201, 100))
        raise SystemExit("missed stricter bound")
    if "--self-test" in sys.argv:
        try:
            moment_bound(12, 127, Q(201, 100))
        except SystemExit as exc:
            if exc.code != 10:
                raise
        else:
            raise SystemExit("missed stricter bound")
        moment_bound(12, 127, Q(2))
        print("CONTROL_OK")
        return
    small_test()
    path_witness()
    winding_examples()
    base, result = moment_bound(12, 127, Q(2))
    print("base", base, float(base), "projected", result, float(result))
    print("margin", result-2, float(result-2))
    scale = 10**6
    vals = {"baseline_ceiling": str(-(-base*scale//1)),
            "lower_floor": str(result*scale//1), "scale": str(scale)}
    script = Path(__file__)
    manifest = dict(script=script.name, constants=vals,
                    script_sha256=hashlib.sha256(script.read_bytes()).hexdigest())
    script.with_name("constants.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print("PASS")


if __name__ == "__main__":
    main()
