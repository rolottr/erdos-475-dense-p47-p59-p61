#!/usr/bin/env python3
"""Replay the bounded Graham search and stress-test the structural reduction."""
import json
import sys
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import accumulate, combinations, permutations
from math import factorial, gcd, isqrt, prod
from pathlib import Path

BASE = Path(__file__).resolve().parent


def need(ok, message):
    if not ok:
        print("VIOLATION:", message)
        raise SystemExit(10)


def primes(lo, hi):
    return [p for p in range(lo, hi + 1) if all(p % i for i in range(2, isqrt(p) + 1))]


def subsets(seq):
    for k in range(len(seq) + 1):
        yield from combinations(seq, k)


def check_order(p, elements, order, strong=False):
    need(tuple(sorted(order)) == elements, "wrong permutation")
    sums = [s % p for s in accumulate(order)]
    need(len(set(sums)) == len(sums), "repeated positive prefix")
    if strong:
        need(0 not in sums[:-1], "early return to zero")


def cases(p):
    domain = range(1, p)
    paired = sorted(domain, key=lambda x: (min(x, p-x), x))
    squares = sorted(domain, key=lambda x: (x*x % p, x))
    initial = {tuple(sorted(seq[:k])) for k in range(13, p) for seq in (domain, paired, squares)}
    coset = set()
    for h in (6, 8):
        if p < 41 or (p-1) % h:
            continue
        subgroup = {pow(x, h, p) for x in domain}
        blocks = {frozenset(x*y % p for x in subgroup) for y in domain}
        need(len(blocks) == h and set.union(set(), *blocks) == set(domain), "coset partition")
        for rest in combinations(blocks - {frozenset(subgroup)}, h//2 - 1):
            union = subgroup.union(*rest)
            for u in union - {1}:
                a = union - {1, u}
                b = {x * pow(u, -1, p) % p for x in a}
                coset.add(min(tuple(sorted(a)), tuple(sorted(b))))
    return initial, coset


def replay(file, small=False, echo=False):
    expected = []
    counts = {}
    for p in (primes(2, 7) if small else primes(17, 97)):
        if small:
            family = set(subsets(range(1, p)))
        else:
            initial, cosets = cases(p)
            family = initial | cosets
            counts[p] = [len(initial), len(cosets), len(family)]
        expected.extend((p, a) for a in sorted(family))
    rows = file.read_text().splitlines()
    need(len(expected) == len(rows), "witness count")
    for (p, a), row in zip(expected, rows):
        fields = row.split("\t")
        order = tuple(int(s) for s in fields[2].split(",") if s)
        check_order(p, a, order)
        if small:
            need(any(len({sum(t[:i]) % p for i in range(1, len(t)+1)}) == len(a)
                     for t in permutations(a)), "reference feasibility")
        canonical = "\t".join((str(p), "".join(f"{x}," for x in a),
                               "".join(f"{x}," for x in order), "PERM_OK", "SUMS_OK"))
        need(row == canonical, "canonical order or coverage")
        if echo:
            print(canonical)
    return counts


def zero_rows(p, a):
    # Complements are redundant once the total row is included.
    n = len(a)
    rows = [(1,)*n]
    for size in range(2, n//2+1):
        for subset in combinations(a, size):
            if not sum(subset) % p:
                rows.append(tuple(int(x in subset) for x in a))
    return rows


def linear_certificate(rows, n, p):
    """Integer row echelon, tracking independent originals and one Q-kernel vector."""
    basis, original, mod = {}, [], {}
    for row in rows:
        # All rows annihilate the (possibly projected) nonzero residue column mod p.
        if len(basis) == n and len(mod) == n-1:
            break
        a = list(row)
        b = list(row)
        for i in range(n):
            if a[i]:
                if i not in basis:
                    basis[i] = a
                    original.append(row)
                    break
                x, y = a[i], basis[i]
                a = [y[i]*v - x*w for v, w in zip(a, y)]
        for i in range(n):
            if b[i] % p:
                if i not in mod:
                    mod[i] = b
                    break
                x, y = b[i], mod[i]
                b = [(y[i]*v - x*w) % p for v, w in zip(b, y)]
    d = n - len(mod)
    need(d >= 1, "modular nullity")
    if len(basis) == n:
        return original, d, None
    h = [Fraction(int(i not in basis)) for i in range(n)]
    for i, row in sorted(basis.items(), reverse=True):
        h[i] = -sum(x*y for x, y in zip(row, h)) / row[i]
    scale = 1
    for x in h:
        scale *= x.denominator
    return original, d, tuple(int(x*scale) for x in h)


def determinant(rows):
    a = [list(row) for row in rows]
    prev, sign = 1, 1
    for i in range(len(a)-1):
        j = next((r for r in range(i, len(a)) if a[r][i]), None)
        if j is None:
            return 0
        if j != i:
            a[i], a[j] = a[j], a[i]
            sign *= -1
        pivot = a[i][i]
        for j in range(i+1, len(a)):
            for k in range(i+1, len(a)):
                x = pivot*a[j][k] - a[j][i]*a[i][k]
                need(x % prev == 0, "non-integral elimination")
                a[j][k] = x // prev
        prev = pivot
    return sign*a[-1][-1]


def height_order(p, a, height, central):
    h = dict(zip(a, height))
    left = [x for x in a if h[x] > 0]
    right = [x for x in a if h[x] < 0]
    need(bool(left and right) and sum(height) == 0, "invalid height")
    z = tuple(x for x in a if h[x] == 0)
    check_order(p, z, central)
    first, middle = central[:1], central[1:]
    # The tips are the vertices immediately before and after the remaining word.
    lo, hi = sum(first), 0
    lout, rout = [], []
    while left or right:
        peel_left = sum(h[x] for x in left) >= -sum(h[x] for x in right)
        side = left if peel_left else right
        x = next((x for x in side if (lo+x-hi) % p), None)
        if x is None:
            need(len(left)+len(right) == 1 and not middle, "stuck peeling")
            x = side[0]
        side.remove(x)
        if peel_left:
            lo = (lo+x) % p
            lout.append(x)
        else:
            hi = (hi-x) % p
            rout.append(x)
    order = first + tuple(lout) + middle + tuple(reversed(rout))
    check_order(p, a, order, strong=True)
    return order


def bounds(p, n, u, d, det, sizes=None):
    need(det != 0 and det % p**d == 0, "missing prime power")
    need(det*det*4**(n-1) <= n**n, "ordinary determinant bound")
    if sizes:
        x, y, z = sizes
        need(min(sizes) >= 1 and x+y+z == n-1, "cut sizes")
        need(det*det*4**(n-1) <= 16*(x*y + x*z + y*z + x*y*z)*n**(n-3),
             "two-cut determinant bound")
    if u:
        k = (n+u)//2
        need(p**(2*d)*4**(u-1) <= u*k**(k-1), "opposite-pair bound")


def rotate(t, x):
    i = t.index(x)
    return t[i:] + t[:i]


def check_projection(p, a, rows, d):
    pairs = [(i, a.index(p-x)) for i, x in enumerate(a) if 2*x < p and p-x in a]
    single = [i for i, x in enumerate(a) if p-x not in a]
    m, u = len(pairs) + len(single), len(single)
    reduced = [tuple(r[i]-r[j] for i, j in pairs) + tuple(r[i] for i in single)
               for r in rows]
    basis, nullity, kernel = linear_certificate(reduced, m, p)
    need(kernel is None and d == nullity, "opposite-pair projection ranks")
    det = determinant(basis)
    need(det and det % p**d == 0, "projected divisibility")
    signed = [basis[0]] + [r[:m-u] + tuple(2*v-1 for v in r[m-u:]) for r in basis[1:]]
    scaled = determinant(signed)
    need(scaled == det * 2**(u-1) and scaled**2 <= u*m**(m-1), "projected volume")


def split(p, a, b, compressed):
    """Try both orders across a merged edge. Recover intersecting cuts on failure."""
    tail = rotate(compressed, (a+b) % p)[1:]
    vertices = [0] + [v % p for v in accumulate(tail)]
    for x, y in ((a, b), (b, a)):
        if (-y) % p not in vertices:
            return (x, y) + tail, None
    if vertices.index(-a % p) > vertices.index(-b % p):
        a, b = b, a
    i, j = vertices.index(-a % p), vertices.index(-b % p)
    f = set(tail[:i]) | {a}
    g = set(tail[j:]) | {a}
    need(0 < i < j < len(tail) and f & g == {a}, "bad split cuts")
    need(sum(f) % p == sum(g) % p == 0, "split sums")
    return None, (f, g)


def symmetric(p, a):
    half = sorted((x for x in a if 2*x < p), reverse=True)
    out = tuple((x if i % 2 == 0 else p-x) for i, x in enumerate(half))
    return out + (p-out[0],) + tuple(p-x for x in reversed(out[1:]))


@lru_cache(maxsize=16384)
def normalized(p, a):
    return min((tuple(sorted(x*t % p for x in a)), y)
               for y in a for t in (pow(y, -1, p),))


def run_field(p, counts):
    def order(a):
        if len(a) < 2:
            return a
        s = sum(a) % p
        if s:
            # F_p^* with one element removed is handled by dropping a cycle edge.
            for x in a:
                y = (x-s) % p
                if y and y not in a:
                    b = tuple(sorted(set(a) - {x} | {y}))
                    return (x,) + rotate(order(b), y)[1:]
            need(len(a) == p-2, "replacement exception")
            return rotate(order(tuple(range(1, p))), -s % p)[1:]
        rep, scale = normalized(p, a)
        return tuple(v*scale % p for v in cycle(rep))

    @lru_cache(None)
    def cycle(a):
        n = len(a)
        u = sum(p-x not in a for x in a)
        if not u:
            counts["symmetric"] += 1
            return symmetric(p, a)
        rows = zero_rows(p, a)
        basis, d, h = linear_certificate(rows, n, p)
        if h:
            need(all(sum(v*w for v,w in zip(r, h)) == 0 for r in rows), "height kernel")
            z = tuple(x for x, v in zip(a, h) if not v)
            counts["height"] += 1
            counts["central"] += int(bool(z))
            counts["long_center"] += int(len(z) > 1)
            return height_order(p, a, h, order(z))
        check_projection(p, a, rows, d)
        counts["rigid"] += 1
        counts["nullity_one"] += int(d == 1)
        bounds(p, n, u, d, determinant(basis))
        answer = None
        for x, y in combinations(a, 2):
            c = (x+y) % p
            if not c or c in a:
                continue
            b = tuple(sorted(set(a) - {x, y} | {c}))
            t = order(b)
            check_order(p, b, t, strong=True)
            result, cuts = split(p, x, y, t)
            if result:
                check_order(p, a, result, strong=True)
                answer = result
                counts["splits"] += 1
            else:
                counts["blocked"] += 1
                f, g = cuts
                extra = [tuple(int(v in r) for v in a) for r in (f, g)]
                picked, _, _ = linear_certificate(rows[:1]+extra+basis[1:], n, p)
                need(picked[1:3] == extra, "dependent cut rows")
                sizes = len(f)-1, len(g)-1, n-len(f | g)
                bounds(p, n, u, d, determinant(picked), sizes)
        need(answer is not None, f"all selected splits blocked {p} {a}")
        return answer

    representatives = set()
    # Each nonempty scaling orbit meets the section containing 1.
    for a in subsets(range(1, p)):
        if p > 13 and a and (a[0] != 1 or sum(a) % p):
            continue
        if p > 13 and a:
            a = normalized(p, a)[0]
            if a in representatives:
                continue
            representatives.add(a)
        t = order(a)
        check_order(p, a, t)
        counts["base" if p <= 13 else "orbits"] += 1
    cycle.cache_clear()
    normalized.cache_clear()


def structural():
    counts = Counter()
    for p in primes(2, 19):
        run_field(p, counts)
    return dict(counts)


def moments(k):
    # Antisymmetrize on 1..k. All exponents tested are homogeneous of degree k-1.
    weights = [[0]*k for _ in range(k)]
    for x in permutations(range(1, k+1)):
        s = list(accumulate(x))
        sign = (-1)**sum(x[i] > x[j] for j in range(k) for i in range(j))
        q = prod(s[j]-s[i] for j in range(2, k) for i in range(j-1))
        weights[x[0]-1][x[1]-1] += sign*q
    vandermonde = prod(factorial(i) for i in range(1, k))
    values = []
    for r in range(k):
        moment = sum(w*(i+1)**r*(j+1)**(k-1-r)
                     for i, row in enumerate(weights) for j, w in enumerate(row))
        need(moment % vandermonde == 0, "nonintegral alternating moment")
        values.append(moment//vandermonde)
    return values


def examples():
    # A particular compression can be blocked even though another order works.
    compressed = (9, 1, 3, 5, 4)
    check_order(11, (1, 3, 4, 5, 9), compressed, True)
    attempt, cuts = split(11, 2, 7, compressed)
    need(attempt is None and cuts == ({1, 3, 7}, {4, 7}), "single split example")
    check_order(11, (1, 2, 3, 4, 5, 7), (2, 7, 1, 5, 3, 4), True)
    # Both edges offer a free midpoint, but Hall fails on the pair of edges.
    spine = (4, 8, 1, 9)
    check_order(11, (1, 4, 8, 9), spine, True)
    vertices = {s % 11 for s in accumulate(spine)}
    choices = []
    for i, pair in [(0, (1, 3)), (2, (2, 10))]:
        need(sum(pair) % 11 == spine[i], "edge weight")
        choices.append({(sum(spine[:i])+v) % 11 for v in pair} - vertices)
    need(choices == [{3}, {3}], "Hall example")
    check_order(11, (1, 2, 3, 8, 9, 10), (1, 2, 3, 10, 8, 9), True)


def cut_cap(n):
    x, y, z = ((n-1+i)//3 for i in range(3))
    g = 16*(x*y + x*z + y*z + x*y*z)
    return isqrt(g*n**(n-3)//4**(n-1))


def gram_probes():
    # Compute the sign Gram determinant directly from cell multiplicities.
    tested = 0
    for n in list(range(5, 48)) + [100, 1000, 10000, 1000000]:
        a, b, c = ((n-1+i)//3 for i in range(3))
        peak = 16*(a*b + a*c + b*c + a*b*c)
        if n < 48:
            sizes = [(x, y, n-1-x-y) for x in range(1, n-2) for y in range(1, n-1-x)]
        else:
            sizes = [(a,b,c), (a-1,b,c+1), (1,1,n-3), (1,n//2,n-2-n//2)]
        for x, y, z in sizes:
            f, g, cross = 2*(x+1)-n, 2*(y+1)-n, n-2*(x+y)
            volume = determinant([(n, f, g), (f, n, cross), (g, cross, n)])
            need(volume == 16*(x*y + x*z + y*z + x*y*z) <= peak, "Gram comparison")
            tested += 1
    return tested


def main():
    args = sys.argv[1:]
    if args and args[0] == "--replay":
        replay(Path(args[1]), "--small" in args, True)
        return
    if args and args[0] in ("--self-test", "--control"):
        plant = args[0] == "--self-test"
        mode = args[1] if len(args) > 1 else "collision"
        if mode == "collision":
            check_order(5, (1, 2, 4), (2, 1, 4) if plant else (1, 4, 2))
        elif mode == "permutation":
            check_order(5, (1, 2, 4), (1, 4, 1) if plant else (1, 4, 2))
        elif mode == "height":
            height_order(7, (1, 2, 4), (1, 1, -1 if plant else -2), ())
        elif mode == "nullity":
            elements = (1, 2, 3, 4, 5, 6, 7, 11)
            rows = zero_rows(13, elements)
            basis, d, _ = linear_certificate(rows, len(elements), 13)
            bounds(13, 8, 4, d + int(plant), determinant(basis))
        else:
            raise SystemExit(2)
        print("CONTROL_OK", mode)
        return
    if args not in ([], ["--emit"]):
        raise SystemExit(2)
    replay(BASE/"small.tsv", small=True)
    table = replay(BASE/"orders.tsv")
    results = structural()
    examples()
    computed = [moments(k) for k in range(2, 9)]
    divisors = [gcd(*row) for row in computed]
    need(all(g and all(g % q for q in primes(k+1, g))
             for k, g in enumerate(divisors, 2)), "large prime in coefficient gcd")
    need(all(row[-1] == 0 for row in computed[1:]), "single coefficient cancellation")
    results.update(orders=sum(r[2] for r in table.values()), deletions=sum(r[1] for r in table.values()),
                   prefixes=sum(r[0] for r in table.values()), prime_count=len(table),
                   gram=gram_probes(), cap23=max(map(cut_cap, range(5, 24))), gcd_list=", ".join(map(str, divisors)))
    digests = {name: sha256((BASE/name).read_bytes()).hexdigest()
               for name in ("small.tsv", "orders.tsv", "search.cpp")}
    manifest = {"script": Path(__file__).name, "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
                "constants": {k: str(v) for k, v in results.items()}, "inputs": digests}
    target = BASE/"constants.json"
    if args == ["--emit"]:
        target.write_text(json.dumps(manifest, indent=2, sort_keys=True)+"\n")
    else:
        need(json.loads(target.read_text()) == manifest, "manifest or input digest mismatch")
    print("Prime / prefixes, two deletions, union", json.dumps(table, sort_keys=True))
    print("Witness digests", json.dumps(digests, sort_keys=True))
    print("Alternating moments", json.dumps(computed))
    print("Results", json.dumps(results, sort_keys=True))
    print("Blocked split fraction %d/%d = %.8f" % (results["blocked"],
          results["splits"]+results["blocked"], results["blocked"]/(results["splits"]+results["blocked"])))


if __name__ == "__main__":
    main()
