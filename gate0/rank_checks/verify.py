"""Finite support and triangular-certificate screens for complementary paths."""

import hashlib
import json
import sys
from itertools import accumulate, permutations
from math import comb, factorial
from pathlib import Path


X = (1, 2, -3, 4, 5, -6, 7, -9)


def need(ok, explanation):
    if not ok:
        print("VIOLATION:", explanation, flush=True)
        raise SystemExit(10)


def paths(steps, p):
    n = len(steps)
    need(p in (19,23) and sum(steps) % p, "modulus or total")
    need(len({x % p for x in steps} | {-x % p for x in steps} | {0}) == 2*n+1, "not skew")
    for word in permutations(steps):
        pts = tuple(v % p for v in accumulate(word, initial=0))
        if len(set(pts)) == n+1:
            yield word, pts


def screen(steps, target):
    size = len({frozenset(pts[1:-1]) for _, pts in paths(steps, 19)})
    need(size == target, "incorrect support count")
    k = len(steps)
    need(2*size < comb(2*k-1, k-1), "no odd dimension obstruction")
    return size


def fixed_orders(records):
    # Bit j encodes base ordering j. A skipped smaller competitor may not hit the interior.
    n = len(X)
    cells = factorial(n)
    before = {(a,b): bytearray(cells//8) for a in X for b in X if a != b}
    for j, order in enumerate(permutations(X)):
        for i, a in enumerate(order):
            for b in order[i+1:]:
                before[a,b][j//8] |= 1 << (j % 8)
    masks = {k:int.from_bytes(v, "little") for k,v in before.items()}
    counters = [0]*len(bin(len(records)))
    all_bases = (1 << cells) - 1
    for word, pts in records:
        ok = all_bases
        inner = set(pts[1:-1])
        for i, a in enumerate(word):
            for b in word[i+1:]:
                if (pts[i]+b) % 23 in inner:
                    ok &= masks[a,b]
        for j in range(len(counters)):
            if not ok:
                break
            ok, counters[j] = ok & counters[j], ok ^ counters[j]
        need(ok == 0, "counter overflow")
    answer = 0
    feasible = all_bases
    for bits in reversed(counters):
        answer *= 2
        if bits & feasible:
            feasible &= bits
            answer += 1
    return answer


def pop(m):
    return bin(m).count("1")


def adaptive_two(records):
    # Index valid words in lexicographic order by step index, within their first-letter group.
    k = len(X)
    n = 1 << k
    head = [[0]*k for _ in X]
    skip1 = [[0]*k for _ in X]
    skip2 = [[0]*k for _ in X]
    counts = [0]*k
    for word, pts in records:
        a, b = X.index(word[0]), X.index(word[1])
        bit = 1 << counts[a]
        counts[a] += 1
        head[a][b] |= bit
        for j, x in enumerate(X):
            if x % 23 in pts[1:-1]:
                skip1[a][j] |= bit
            if (word[0] + x) % 23 in pts[1:-1]:
                skip2[a][j] |= bit
    remaining = [[j for j in range(k) if not ((s>>j)&1)] for s in range(n)]
    dp = [0]*n
    for s in reversed(range(n-1)):
        for a in remaining[s]:
            eligible = (1 << counts[a]) - 1
            for j in range(k):
                if (s>>j)&1:
                    eligible &= ~skip1[a][j]
            second = [0]*n
            start = 1 << a
            for u in reversed(range(start,n-1)):
                if not u & start:
                    continue
                choices = eligible
                for j in range(k):
                    if j != a and (u>>j)&1:
                        choices &= ~skip2[a][j]
                for b in remaining[u]:
                    value = pop(choices & head[a][b]) + second[u | (1 << b)]
                    second[u] = max(second[u], value)
            dp[s] = max(dp[s], second[start] + dp[s | start])
    return dp[0]


def rank_threshold(records, d, extra):
    # Residues 2,...,22 label the identity columns followed by extra binary columns.
    need(len(extra) + d == 21 and all(0 < x < 1 << d for x in extra), "columns")
    supports = {sum(1 << (x-2) for x in pts[1:-1]) for _, pts in records}
    target = comb(d, 7)//2 + 1
    # Bit m of a row is the coefficient of the basis wedge indexed by subset m.
    full = (1 << (1 << d)) - 1
    allowed = [full // (1 + (1 << (1 << i))) for i in range(d)]
    wedges = [1]
    for vector in extra:
        new = []
        for row in wedges:
            product = 0
            for i, mask in enumerate(allowed):
                if vector & (1 << i):
                    product ^= (row & mask) << (1 << i)
            new.append(product)
        wedges.extend(new)
    pivots = {}
    for support in sorted(supports):
        fixed = support & ((1 << d)-1)
        row = wedges[support >> d]
        for i, mask in enumerate(allowed):
            if fixed & (1 << i):
                row &= mask
        row <<= fixed
        while row:
            pivot = row.bit_length()-1
            if pivot not in pivots:
                need(pop(pivot) == 7, "incorrect wedge degree")
                pivots[pivot] = row
                break
            row ^= pivots[pivot]
        if len(pivots) == target:
            return len(pivots)
    need(False, "insufficient binary rank")


def digit_tests():
    for k in range(3,10):
        r = k-1
        ways = [1] + [0]*k
        for m in range(2,k+1):
            ways = [sum(ways[max(0,j-m+1):j+1]) for j in range(k+1)]
        for d in (2*r-1,2*r,2*r+1):
            total = comb(d,r)
            lower = total-comb(d-1,r+1)
            need(sum(ways[:d-r+1]) >= lower and 2*lower > total, "inversion estimate")


def main():
    if "--plant" in sys.argv:
        screen((1,10,11,17), 10)
        raise SystemExit("missed undercount")
    if "--self-test" in sys.argv:
        try:
            screen((1,10,11,17), 10)
        except SystemExit as exc:
            if exc.code != 10:
                raise
        else:
            raise SystemExit("missed undercount")
        screen((1,10,11,17), 11)
        print("CONTROL_OK")
        return
    digit_tests()
    rows = [((1,10,11,17),11), ((1,2,9,11,16),42), ((1,2,5,7,11,13),156)]
    data = {"size" + str(len(x)):screen(x, count) for x,count in rows}
    records = list(paths(X,23))
    data["words"] = len(records)
    data["supports"] = len({frozenset(pts[1:-1]) for _,pts in records})
    data["fixed"] = fixed_orders(records)
    data["adaptive"] = adaptive_two(records)
    data["lower14"] = rank_threshold(records, 14, [12817,8301,3118,12101,6417,14339,12273])
    data["lower15"] = rank_threshold(records, 15, [12817,8301,19502,28485,6417,30723])
    need(2*data["fixed"] < comb(14,7), "fixed-order test")
    need(2*data["adaptive"] < comb(15,7), "adaptive test")
    print(json.dumps(data, sort_keys=True))
    script = Path(__file__)
    manifest = dict(script=script.name, constants={k:str(v) for k,v in data.items()},
                    script_sha256=hashlib.sha256(script.read_bytes()).hexdigest())
    script.with_name("constants.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print("PASS")


if __name__ == "__main__":
    main()
