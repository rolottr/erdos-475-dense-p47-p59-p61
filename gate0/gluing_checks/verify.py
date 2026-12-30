"""Reproduce obstructions to two sufficient gluing rules for Erdős 475."""
import hashlib
import json
import sys
from itertools import accumulate, combinations
from math import comb
from pathlib import Path


C = (6, -4, 2, -1, -3)
D = (3, 1, -2, 4, -6)
GOOD = (6, -4, 3, -2, 1, -6, -1, 2, -3, 4)
LONG_C = (12, -11, 10, -9, 8, -7, 6, -3, 2, -4, 1, -5)
LONG_D = (5, -1, 4, -2, 3, -6, 7, -8, 9, -13, 14, -12)
STEPS = (1, 2, -2, 3, -3, 4, -4, 5, -5)


def need(ok, message):
    if not ok:
        print("VIOLATION:", message, flush=True)
        raise SystemExit(10)


def simple(word):
    return sum(word) == 0 and len(set(accumulate(word))) == len(word)


def orientations(word):
    for w in (word, word[::-1]):
        for i in range(len(w)):
            yield w[i:] + w[:i]


def check_pair(left, right):
    need(simple(left) and simple(right), "inputs must be cycles")
    need(len(left) == len(right), "unbalanced")
    need(len(set(left + right)) == len(left + right), "repeated step")
    need(0 not in left + right, "zero step")
    need(sorted(left + right) == sorted(GOOD), "wrong union")
    need(simple(GOOD) and max(accumulate(GOOD)) - min(accumulate(GOOD)) < 13,
         "unrestricted order")
    count = 0
    for other in orientations(right):
        for slots in combinations(range(1, len(left + right)), len(left) - 1):
            a, b = iter(left[1:]), iter(other)
            word = (left[0],) + tuple(next(a) if j in slots else next(b)
                                     for j in range(1, len(left + right)))
            count += 1
            need(not simple(word), f"shuffle exists {word}")
    return count


def interior_masks(steps, p, total):
    """Enumerate simple paths, avoiding both endpoints until the final move."""
    masks = set()

    def extend(x, left, seen):
        if len(left) == 1:
            need((x + left[0]) % p == total, "wrong target")
            masks.add(seen)
            return
        for i, a in enumerate(left):
            y = (x + a) % p
            if (seen >> y) & 1 == 0:
                extend(y, left[:i] + left[i+1:], seen | (1 << y))

    extend(0, steps, (1 << total) | 1)
    return masks


def grid_obstruction():
    a, b = LONG_C, LONG_D
    m = len(a)
    need(m == len(b) and simple(a) and simple(b), "not balanced input cycles")
    need(len(set(a + b) - {0}) == 2*m, "collision among steps")
    need(len({abs(x) for x in a}) == len({abs(x) for x in b}) == m, "paired input")
    need(len({abs(x) for x in a + b}) == m + 2, "wrong number unpaired")

    def blocks(other):
        # The first C step is fixed by cyclic rotation. Zero may occur only at the end.
        def visit(i, j, s, seen):
            if i + j == 2*m - 1:
                return False
            if i < m:
                t = s + a[i]
                if t not in seen and not visit(i+1, j, t, seen | {t}):
                    return False
            if j < m:
                t = s + other[j]
                if t not in seen and not visit(i, j+1, t, seen | {t}):
                    return False
            return True

        return visit(1, 0, a[0], {0, a[0]})

    for other in orientations(b):
        need(blocks(other), "complete integer shuffle")
    return 2*m * comb(2*m - 1, m - 1)


def check_majority(steps, p):
    total = sum(steps) % p
    h = p // 2
    need(p == 23 and 8 <= len(steps) <= h - 2, "outside majority test")
    need(len({x % p for x in steps} - {0}) == len(steps) and total, "invalid steps")
    masks = interior_masks(steps, p, total)
    coverage = set()
    for path in masks:
        free = [i for i in range(p) if not (path >> i) & 1]
        for extra in combinations(free, h - len(steps)):
            coverage.add(path | sum(1 << v for v in extra))
    denominator = comb(p - 2, h - 1)
    favorable = len(coverage)
    need(2 * favorable < denominator, "more than half or tie")
    return len(masks), favorable, denominator


def self_test():
    # Order the same two step sets as in the actual successful cycle.
    left = tuple(x for x in GOOD if x in C)
    right = tuple(x for x in GOOD if x in D)
    need(simple(left) and simple(right), "plant does not give two cycles")
    check_pair(left, right)


def main():
    if "--plant" in sys.argv:
        self_test()
        raise SystemExit("missed planted shuffle")
    if "--self-test" in sys.argv:
        try:
            self_test()
        except SystemExit as exc:
            if exc.code != 10:
                raise
        else:
            raise SystemExit("missed planted shuffle")
        check_pair(C, D)
        print("CONTROL_OK")
        return
    words = check_pair(C, D)
    masks, good, all_sets = check_majority(STEPS, 23)
    values = dict(long_words=grid_obstruction(), words=words, masks=masks, good=good, total=all_sets, gap=all_sets-2*good)
    print(json.dumps(values, sort_keys=True))
    print(f"success fraction {good/all_sets:.8f}, deficit from half {(all_sets-2*good)/(2*all_sets):.8f}")
    script = Path(__file__)
    manifest = dict(script=script.name, constants={k: str(v) for k,v in values.items()},
                    script_sha256=hashlib.sha256(script.read_bytes()).hexdigest())
    script.with_name("constants.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print("PASS")


if __name__ == "__main__":
    main()
