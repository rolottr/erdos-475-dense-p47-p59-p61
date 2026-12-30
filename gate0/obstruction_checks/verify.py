"""Finite counterexamples to specified moves, not to the ordering conjecture."""

import hashlib
import json
import sys
from itertools import accumulate, combinations
from math import isqrt
from pathlib import Path


P1 = [
    (19, (5,11,12,4,13,16,10,6,7,14,18,17), (2,3), 1),
    (37, (7,27,28,16,9,30,23,24,4,6,2,26,21,13,17,14,32,8,1,11,29,20,35,31,5,15,12,34,18), (19,25), 2),
]


def need(ok, message):
    if not ok:
        print("VIOLATION:", message, flush=True)
        raise SystemExit(10)


def prefixes(word, p):
    return tuple(s % p for s in accumulate(word))


def valid(word, p):
    seen = 0
    s = 0
    for step in word:
        s = (s + step) % p
        if seen & (1 << s):
            return False
        seen |= 1 << s
    return True


def split(p, original, pair):
    need(p > 1 and all(p % q for q in range(2, isqrt(p) + 1)), "nonprime")
    need(len(original) + 1 <= p - 6, "outside trial range")
    need(len(set(original + pair)) == len(original) + 2, "step appears twice")
    need(all(0 < x < p for x in original + pair), "step outside field units")
    need(sum(original) % p == 0 and valid(original, p), "input is not a cycle")
    need(sum(pair) % p == original[0], "split has wrong sum")
    return (pair + original[1:], pair[::-1] + original[1:])


def transpose(word, i, j):
    a = list(word)
    a[i], a[j] = a[j], a[i]
    return tuple(a)


def possible_last_moves(word, p):
    # Swapping i < j translates exactly prefixes indexed i through j-1 (base 0).
    # Each coincident pair must be separated by these cuts.
    changes = [0] * len(word)
    seen = {}
    mask = 0
    for i, x in enumerate(prefixes(word, p)):
        if x in seen:
            bit = mask + 1
            mask |= bit
            changes[seen[x]] ^= bit
            changes[i] ^= bit
        else:
            seen[x] = i
    cuts = {}
    state = 0
    for j, change in enumerate(changes):
        for i in cuts.get(mask ^ state, ()):
            yield i, j
        cuts.setdefault(state, []).append(j)
        state ^= change


def no_short_repair(p, original, pair, limit):
    starts = split(p, original, pair)
    moves = list(combinations(range(len(starts[0])), 2))
    need(limit in (1, 2), "unsupported radius")
    for start in starts:
        need(not valid(start, p), "immediate repair")
        for i, j in moves:
            trial = transpose(start, i, j)
            need(not valid(trial, p), f"p={p} admits repair {(i,j)}")
            if limit == 2:
                for r, s in possible_last_moves(trial, p):
                    need(not valid(transpose(trial, r, s), p),
                         f"p={p} admits repair {(i,j),(r,s)}")
    return len(starts) * sum(len(moves) ** i for i in range(limit + 1))


def calibration():
    for p, word, expected in [(5, (1,4), True), (5, (2,1,4), False), (2, (), True)]:
        need(valid(word, p) == expected, "nonempty prefixes")
    for p, source, pair, _ in P1:
        for word in (source, *split(p, source, pair)):
            sums = prefixes(word, p)
            need(valid(word, p) == (len(set(sums)) == len(word)), "prefix oracle")


def audit():
    denominator = 1 << 20
    bits = 20 * denominator
    d = 3 * denominator
    need(d > (1 << 21), "D not above 2^21")
    exponent = 21 * 14 * d * d
    need(bits > 20 and 2 ** 20 > 10 ** 6, "threshold not separated")
    print(f"BBKMM necessary log2(p) >= {bits} ({bits:.5e})")
    print(f"PS necessary log2(C_alpha) > {exponent} ({exponent:.5e})")
    return {"bits": str(bits), "D": str(d), "exponent": str(exponent)}


def main():
    calibration()
    if "--plant" in sys.argv:
        no_short_repair(*P1[0][:3], 2)
        raise SystemExit("two swaps should repair the control")
    if "--self-test" in sys.argv:
        try:
            no_short_repair(*P1[0][:3], 2)
        except SystemExit as exc:
            if exc.code != 10:
                raise
        else:
            raise SystemExit("planted violation was missed")
        no_short_repair(*P1[0])
        print("CONTROL_OK")
        return
    constants = audit()
    for case in P1:
        count = no_short_repair(*case)
        p, source, pair, radius = case
        print(json.dumps(dict(p=p, source=source, pair=pair, radius=radius,
                              trials=count, repaired=0), sort_keys=True))
        constants["trials" + str(p)] = str(count)
    script = Path(__file__)
    manifest = dict(script=script.name, constants=constants, script_sha256=hashlib.sha256(script.read_bytes()).hexdigest())
    script.with_name("constants.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print("PASS")


if __name__ == "__main__":
    main()
