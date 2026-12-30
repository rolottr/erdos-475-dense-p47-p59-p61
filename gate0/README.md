# Finite checks and scope

Run `python3 gate0/replay.py` from the repository root to replay the seven Python packets. Each packet has its own constants and a compact receipt containing SHA-256 digests of the script and successful output, along with timing and size metadata. The runner compares regenerated constants in disposable copies or uses the verifier's own manifest comparison. It checks deliberate failures and restored inputs.

## Witness families

* [Structured orders](r1/orders.tsv) store the prime, sorted set, order and two success flags. The three prefix families sort by residue, opposite pair or square, taking sizes 13 through $p-1$. There are 2,278 distinct prefixes. At eligible primes from 41 to 97 the other 3,520 rows use unions of half the cosets of a subgroup of index six or eight. Normalize one deleted point to 1 and the other to $v$. Scaling by $v^{-1}$ exchanges their roles. Keep the lexicographically smaller surviving set. The C++ generator and Python checker reconstruct this family separately.
* [Three omissions](r1_falsifier/p_minus_4_u3_witnesses.tsv) lists all multiplicative classes of deleted zero-total triples at the indicated primes. Divide the triple by each of its entries, sort each image and take the least tuple. The verifier reconstructs these classes and checks a permutation of each complement. This family overlaps the older dense streams.
* [Campaign witnesses](campaign/witnesses.json) give a set and an ordering for each of 29, 37, 43 and every prime from 53 through 127. The checker verifies the exact prime list, set, length, total and distinct nonempty sums. The search solver is included for its calibration against brute force and forbidden residues. Its heuristic search is unnecessary for witness verification. No count of search trials or claim of exhaustiveness is inferred from these samples.

These counts describe rows, not a disjoint union. The separate [small-prime checks](small/) use the stronger condition of avoiding zero until the end. C tests one representative per scaling orbit through 19, choosing the largest mask among translates by multiplication that contain 1. Python tests every nonempty subset through 13. The empty set is immediate.

## What the tests establish

The [repair](obstruction_checks/obstructions.md), [gluing](gluing_checks/obstructions.md), [moment](moment_checks/bounds.md) and [rank](rank_checks/triangular.md) notes give the hypotheses and finite reductions. For the adjacent-swap check, split a step $c=a+b$ of a zero-total cycle into consecutive steps $a,b$. Count the defect by subtracting the number of distinct nonempty prefix sums from the word length. Identify rotations by starting at the least label. An adjacent swap changes only the intermediate vertex up to translation. At defect one, swapping there can remove the collision if the replacement is unused. Elsewhere the replacement must be unused to stay at defect one. The breadth-first search in [the campaign checker](campaign/verify_475_camp22.py) tests both split orientations in the same component and finds no exit to defect zero.

The two earlier packets also test symmetric cycles, replacements, zero-sum incidence matrices, determinant bounds and alternating sums. In the coefficient calculation take a permutation $x$ of $1,\ldots,n$ with prefix sums $s_i$. Sum

$$\operatorname{sgn}(x) x_1^r x_2^{n-1-r}
  \prod_{1\le i<j\le n,\ j-i\ge 2}(s_j-s_i)$$

over all permutations and divide by $\prod_{i<j}(j-i)$. For $r=0,\ldots,n-1$ the vector has gcd 2 at $n=9$ and 12 at $n=10$. The additional `--coefficients` replay evaluates these integer sums from scratch, in addition to the stored residue checks. The determinant and parameter calculations check numerical implications under the specified hypotheses. They supply no unconditional prime cutoff.

The full [release script](../verify.sh) adds C and C++ calibration, exact regeneration of both structured TSVs and the original dense checks. A successful replay certifies the executable tests. The mathematical arguments in the notes remain subject to review.
