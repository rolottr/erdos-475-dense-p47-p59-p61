# Two obstacles to gluing

These examples concern sufficient conditions. Neither gives an impossible subset for Erdős 475.

## Prescribing two cyclic orders

Take disjoint zero-total step sets, each already ordered as a simple cycle. Ask whether some cyclic interleaving preserves both internal cyclic orders up to independent reversal and has distinct positive-length sums. This would allow induction for balanced zero-sum decompositions, even for arbitrarily chosen input cycles. It is stronger than the double-cut operation in the [conditional manuscript](https://github.com/Atomicium-org/graham-rearrangement-certificates/blob/main/paper/graham_rearrangement_candidate.tex) in the sense that it allows more moves. Failure of this particular strategy makes no assertion about that manuscript's state transitions.

Here is an obstruction over the integers.

- C = (6, −4, 2, −1, −3) has sums 6, 2, 4, 3, 0.
- D = (3, 1, −2, 4, −6) has sums 3, 4, 2, 6, 0.
- With no prescribed orders, (6, −4, 3, −2, 1, −6, −1, 2, −3, 4) has sums 6, 2, 5, 3, 4, −2, −3, −1, −4, 0.

A zero-total cycle may be rotated or reversed without changing simplicity. Rotate the first C label to the start, reversing the whole word if necessary to fix C's direction. This leaves 2|D| ordered versions of D, and a choice of |C|−1 further C positions among |C|+|D|−1. The script checks <!-- const:words -->1260<!-- /const --> interleavings. Every one has an integer collision, which remains a collision modulo every prime. The input labels and the three displayed lists of sums stay distinct within their respective comparisons for p ≥ 13.

A larger example in the requested size range has no opposite pair within either input. It has four unpaired steps in the union.

- C = (12, −11, 10, −9, 8, −7, 6, −3, 2, −4, 1, −5).
- D = (5, −1, 4, −2, 3, −6, 7, −8, 9, −13, 14, −12).

The inputs remain simple with distinct nonzero steps modulo every prime p ≥ 29. For these longer words the script covers <!-- const:long_words -->32449872<!-- /const --> interleavings by the same rotation and reversal argument. At a prefix take either next available step. A repeated vertex cannot be repaired by any continuation. Hitting zero early also guarantees a repeat at the end. Conversely a prefix of length 23 avoiding these obstructions would always close by its final step. No such prefix occurs. An unrestricted order is (14, −12, 10, −9, 8, −7, 6, −5, 4, −3, 2, −1, −13, 1, −2, 3, −4, 5, −6, 7, −8, 9, −11, 12). Its distinct sums lie in [−12,14]. The union is in the [paired-quartet class](https://github.com/Cameron-Lyons/formal-math-lab/blob/main/erdos/475-graham-rearrangement/notes/paired-quartet.md).

## Uniformly random complementary regions

For p = 2h+1 suppose X has k distinct nonzero steps with 8 ≤ k ≤ h−2 and nonzero total T. Choose U uniformly among (h−1)-subsets of the field outside 0,T. A proposed sufficient condition would give probability greater than half of a path from 0 to T using X once with all k−1 interior vertices distinct and in U. Applied to two halves X and −Y of a zero-total set, with X and Y summing to T, this would give compatible paths. The complementary region has h elements and contains a uniform (h−1)-subset by deleting one uniformly chosen point. The two success events would then overlap. Following X and retracing Y closes the cycle. This generalizes the idea of [Lyons's finite gluing](https://github.com/Cameron-Lyons/formal-math-lab/blob/main/erdos/475-graham-rearrangement/notes/modulo-53.md), which uses specific partitions and restricted step sets.

At p = 23 take X = {1, ±2, ±3, ±4, ±5}, so k = 9 and T = 1. The verifier extends all partial paths by each unused step, discarding repeats or premature endpoints. It finds <!-- const:masks -->6705<!-- /const --> distinct interior sets. Adding every two remaining interior residues and deduplicating gives <!-- const:good -->160928<!-- /const --> successful regions out of <!-- const:total -->352716<!-- /const -->. The denominator exceeds twice the numerator by <!-- const:gap -->30860<!-- /const -->. This refutes the unrestricted majority condition. It leaves the version for sets with no opposite pair undecided.

Run verify.py --plant for a deliberate counterexample to the no-shuffle test, obtained by changing the two prescribed cyclic orders to the subsequences of the valid unrestricted word. Run --self-test to check rejection and restore the original pair.
