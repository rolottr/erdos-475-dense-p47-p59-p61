# Exterior products for two paths

This note gives a sufficient criterion for a split and tests its limits. The general rank estimate is unproved. No Lean or independent proof review is claimed.

## Why dimension helps

Suppose a zero-total set splits as X and −Y with |X| and |Y| differing by at most one, both at least three, and sum X = sum Y = T ≠ 0. Put r = |X|−1, s = |Y|−1 and d = r+s. Associate to each residue v outside {0,T} one column e(v) in a rational vector space V of dimension d. Require every set of at most d different columns to be independent. Vandermonde columns at distinct rational arguments work.

An X-path starts at 0, uses each X step once, ends at T and has no repeated vertex including its start. The support comprises its r interior vertices. Let W_X in the rth exterior power of V be spanned by the wedges of the columns on these supports. Define W_Y similarly, using the same columns. The product pairing between exterior degrees r and s is perfect by complementary basis elements. If

    dim W_X + dim W_Y > binom(d,r),

then some two generating wedges have nonzero product. Their supports are disjoint, so following the X-path and retracing the Y-path yields a valid cycle on X ∪ (−Y). It suffices that each dimension exceed half the binomial coefficient. This criterion does not require the two paths to respect previously chosen cyclic orders.

## A triangular argument in a restricted regime

Suppose that, for each half separately, some nonzero scalar sends its steps to positive representatives summing to less than p as integers. These scalars may be different. Use the representative order only to define comparisons and reason about sums. The exterior products always refer to the original residues.

For X let k = r+1. List all permutations lexicographically in the chosen order. Each path is simple by strict increase in the scaled coordinates. For any one word w, at each step record all residues obtained from its current prefix by taking a still unused step smaller than the chosen one. These recorded points miss its own support because, after scaling, each lies strictly between consecutive vertices. Every earlier word hits a recorded point at its first differing step, which cannot be the last step. The number of points recorded is at most the inversion count.

Select words with at most d−r inversions. For each, wedge its recorded columns without duplicates and extend by arbitrary vectors to a wedge of degree d−r pairing nontrivially with its own support. This is possible by independence of any d columns and disjointness. This functional vanishes on all earlier selected words. The resulting triangular matrix proves independence.

A permutation corresponds bijectively to the numbers of smaller unused steps at successive positions, which range from 0 to j−1 when j steps remain. With the last, forced digit omitted there are r digits. Ignoring caps, the number of nonnegative tuples with sum at most d−r is binom(d,r). At most

    sum_{j=2}^{r+1} binom(d−j,r) ≤ binom(d−1,r+1)

violate a cap, by subtracting j from an offending digit and summing the resulting bounds. Use the convention of zero for insufficient upper index. As d ≤ 2r+1, the ratio of the right side to binom(d,r) is (d−r)(d−r−1)/(d(r+1)) ≤ r/(2r+1) < 1/2. This gives the required strict majority of the dimension. The same reasoning applies to Y.

The argument cannot cover an arbitrary skew half. A zero-sum subcollection precludes such a dilation. Also k positive distinct representatives sum to at least k(k+1)/2. This leaves an entire range of dense sets untreated.

## Support counts and the obstruction to extending the argument

Skew means that a set has no pair of opposites. Before computing a rank one can bound it above by the number of distinct supports. At p = 19, for the smaller side of an odd split (d = 2k−1), the following skew sets have total 1.

| X | Support count | Half-dimension |
|---|---:|---:|
| 1,10,11,17 | <!-- const:size4 -->11<!-- /const --> | 35/2 |
| 1,2,9,11,16 | <!-- const:size5 -->42<!-- /const --> | 126/2 |
| 1,2,5,7,11,13 | <!-- const:size6 -->156<!-- /const --> | 462/2 |

These prevent an unrestricted small-k extension of the separate strict majority bound. Larger support counts alone give no lower bound for the rank.

At p = 23 consider X = {1,2,−3,4,5,−6,7,−9}, again skew of total 1. There are <!-- const:words -->8024<!-- /const --> paths with <!-- const:supports -->6887<!-- /const --> distinct supports. To reuse the recorded columns argument with an arbitrary base order, each word must satisfy the following condition at every position i. If the preceding prefix plus a later label w_j belongs to its own interior support, w_i must precede w_j in the base order. Otherwise the list of recorded columns hits its own support. Even ignoring the inversion budget, at most <!-- const:fixed -->492<!-- /const --> words meet this condition in any single base order. This is below binom(14,7)/2 = 1716.

Even if the second comparison order may depend on the first step, and all conditions after the second step are discarded, at most <!-- const:adaptive -->2701<!-- /const --> words pass. This is below binom(15,7)/2 = 3217.5. This last number obstructs the proposed certificate for the smaller half of an odd split. Neither count is an upper bound on the actual exterior rank.

## The actual rank can be larger

For the same example over the residues modulo 23, a separate binary calculation certifies rational rank at least <!-- const:lower14 -->1717<!-- /const --> in dimension 14 and at least <!-- const:lower15 -->3218<!-- /const --> in dimension 15. Both clear the respective half-dimension thresholds. The calculation stops at the first qualifying pivot count. These are lower bounds for generic columns, with no claim about every Vandermonde specialization.

Use the residues 2 through 22 in order as column labels. Set the first d columns to the coordinate vectors and take the remaining columns from the integer lists in verify.py, bit i giving coordinate i starting at zero. Work over the field of two elements. Each exterior basis element is labeled by the bit mask m of its coordinates. Wedging a row with coordinate i discards every term already containing i, then moves the remaining bits from m to m + 2^i. For a general vector add these results by exclusive-or, as signs coincide in this field. The script caches products of the extra columns, appends the coordinate columns in each support and performs binary elimination on the resulting rows.

The independent rows have a minor with odd integer determinant upon lifting the binary columns to integers and taking signed exterior products. Thus the corresponding polynomial minor is nonzero over the rationals. A finite list of such minors, including the general-position determinants and any separately certified rank minor for the other half in the same dimension, can all be made nonzero simultaneously. Their product is a nonzero polynomial over an infinite field. This explains why different binary specializations may be used for the two halves.

## Reproduction

The verifier enumerates permutations and tests distinctness including the initial zero and final target. For a fixed comparison order it implements the condition above with one bit per base permutation. Binary addition across those bit sets counts passing words independently for every base. The maximum is read off from the highest bit down.

For the relaxed test, let S be the set of labels already placed first in the comparison order. For each next candidate a, retain the words starting with a whose interiors miss S. Optimize their second comparison order independently. If B has already been placed second in that order, the score for choosing b next counts retained words with second label b avoiding all interior points a+x for x in B. Add the optimum for B ∪ {b}. Maximize over b outside B and different from a. The outer recursion similarly adds the best second-order score for a to the optimum for S ∪ {a}. Both terminal values are zero. Every order is represented, and contributions from disjoint first or second labels add.

Use --plant to demand an incorrect count on the four-element example and --self-test to check rejection and restore the correct count. The digit test compares the union bound with exact inversion distributions through k = 9.
