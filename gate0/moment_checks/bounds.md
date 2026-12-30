# Two limitations on gluing arguments

These tests concern specific proof strategies. They do not rule out an ordering for any instance.

## Weighting paths before a random partition

Take p = 127, X = {1,…,12}, and T = 78. Take U uniformly among 62-subsets of the 125 residues outside 0,T. For every path ordering of X let S consist of its 11 interior vertices. All S lie in [1,77] since every step is positive and the integer total is 78. Write

    N(U) = sum over S of w(S) 1[S ⊆ U]

for arbitrary fixed real weights. A weight may be zero or negative. Suppose E N ≠ 0 and rescale to sum w(S) = 1, which is possible because each support has the same positive probability of inclusion. We show that the Cauchy–Schwarz lower bound (E N)²/E(N²) for the probability of some available path cannot reach one half, regardless of the choice of weights.

Put d = 77, r = 11, b = 62 and M = 125. Write q(t,d,j) = binom(t,j)/binom(d,j). The number t of selected interior residues in [1,d] has probability

    P(t) = binom(d,t) binom(M−d,b−t) / binom(M,b).

Conditional on t, these points are a uniform t-subset. Hence E[N | t] = a(t) = q(t,d,r) and E N = q(b,M,r). Let G count consecutive integer pairs contained in the selected points together with both fixed endpoints 0 and 78. Write q_j = q(t,d,j). The mean and variance of G conditional on t are

    μ = 2 q_1 + (d−1) q_2,
    v = μ + 2 [3 q_2 + 3(d−2) q_3 + (binom(d−1,2)−d+2) q_4] − μ².

Indeed two edges require two interior vertices for the two end edges or an end edge and its immediate neighbor. Three vertices suffice for adjacent interior edges or one end edge and a nonadjacent interior edge. The remaining pairs require four.

Given t and S ⊆ U, the vertices of S plus the endpoints induce exactly one edge since there is just one unit step. They have 2r+2 total incidences, so exactly 2r edges have one endpoint in this fixed set. Of the original d+1 edges, d−2r have neither. Thus for t ≥ r the conditional expectation of G given that S is included is independent of S and equals

    g = 1 + 2r q(t−r,d−r,1) + (d−2r) q(t−r,d−r,2).

It follows that E[NG | t] = a(t)g. Cauchy–Schwarz on the centered variables gives

    E[N² | t] ≥ a(t)² (1 + (g−μ)²/v).

The variance is positive throughout the range used here. When t < r use zero. Multiply by P(t), sum and divide by q(b,M,r)². With scale <!-- const:scale -->1000000<!-- /const --> the lower bound omitting the covariance term has scaled ceiling <!-- const:baseline_ceiling -->1992639<!-- /const -->. With covariance included the scaled floor is <!-- const:lower_floor -->2008618<!-- /const -->. Thus E[N²]/(E N)² exceeds 2. A proof by a different argument, including a conditional estimate before averaging, remains possible.

This occurs at a legitimate balanced split. Take Y ordered as 26, 24, 27, 35, 22, 30, 28, 31, 23, 25, 29, 32. It sums to 78 modulo 127. The union X ∪ (−Y) has 24 elements and no opposite pair. In fact X ascending followed by the negated reverse of this Y already solves the instance.

The script tests the conditional identities by enumeration at k = 3, 4 and uses exact fractions for the stated arithmetic. With --plant the same calculation is asked to reach 2.01 and must exit 10. With --self-test it restores the threshold 2.

## A necessary number of transitions between semicircles

For p = 2h+1 and zero-total A, let w(c) be the sum of the representatives of cA in [−h,h], divided by p. Fix any base point and represent the vertices by 0,…,2h after translation. In a cycle their ordinary integer increments telescope to zero. A centered increment differs from this ordinary increment by p or −p only on a jump between [0,h] and [h+1,2h]. The two signs require opposite directions. Since the cycle makes equally many transitions in either direction, it must make at least 2|w(c)| transitions. This argument allows every rotation of the cut and every unit c.

For p = 59, 83, 107 and the nonzero squares Q, the script verifies min |w(c)| = 3 by direct enumeration. Thus even a four-transition construction with contiguous half-arcs fails. Delete a zero-sum triple {1,x,p−1−x} from Q, or add its negative, with x equal to 5, 4, 4 respectively. Each scaled centered triple has sum a multiple of p with absolute value below 2p, so at least four transitions remain necessary. This excludes two-transition interval schemes while leaving disconnected or arbitrary regions available.
