# Three omissions and arithmetic cross-checks

Deleting a zero-total triple from the nonzero residues leaves three unpaired steps. The witness table contains <!-- const:p_minus_4_orbits -->163<!-- /const --> scaling classes over <!-- const:p_minus_4_primes -->21<!-- /const --> primes from 11 through 97. The checker also makes <!-- const:sym_formula_checked -->396<!-- /const --> symmetric construction checks and <!-- const:replacement_checked -->956<!-- /const --> same-size replacement checks.

At 11, for zero-total sets containing 1 of sizes 5 through 8, the least counts of valid orders starting at 1 are <!-- const:p11_min_cyc -->12, 14, 120, 274<!-- /const -->. The incidence matrices for all <!-- const:p11_rank_def_checked -->34<!-- /const --> such sets have deficient rational rank.

For each size n from 5 through 23 maximize B = xy + xz + yz + xyz over positive x,y and nonnegative z summing to n−1. The maximum over n of the integer part of the square root of 16 B n^(n−3) / 4^(n−1) is <!-- const:cap23 -->929054117<!-- /const -->. The integer square roots of 11^11 and 3·13^12 / 16 are <!-- const:sym_cap22 -->534145<!-- /const --> and <!-- const:u3_cap23 -->2090069<!-- /const -->. These check arithmetic in proposed bounds only.

The [alternating sums](../README.md) give the gcd sequence <!-- const:gcd_seq_2_to_10 -->1, 1, 1, 1, 4, 28, 6, 2, 12<!-- /const -->. The last two values are <!-- const:gcd_n9 -->2<!-- /const --> and <!-- const:gcd_n10 -->12<!-- /const -->. The short check uses stored vectors for sizes 8–10. The full replay evaluates size 8 in the structured packet and runs this verifier with `--coefficients` to recompute sizes 9 and 10.
