# Restricted moves and selected orderings

The verifier checks one saved order at each of <!-- const:WAVE1_PRIMES -->19<!-- /const --> primes. A separate breadth-first search identifies words up to rotation. Starting from the given splits, the defect-one component at 29 has <!-- const:P2_COMP_P29 -->8<!-- /const --> states. The components at 101 for lengths 93 and 95 have <!-- const:P2_COMP_P101_T93 -->42<!-- /const --> and <!-- const:P2_COMP_P101_T95 -->90<!-- /const --> states. Both orientations of each split belong to the same component, with no defect-zero exit.

For the weighted second moment at 127, the projected ratios rounded to six places are <!-- const:P5_MOMENT_BARRIER_T -->1.992638<!-- /const --> using the count alone and <!-- const:P5_MOMENT_BARRIER_TE1 -->2.008618<!-- /const --> after adding adjacent-pair information. The decisions use exact rational comparisons. See the [derivation](../moment_checks/bounds.md).

At 19 the specified four steps give <!-- const:P7_K4_SUPPORTS -->11<!-- /const --> distinct interior supports. At 23 the eight-step example gives <!-- const:P7_P23_K8_SUPPORTS -->6887<!-- /const -->. Binary elimination stops after <!-- const:P7_P23_D14_F2_RANK -->1717<!-- /const --> independent rows in dimension 14 and <!-- const:P7_P23_D15_F2_RANK -->3218<!-- /const --> in dimension 15. See the [separate exterior-product computation](../rank_checks/triangular.md).

The verifier also checks the split and cyclic shuffle obstructions, including a restricted double cut at 19. That cut takes a rotation or reversal of each cycle, concatenates their initial segments of length one less than the cycle lengths and appends the two remaining steps in cycle order. Failure only excludes that move.
