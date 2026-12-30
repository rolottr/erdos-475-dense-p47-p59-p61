# Check scope

These checks test the arithmetic of two published parameter choices and two finite counterexamples to a repair rule. They say nothing against Graham's conjecture.

For [BBKMM, Theorem 9.11](https://arxiv.org/pdf/2508.18254#page=38), taking γ = 2⁻²⁰ gives log₂ p ≥ <!-- const:bits -->20971520<!-- /const --> from just ε = p^(−γ) ≤ 2⁻²⁰. In [Pham–Sauermann §5](https://arxiv.org/pdf/2602.15797#page=16) set α = γ, so D = ⌈3/α⌉ = <!-- const:D -->3145728<!-- /const -->. Since D > 2²¹, their D^(14D²) term alone gives log₂ Cα > <!-- const:exponent -->2909307767095296<!-- /const -->. These are necessary sizes for those substitutions, without any sufficiency claim.

The two inputs in P1 in verify.py came from the companion search. Each is a prime, an ordered zero-total simple cycle, a pair splitting its first step and a radius. The checker verifies the input and rules out repairs from both orientations of the split. At 19 the radius is one (<!-- const:trials19 -->158<!-- /const --> swap sequences including empty); at 37 it is two (<!-- const:trials37 -->379322<!-- /const --> sequences including repetitions). Each swap may exchange any two positions. A cyclic change of base point only translates all vertices and relabels positions.

For a second swap at positions i < j, exactly the prefix sums at zero-based indices i through j−1 change by a common additive constant. Each equal pair must have exactly one member in this range. Give each tested equality one bit. A cut at i has a bit set if exactly one endpoint is strictly before i. The two cuts must have complementary masks, so the script may skip every other second swap. It checks every remaining candidate directly. When a vertex occurs more than twice, testing pairs with its first copy still gives necessary conditions.

Run python3 verify.py --plant for a deliberate false claim at radius two modulo 19. Swaps (0,2) then (0,3) repair the forward split. The expected status is 10. Run with --self-test to restore radius one after detecting this violation. The normal invocation checks both reported instances.
