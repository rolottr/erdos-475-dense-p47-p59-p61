# Erdős #475 · Graham rearrangements in prime fields

Nicolas Fernando Martini · nmartini.dev@gmail.com · v0.2.0

[Erdős Problem #475](https://www.erdosproblems.com/475) (Graham's rearrangement conjecture) asks whether, for every prime $p$ and every nonempty subset $A \subseteq \mathbb{F}_p \setminus \{0\}$, there exists an ordering $A = (a_1, \dots, a_t)$ such that all nonempty partial sums $s_m = \sum_{j=1}^m a_j \pmod p$ ($1 \le m \le t$) are pairwise distinct. The empty partial sum is excluded (matching `Erdos475.ValidOrdering` in `FormalConjectures/ErdosProblems/475.lean`), so an intermediate or total partial sum may be $0$.

**The all-prime question remains open.** This release adds explicit orderings and finite tests of proof strategies. It adds no dense layer to the v0.1.0 table. The empty set has the empty ordering. See [prior work and overlap](PRIOR_WORK.md) for the status checked on 2026-12-30.

## What v0.2.0 adds

| Evidence | What the verifier checks |
| --- | --- |
| [Structured sets](gate0/r1/report.md) | Regenerates 5,798 orderings at 19 primes from 17 through 97 and 86 calibration rows through 7. |
| [Three deleted residues](gate0/r1_falsifier/report.md) | Checks 163 scaling orbits at 21 primes from 11 through 97. The three deleted residues are distinct, nonzero and sum to zero. This is a known case. |
| [Campaign 22](gate0/campaign/report.md) | Checks 19 selected sets at primes from 29 through 127, including a 120-step order at 127. The samples give no bound on untested sets. |
| [Split repairs](gate0/obstruction_checks/obstructions.md) | One arbitrary swap at 19 and two at 37 can be insufficient. Cyclic adjacent swaps allowing at most one duplicate leave closed components of sizes 8, 42 and 90 in the companion campaign check. |
| [Gluing](gate0/gluing_checks/obstructions.md) | Two prescribed cycles can resist all cyclic shuffles. At 23, only 160,928 of 352,716 regions support a path in one example with opposite pairs. |
| [Moments](gate0/moment_checks/bounds.md) | At 127 a weighted second-moment argument for the specified 12 steps cannot certify a strict majority. |
| [Exterior products](gate0/rank_checks/triangular.md) | For one skew eight-element set at 23, 8,024 paths yield 6,887 interior supports. Binary elimination gives rank lower bounds of 1,717 and 3,218 in dimensions 14 and 15. |

The failed repairs concern prescribed moves. None rules out an unrestricted ordering. The skew majority and general rank estimates remain open here. The packages contain no Lean proof or new Lean declarations.

## Verify the release

On Linux with Bash, Python 3.11 or later, GCC, G++ with C++20 and OpenMP, and GNU coreutils, run

```sh
./verify.sh
```

This replays every stream with its SHA-256, compiles the small-prime and witness generators, and runs all seven [Gate-0 packets](gate0/README.md) with negative and restored controls. Allow several minutes. Temporary builds and generated files stay outside the checkout. The final checksum list covers all tracked files except itself.

## Dense coverage inherited from v0.1.0

The original streams cover **<!-- const:grand_orbits_total -->120056587<!-- /const -->** multiplicative orbits (**<!-- const:grand_raw_sets_total -->6690953379<!-- /const -->** distinct subsets across <!-- const:layer_count -->28<!-- /const --> layers), including **<!-- const:new_orbits_total -->112982990<!-- /const -->** orbits (**<!-- const:new_raw_sets_total -->6365578864<!-- /const -->** subsets) outside the $p=47$, $k\le 8$ baseline. Here $k=p-1-|A|$. The legacy verifier calls this difference “NEW FRONTIER”. It measures overlap with that baseline only. [Juan Beltran](https://erdosproblemaday.com/submission/ycbhu4) covers all of $p=61$, and [Cameron Lyons](https://github.com/Cameron-Lyons/formal-math-lab/tree/main/erdos/475-graham-rearrangement) reports full coverage at 47 and 53.

1. **Baseline match ($p = 47$, $38 \le |A| \le 46$, $k = 0\text{–}8$ omissions):** Reproduces the verified orbit and raw-set counts of Josep Tormo Costa (`z66cvq`, reviewed 22 Dec 2026) identically: **<!-- const:p47_baseline_orbits -->7073597<!-- /const -->** orbits covering **<!-- const:p47_baseline_raw_sets -->325374515<!-- /const -->** subsets.
2. **Dense layer at $p = 47$, $|A| = 37$ ($k = 9$ omissions):** Certifies every 37-element subset of $\mathbb{F}_{47}^\times$ (**<!-- const:p47_k9_orbits -->23950355<!-- /const -->** orbits covering **<!-- const:p47_k9_raw_sets -->1101716330<!-- /const -->** subsets, extending $p = 47$ to **<!-- const:p47_total_orbits -->31023952<!-- /const -->** orbits / **<!-- const:p47_total_raw_sets -->1427090845<!-- /const -->** subsets).
3. **Prime $p = 59$, $50 \le |A| \le 58$ ($k = 0\text{–}8$ omissions):** Certifies **<!-- const:p59_total_orbits -->39017476<!-- /const -->** orbits covering **<!-- const:p59_total_raw_sets -->2262985711<!-- /const -->** subsets (strictly beyond the $p = 53$ dense-layer baseline `s5rq2u`).
4. **Prime $p = 61$, $52 \le |A| \le 60$ ($k = 0\text{–}8$ omissions):** Certifies **<!-- const:p61_total_orbits -->50015159<!-- /const -->** orbits covering **<!-- const:p61_total_raw_sets -->3000876823<!-- /const -->** subsets.

Canonical manifest digest (`witnesses.json`, including <!-- const:sample_witness_count -->14<!-- /const --> concrete high-layer and zero-sum explicit orderings): `<!-- const:witnesses_sha256 -->d12f599cbbbc5a0b6268ba48a9c79c54e3a907b55993ed8050b7b1c4dd034c57<!-- /const -->`.

## Complete Certified Layer Table & Deterministic Stream Digests

| Prime $p$ | Primitive root $g$ | Omissions $k$ | Size $t$ | Multiplicative orbits | Raw sets $\binom{p-1}{k}$ | Status | Deterministic stream SHA-256 (prefix) |
|---:|---:|---:|---:|---:|---:|---|---|
| 47 | 5 | 0–8 | 38–46 | 7,073,597 | 325,374,515 | Baseline match (`z66cvq`) | see `witnesses.json` |
| **47** | **5** | **9** | **37** | **23,950,355** | **1,101,716,330** | **Verified ($k=9$)** | `2e5de0d137df2507...` |
| 59 | 2 | 0–5 | 53–58 | 86,887 | 5,038,954 | Covered by `k <= 5` | see `witnesses.json` |
| **59** | **2** | **6** | **52** | **697,914** | **40,475,358** | **Verified ($p=59$)** | `b618696f5b73e086...` |
| **59** | **2** | **7** | **51** | **5,184,036** | **300,674,088** | **Verified ($p=59$)** | `791b07650279406a...` |
| **59** | **2** | **8** | **50** | **33,048,639** | **1,916,797,311** | **Verified ($p=59$)** | `f94fe19814fe1726...` |
| 61 | 2 | 0–5 | 55–60 | 99,764 | 5,985,198 | Covered by `k <= 5` | see `witnesses.json` |
| **61** | **2** | **6** | **54** | **834,472** | **50,063,860** | **Verified ($p=61$; see note)** | `dcea37cb1fce8210...` |
| **61** | **2** | **7** | **53** | **6,436,782** | **386,206,920** | **Verified ($p=61$; see note)** | `d42f45b14bf20fe4...` |
| **61** | **2** | **8** | **52** | **42,644,141** | **2,558,620,845** | **Verified ($p=61$; see note)** | `b2fa886c78f714aa...` |

All 28 full 64-character SHA-256 stream digests are recorded in `witnesses.json` and reproduce bit-for-bit identically on both Linux x86_64 (`gcc`) and macOS ARM64 (`clang`).

## How the dense streams are checked

Because scalar multiplication by any $m \in \mathbb{F}_p^\times$ maps a valid ordering $(a_1, \dots, a_t)$ of $A$ to a valid ordering $(m a_1, \dots, m a_t)$ of $m A$, it suffices to witness one canonical representative per multiplicative orbit of complements $C = \mathbb{F}_p^\times \setminus A$ of size $k$.

1. **Generator (`solve475.c`):** Enumerates rotation-minimal $k$-bit exponent masks in **strictly increasing numeric order** and finds a concrete valid ordering of $A = \mathbb{F}_p^\times \setminus C$ via zigzag greedy + `total_sum`-pruned 64-bit bitmask DFS. Streams binary records `(uint64_t exp_mask, uint8_t perm[t])` directly to stdout with zero disk bloat.
2. **Independent stream verifier (`independent/verify475_stream.c`):** Zero shared code. Independently checks primality of $p$, verifies that $g$ has full order $p - 1$, confirms every record mask is strictly increasing (zero duplicates) and rotation-minimal (at most one rep per orbit), computes each exact orbit size directly in **residue space** via $(g^d) C \equiv C \pmod p$, checks every concrete permutation against the Formal Conjectures definition (`Nodup`, exact set $A$, all $t$ nonempty partial sums pairwise distinct mod $p$), and verifies at EOF that total records equal Burnside's formula and total orbit sizes equal exact $\binom{p-1}{k}$. Exits `10` with `VIOLATION:` on any fault.
3. **Fast Python verifiers (`verify.py` & `independent/crosscheck.py`):** Stdlib-only Python 3.9+ scripts (< 2 s) checking exact Burnside/binomial coverage, all archived high-layer/zero-sum concrete witnesses, exhaustive pure-Python $k = 0\text{–}2$ runs, live C pipe replay on $k = 0\text{–}4$ with exact SHA-256 checks, and direction-aware planted-fault negative controls on both Python and C verifiers.

## Quick checks for v0.1.0

### Fast check (< 2 seconds, Python stdlib + C compiler)

```sh
python3 verify.py
python3 verify.py --self-test
python3 independent/crosscheck.py
```

## License and citation

Released under the [MIT License](LICENSE). See [CITATION.cff](CITATION.cff).
