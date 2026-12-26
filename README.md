# Erdős Problem #475 — Exhaustive Stream-Verified Graham Rearrangements for $p = 47$ ($|A| = 37\text{–}46$), $p = 59$ ($|A| = 50\text{–}58$), and $p = 61$ ($|A| = 52\text{–}60$)

[Erdős Problem #475](https://www.erdosproblems.com/475) (Graham's rearrangement conjecture) asks whether, for every prime $p$ and every nonempty subset $A \subseteq \mathbb{F}_p \setminus \{0\}$, there exists an ordering $A = (a_1, \dots, a_t)$ such that all nonempty partial sums $s_m = \sum_{j=1}^m a_j \pmod p$ ($1 \le m \le t$) are pairwise distinct. The empty partial sum is excluded (matching `Erdos475.ValidOrdering` in `FormalConjectures/ErdosProblems/475.lean`), so an intermediate or total partial sum may be $0$.

The general conjecture remains **open** (decidable, following Pham–Sauermann 2026). This repository provides a **100% deterministic, dual-verified computational certification** covering **<!-- const:grand_orbits_total -->120056587<!-- /const -->** multiplicative orbits (**<!-- const:grand_raw_sets_total -->6690953379<!-- /const -->** distinct subsets across <!-- const:layer_count -->28<!-- /const --> layers), including **<!-- const:new_orbits_total -->112982990<!-- /const -->** orbits (**<!-- const:new_raw_sets_total -->6365578864<!-- /const -->** subsets) beyond the earlier verified $p = 47$ ($k \le 8$) and $p = 53$ dense-layer baselines. **Prior-work note:** an Erdős Problem a Day submission received on 25 December 2026 also claims all of $p = 61$.

## Headline Results

1. **Baseline match ($p = 47$, $38 \le |A| \le 46$, $k = 0\text{–}8$ omissions):** Reproduces the verified orbit and raw-set counts of Josep Tormo Costa (`z66cvq`, 22 Dec 2026) identically: **<!-- const:p47_baseline_orbits -->7073597<!-- /const -->** orbits covering **<!-- const:p47_baseline_raw_sets -->325374515<!-- /const -->** subsets.
2. **New deep layer at $p = 47$, $|A| = 37$ ($k = 9$ omissions):** Certifies every 37-element subset of $\mathbb{F}_{47}^\times$ (**<!-- const:p47_k9_orbits -->23950355<!-- /const -->** orbits covering **<!-- const:p47_k9_raw_sets -->1101716330<!-- /const -->** subsets, extending $p = 47$ to **<!-- const:p47_total_orbits -->31023952<!-- /const -->** orbits / **<!-- const:p47_total_raw_sets -->1427090845<!-- /const -->** subsets — the first 9-omission layer certified for any prime $p \ge 47$).
3. **New prime $p = 59$, $50 \le |A| \le 58$ ($k = 0\text{–}8$ omissions):** Certifies **<!-- const:p59_total_orbits -->39017476<!-- /const -->** orbits covering **<!-- const:p59_total_raw_sets -->2262985711<!-- /const -->** subsets (strictly beyond the $p = 53$ dense-layer baseline `s5rq2u`).
4. **Prime $p = 61$, $52 \le |A| \le 60$ ($k = 0\text{–}8$ omissions):** Certifies **<!-- const:p61_total_orbits -->50015159<!-- /const -->** orbits covering **<!-- const:p61_total_raw_sets -->3000876823<!-- /const -->** subsets (note: an Erdős Problem a Day submission received on 25 December 2026 also claims all of $p = 61$).

Canonical manifest digest (`witnesses.json`, including <!-- const:sample_witness_count -->14<!-- /const --> concrete high-layer and zero-sum explicit orderings): `<!-- const:witnesses_sha256 -->d12f599cbbbc5a0b6268ba48a9c79c54e3a907b55993ed8050b7b1c4dd034c57<!-- /const -->`.

## Complete Certified Layer Table & Deterministic Stream Digests

| Prime $p$ | Primitive root $g$ | Omissions $k$ | Size $|A|$ | Multiplicative orbits | Raw sets $\binom{p-1}{k}$ | Status | Deterministic stream SHA-256 (prefix) |
|---:|---:|---:|---:|---:|---:|---|---|
| 47 | 5 | 0–8 | 38–46 | 7,073,597 | 325,374,515 | Baseline match (`z66cvq`) | see `witnesses.json` |
| **47** | **5** | **9** | **37** | **23,950,355** | **1,101,716,330** | **New ($k=9$)** | `2e5de0d137df2507...` |
| 59 | 2 | 0–5 | 53–58 | 86,887 | 5,038,954 | Covered by `k <= 5` | see `witnesses.json` |
| **59** | **2** | **6** | **52** | **697,914** | **40,475,358** | **New ($p=59$)** | `b618696f5b73e086...` |
| **59** | **2** | **7** | **51** | **5,184,036** | **300,674,088** | **New ($p=59$)** | `791b07650279406a...` |
| **59** | **2** | **8** | **50** | **33,048,639** | **1,916,797,311** | **New ($p=59$)** | `f94fe19814fe1726...` |
| 61 | 2 | 0–5 | 55–60 | 99,764 | 5,985,198 | Covered by `k <= 5` | see `witnesses.json` |
| **61** | **2** | **6** | **54** | **834,472** | **50,063,860** | **Verified ($p=61$; see note)** | `dcea37cb1fce8210...` |
| **61** | **2** | **7** | **53** | **6,436,782** | **386,206,920** | **Verified ($p=61$; see note)** | `d42f45b14bf20fe4...` |
| **61** | **2** | **8** | **52** | **42,644,141** | **2,558,620,845** | **Verified ($p=61$; see note)** | `b2fa886c78f714aa...` |

All 28 full 64-character SHA-256 stream digests are recorded in `witnesses.json` and reproduce bit-for-bit identically on both Linux x86_64 (`gcc`) and macOS ARM64 (`clang`).

## Dual Independent Architecture & Zero-Trust Verification

Because scalar multiplication by any $m \in \mathbb{F}_p^\times$ maps a valid ordering $(a_1, \dots, a_t)$ of $A$ to a valid ordering $(m a_1, \dots, m a_t)$ of $m A$, it suffices to witness one canonical representative per multiplicative orbit of complements $C = \mathbb{F}_p^\times \setminus A$ of size $k$.

1. **Generator (`solve475.c`):** Enumerates rotation-minimal $k$-bit exponent masks in **strictly increasing numeric order** and finds a concrete valid ordering of $A = \mathbb{F}_p^\times \setminus C$ via zigzag greedy + `total_sum`-pruned 64-bit bitmask DFS. Streams binary records `(uint64_t exp_mask, uint8_t perm[t])` directly to stdout with zero disk bloat.
2. **Independent stream verifier (`independent/verify475_stream.c`):** Zero shared code. Independently checks primality of $p$, verifies that $g$ has full order $p - 1$, confirms every record mask is strictly increasing (zero duplicates) and rotation-minimal (at most one rep per orbit), computes each exact orbit size directly in **residue space** via $(g^d) C \equiv C \pmod p$, checks every concrete permutation against the Formal Conjectures definition (`Nodup`, exact set $A$, all $t$ nonempty partial sums pairwise distinct mod $p$), and verifies at EOF that total records equal Burnside's formula and total orbit sizes equal exact $\binom{p-1}{k}$. Exits `10` with `VIOLATION:` on any fault.
3. **Fast Python verifiers (`verify.py` & `independent/crosscheck.py`):** Stdlib-only Python 3.9+ scripts (< 2 s) checking exact Burnside/binomial coverage, all archived high-layer/zero-sum concrete witnesses, exhaustive pure-Python $k = 0\text{–}2$ runs, live C pipe replay on $k = 0\text{–}4$ with exact SHA-256 checks, and direction-aware planted-fault negative controls on both Python and C verifiers.

## Reproduce

### Fast check (< 2 seconds, Python stdlib + C compiler)

```sh
python3 verify.py
python3 verify.py --self-test
python3 independent/crosscheck.py
```

### Full zero-disk stream replay (all 120,056,587 orbits, ~6 min on 2 cores)

```sh
cc -O3 -o /tmp/solve475 solve475.c
cc -O3 -o /tmp/verify475_stream independent/verify475_stream.c

# Example: replay and verify the new p=47, |A|=37 (k=9) layer (23,950,355 orbits, ~27s):
/tmp/solve475 47 9 1 | /tmp/verify475_stream 47 9

# Replay all new layers for p=59 (k=6..8) and p=61 (k=6..8):
for k in 6 7 8; do /tmp/solve475 59 $k 1 | /tmp/verify475_stream 59 $k; done
for k in 6 7 8; do /tmp/solve475 61 $k 1 | /tmp/verify475_stream 61 $k; done
```

## Context & Credits

Prior work and live frontier checked on 25 December 2026:
- Erdős Problem #475: [erdosproblems.com/475](https://www.erdosproblems.com/475), [erdosproblemaday.com/problem/475](https://erdosproblemaday.com/problem/475), `FormalConjectures/ErdosProblems/475.lean`.
- Literature: Bode & Harborth (2005, $|A| \ge p - 2$), Hicks, Ollis & Schmitt (2018, $|A| = p - 3$), Costa & Pellegrini (2020, $|A| \le 12$), Kravitz (2024), Bedert & Kravitz (2024), Pham & Sauermann (arXiv:2602.15797, all sufficiently large primes), Costa, Della Fiore, Fontana & Vena (arXiv:2603.20961, $|A| \le 20$).
- December 2026 EPAD computational/Lean milestones: `g3xmhq` ($p \le 43$), Josep Tormo Costa (`z66cvq`: $p = 47, 38 \le |A| \le 46$; `s5rq2u`: $p = 53, 44 \le |A| \le 52$; `hx29xm`: $k = 3, 4$), Adrián González Mesa (`bw8ege`: $k = 5$ omissions for all primes $p \ge 7$), and a separate EPAD submission received on 25 December 2026 claiming all of $p = 61$.

## Provenance & Scope

- **Scope:** Partial computational verification of dense layers only; Erdős Problem #475 remains open for general primes and intermediate subset sizes.
- **License:** MIT.
