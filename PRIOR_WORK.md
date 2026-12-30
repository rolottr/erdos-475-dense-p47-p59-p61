# Erdős #475 · Prior work checked 2026-12-30

The [question collected by Thomas Bloom](https://www.erdosproblems.com/475) asks for distinct nonempty partial sums. The sources below leave the **all-prime question open**. This release adds reproducible finite examples and tests of particular proposed arguments. It makes no claim to priority for a range of primes, set sizes or omissions.

## Status and formal records

All links and searches in this survey were checked on 2026-12-30. A tracker verdict describes that site's review.

* [Erdős Ledger API](https://erdosledger.com/api/problems/475) lists the overall question as open in its 2026-12-26 snapshot, release `9bb162059bdbf36ddfdc4f097f2b4684fc78dcbc`. [Erdős Problems AI](https://erdosproblems.ai/problems/475) also lists it as open. The sufficiently-large-prime result leaves an unspecified finite range.
* [Erdős Problem a Day](https://erdosproblemaday.com/problem/475) displays Decidable, with database date 2026-02-23. Its attempts cover special cases. [MathMining](https://mathmining.xyz/) indexes those submissions for #475. The table below records the submission dates and review labels.
* [Palomar](https://data.palomar-registry.org/api/v1/results?q=475) returned no result for the literal number. A [rearrangement search](https://data.palomar-registry.org/api/v1/results?q=rearrangement) found [The-Anh Vu-Le's formalization](https://palomar-registry.org/entry.html?id=PALOMAR-2026-10-02-000001) of Pham and Sauermann, registered 2026-10-02. Its size range depends on an asymptotic constant.
* [Formal Conjectures](https://github.com/google-deepmind/formal-conjectures/blob/384a0d0e79b08027ae992a3feda8fa75c794806a/FormalConjectures/ErdosProblems/475.lean) lists a research-open question. [PR 6430](https://github.com/google-deepmind/formal-conjectures/pull/6430) on 2026-12-11 and [PR 7032](https://github.com/google-deepmind/formal-conjectures/pull/7032) on 2026-12-12 supply the statement, checker and special cases including sizes through three and primes below eight. The archived Lean file matches upstream blob `658f8e84fc3e6042a4e145a8d21a5a1a759aca89` exactly. It contributes no new proof and is excluded.
* [BoltonBailey's review directory](https://github.com/BoltonBailey/formal-conjectures-ai-review/tree/f8283af4375fe25618d75b115a5e95e4513fb7dc/audits/FormalConjectures/ErdosProblems/475) has 18 JSON audits. The [main statement audit](https://github.com/BoltonBailey/formal-conjectures-ai-review/blob/f8283af4375fe25618d75b115a5e95e4513fb7dc/audits/FormalConjectures/ErdosProblems/475/Erdos475-erdos_475.json) confirms the prefix convention and open classification. A changed-file scan of [2,509 open upstream PRs](https://github.com/google-deepmind/formal-conjectures/pulls) and [two open review PRs](https://github.com/BoltonBailey/formal-conjectures-ai-review/pulls) found no match for the respective #475 paths. Larger file lists were paginated separately.

## Published and preprint results

Graham handled the full set. Bode and Harborth (2005) cover sizes $p-2,p-1$, Hicks, Ollis and Schmitt (2019) cover size $p-3$ with nonzero total, and Costa and Pellegrini (2020) cover sizes through 12. See the [Ledger bibliography](https://erdosledger.com/problems/475). [Costa, Della Fiore, Fontana and Vena](https://arxiv.org/abs/2603.20961) report bounds of 20 in general, 22 at total zero and 23 at total zero without opposite pairs.

Small-set progress includes Sawin's observation, [Kravitz](https://arxiv.org/abs/2407.01835), [Bedert and Kravitz](https://doi.org/10.1007/s11856-025-2871-6) and Costa and Della Fiore. The large-prime conclusion combines range results including [Pham and Sauermann](https://arxiv.org/abs/2602.15797), [Bedert, Bucić, Kravitz, Montgomery and Müyesser](https://arxiv.org/abs/2508.18254) and [Müyesser and Pokrovskiy](https://arxiv.org/abs/2204.09666). Related large-set results include [Kuang and Wang on abelian groups](https://arxiv.org/abs/2610.34424), [Nguyen, Tran and Vu](https://arxiv.org/abs/2610.40712) and [Kuang and Wang on finite groups](https://arxiv.org/abs/2612.02209). In particular, despite the broad wording of its abstract, [Nguyen, Tran and Vu, Theorems 1.3 and 1.5](https://arxiv.org/pdf/2610.40712#page=2) retain lower thresholds on the prime and on the set size respectively. None of these asymptotic statements alone gives a feasible stopping point for this enumeration.

## Computational overlap

[GitHub search for erdos-475](https://github.com/search?q=erdos-475&type=repositories) and [erdos_475](https://github.com/search?q=erdos_475&type=repositories) surfaced partial checks, search projects and a [proof candidate](https://github.com/Atomicium-org/graham-rearrangement-certificates) whose authors identify a remaining global coverage question. [Kajin-0](https://github.com/Kajin-0/erdos-475) also distinguishes finite verification from full closure. [Cameron Lyons](https://github.com/Cameron-Lyons/formal-math-lab/tree/main/erdos/475-graham-rearrangement) reports complete cases 41, 43, 47 and 53, and gives the zero-total reduction, two-pass construction and finite path-gluing arguments relevant here. See also [Sevcheck](https://github.com/Sevcheck/erdos-475), [apeirontrade](https://github.com/apeirontrade/erdos-475-check), [rosharma719](https://github.com/rosharma719/erdos475) and [star7js](https://github.com/star7js/erdos475) for bounded checks. Further overlapping computations include [Nicolás Iglesias Garcia at 41](https://github.com/nicogarrr/erdos-475-graham-p41), [erdos-lab](https://github.com/keshav55/erdos-lab) and the [size 13](https://github.com/swiri0921-bit/graham-13) and [size 14](https://github.com/Aleznox/erdos-475) projects. The [Palomar archive mirror](https://github.com/PalomarArchive/jose-ponce-1--erdos-problem-475--e665a30219fd) preserves commits of the Ponce Cerón project. Its existence alone gives no verdict on the all-prime question.

Josep Tormo Costa's [dense computations](https://github.com/jotorcos/erdos-475-results) include sizes 38–46 at 47 and 44–52 at 53. He also treated three and four omissions, and later studied conditions on minimal zero-sum subsets. Related formal work includes [Jose Antonio Ponce Cerón](https://github.com/jose-ponce-1/erdos-problem-475), [Bob Stolzberg](https://github.com/bstolzberg/erdos-475-pure-kernel) and [Adrián González Mesa](https://github.com/adriangmweb/erdos-475-five-omissions) on five omissions. These results overlap the three-omission witnesses here. [Juan Beltran's full case at 61](https://erdosproblemaday.com/submission/ycbhu4) received a verified verdict on 2026-12-26. [Nicolas Fernando Martini's original streams](https://erdosproblemaday.com/submission/qnfr76) were reviewed on 2026-12-26. This release retains those 28 layers unchanged.

## Submission index

All submissions below claim partial results. A verified verdict applies to the submitted scope. Some reviews distinguish theorems from searches that were only partly replayed.

| Submitted | Contributor | EPAD review | Submission |
| --- | --- | --- | --- |
| 2026-12-28 | Josep Tormo Costa | VERIFIED | [w45qx7](https://erdosproblemaday.com/submission/w45qx7) |
| 2026-12-28 | Josep Tormo Costa | VERIFIED | [3t3tye](https://erdosproblemaday.com/submission/3t3tye) |
| 2026-12-28 | Josep Tormo Costa | VERIFIED | [6rbe5w](https://erdosproblemaday.com/submission/6rbe5w) |
| 2026-12-28 | Josep Tormo Costa | VERIFIED | [3wgccc](https://erdosproblemaday.com/submission/3wgccc) |
| 2026-12-28 | Josep Tormo Costa | VERIFIED | [mmd626](https://erdosproblemaday.com/submission/mmd626) |
| 2026-12-28 | Josep Tormo Costa | VERIFIED | [attdpy](https://erdosproblemaday.com/submission/attdpy) |
| 2026-12-28 | Josep Tormo Costa | PARTIAL | [mppn94](https://erdosproblemaday.com/submission/mppn94) |
| 2026-12-28 | Josep Tormo Costa | PARTIAL | [vctx75](https://erdosproblemaday.com/submission/vctx75) |
| 2026-12-28 | Josep Tormo Costa | PARTIAL | [v4dke5](https://erdosproblemaday.com/submission/v4dke5) |
| 2026-12-27 | Josep Tormo Costa | PARTIAL | [5an3mb](https://erdosproblemaday.com/submission/5an3mb) |
| 2026-12-27 | Josep Tormo Costa | PARTIAL | [wjbtw6](https://erdosproblemaday.com/submission/wjbtw6) |
| 2026-12-27 | Josep Tormo Costa | VERIFIED | [nfja4q](https://erdosproblemaday.com/submission/nfja4q) |
| 2026-12-27 | Josep Tormo Costa | VERIFIED | [tsbafc](https://erdosproblemaday.com/submission/tsbafc) |
| 2026-12-27 | Josep Tormo Costa | VERIFIED | [duaczd](https://erdosproblemaday.com/submission/duaczd) |
| 2026-12-27 | Josep Tormo Costa | VERIFIED | [dbcrmv](https://erdosproblemaday.com/submission/dbcrmv) |
| 2026-12-26 | Bob Stolzberg | VERIFIED | [8wf9tr](https://erdosproblemaday.com/submission/8wf9tr) |
| 2026-12-25 | Juan Beltran | VERIFIED | [ycbhu4](https://erdosproblemaday.com/submission/ycbhu4) |
| 2026-12-26 | Josep Tormo Costa | VERIFIED | [84x29j](https://erdosproblemaday.com/submission/84x29j) |
| 2026-12-26 | Nicolas Fernando Martini | VERIFIED | [qnfr76](https://erdosproblemaday.com/submission/qnfr76) |
| 2026-12-25 | Josep Tormo Costa | VERIFIED | [fg7ew5](https://erdosproblemaday.com/submission/fg7ew5) |
| 2026-12-23 | Adrián González Mesa | VERIFIED | [bw8ege](https://erdosproblemaday.com/submission/bw8ege) |
| 2026-12-22 | Jose Antonio Ponce Cerón | VERIFIED | [j4u5dp](https://erdosproblemaday.com/submission/j4u5dp) |
| 2026-12-22 | Josep Tormo Costa | VERIFIED | [s5rq2u](https://erdosproblemaday.com/submission/s5rq2u) |
| 2026-12-22 | thealex9817 | VERIFIED | [9xsqmz](https://erdosproblemaday.com/submission/9xsqmz) |
| 2026-12-21 | Josep Tormo Costa | VERIFIED | [hx29xm](https://erdosproblemaday.com/submission/hx29xm) |
| 2026-12-21 | Josep Tormo Costa | VERIFIED | [z66cvq](https://erdosproblemaday.com/submission/z66cvq) |
| 2026-12-21 | jartox11 | PARTIAL | [g3xmhq](https://erdosproblemaday.com/submission/g3xmhq) |
| 2026-12-21 | Nicolás Iglesias Garcia | VERIFIED | [see4pe](https://erdosproblemaday.com/submission/see4pe) |
| 2026-12-21 | Nicolás Iglesias Garcia | VERIFIED | [kup9qg](https://erdosproblemaday.com/submission/kup9qg) |
| 2026-11-30 | Antoine MENAUGES | PARTIAL | [nj4fwz](https://erdosproblemaday.com/submission/nj4fwz) |
