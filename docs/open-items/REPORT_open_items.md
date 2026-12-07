# Three open items: unlabelled candidates, H2 completion, generator tightening

Date: 2026-12-07. Repository state: commit `8a7a728`. Exact integer / rational arithmetic, pure Python standard library.
Not re-run and not re-checked here: H3′, R1–R24, the 13 extra 1/π series.

## 0. Verdicts

| item | verdict | numbers |
|---|---|---|
| Task 1 — 81 + 46 series, two-term reduction with an expanded library | 9 accounted for, **118 NOT REDUCED** | LABELLED 5, REDUCED 3, same series listed twice 1, NOT REDUCED 118 of 127 |
| Task 2 — H2 with one more variable | relations **generated** for degrees 13, 17, 19, 29 (and 79); `G₂₉`, `G₇₉` **generated** | 12 degrees run, 12 relations, each re-checked exactly |
| Task 3 — one pre-declared tightening rule | **FAIL** | 15 of 17 targets, 99 candidates (ceiling 25) |

Nothing in this report is claimed to be new. "NOT REDUCED" and "unlabelled" mean "not explained by this library and this rule".

## 1. Task 1 — the 81 unlabelled generator candidates and the 46 unmatched class-M series of grammar A

Script `ramanujan_reduce_candidates.py`, log `ramanujan_reduce_candidates_log.txt` (120 s).

**Targets.** Both sets were rebuilt from the project's own code and have the expected sizes: generator 78 parents / 302 neighbours /
133 class-M / **81 unlabelled** (G01–G81); grammar A class M 69 / labelled 21 / sparse false-theta type 2 / **46 unmatched** (A01–A46).
One series occurs in both sets (A26 = G35), so there are 126 distinct series.

**Expanded pool: 455 known objects.**

- the pool of `ramanujan_r1_and_residuals.py` PART C (products of grammar X, survey identities, labelled series, eta-quotient
  multiples and partial thetas of the probe log), and the residuals R1–R24;
- named functions: the 17 of the letter, the 32 of the library (orders 2, 3, 5, 6, 8, 10), Andrews 2012 (1.14) with its companion,
  and five additions read in Hickerson–Mortenson, arXiv:1208.1421, section 4: `ρ` (3rd), `λ`, `γ`, `φ₋`, `ψ₋` (6th).
  The added `ρ` was checked against Watson's relation `2ρ(q) + ω(q) = 3ψ(q³)²/(q²;q²)_∞` (exact to `q^400`);
- from the generator: its 78 parents, its class-P neighbours, its labelled candidates;
- closure under `q → −q` (all) and `q → ±q²` (named functions).
- **Not added:** `μ` (6th order; its series needs an Abel-type mean), the third-order `ξ`, `σ` of Gordon–McIntosh and further
  functions of Andrews 2012 (no definition read this round), Guillera's 1/π tables (they contain no q-series; not relevant).

**Rule: PART C, unchanged.** `U = c·q^s·K + c′·q^{s′}·K′ + const`, with `c ∈ {±1, ±2, ±½}`, `s ∈ 0..3`, verified exactly to `q^600`.

| target | verdict | exact statement (to `q^600`) |
|---|---|---|
| G01 `Σ q^{n²}(q;q)_n/(q³;q³)_n` | LABELLED | `γ(q)`, sixth order |
| G06 `Σ q^{2n²+2n}(−q;q²)_{n+1}/((q;q²)_{n+1}(q⁴;q⁴)_{n+1})` | LABELLED | `2·K − 1`, `K` a class-P neighbour (a product) |
| G08 `Σ q^{2n²+2n}(−q²;q⁴)_{n+1}/((q⁴;q⁴)_{n+1}(q²;q⁴)_{n+1})` | LABELLED | `2·K − 1`, `K = Σ q^{n²+n}(−q²;q²)_n/(q²;q²)_n` (a product of grammar X) |
| G20 `Σ q^{n²+2n}(q;q²)_n/(q⁴;q⁴)_n` | LABELLED | eta-quotient × `ν(q)` (labelled series of the probe log) |
| G71 `Σ (−1)^n q^{n²+2n}(−q;q²)_n/(q⁴;q⁴)_n` | LABELLED | eta-quotient × `ν(−q)` |
| A15 `Σ q^{n²+n}/((−q;q)_n(q;q²)_n)` | REDUCED | `2 − ℱ₀(q) + ℱ₁(q)`, seventh order, `ℱ₁ = Σ_{n≥1} q^{n²}/(q^n;q)_n` |
| A20 `Σ q^{n²+n}(−q²;q²)_n/(q;q²)_n` | REDUCED | `T₁(−q) − q^{−1}·T₀(−q)`, eighth order |
| A22 `Σ q^{n²+n}(−q²;q²)_n/(−q;q²)_n` | REDUCED | `T₁(q) + q^{−1}·T₀(q)`, eighth order |
| A26 | same series as G35 | — |
| the other 118 (76 of G, 42 of A) | **NOT REDUCED** | exact series listed one by one in the log |

Among the 118: 22 mirror pairs `U_i(q) ~ U_j(−q)`; none is linked to another target modulo a known object; none has a stage-4
table hit (Hecke-type / Appell–Lerch / `f_{a,b,c}` lookup, exact to `q^600`).

**Supplementary pass** (declared in the script header, not part of the PART C rule): `r(q)·U = c·q^s·K + p(q)` with
`r ∈ {1 ± q^j, j = 1..4}`. Two hits: `(1 + q)·A09 = 1 + q·ν(−q)` and `(1 − q)·A11 = 1 − q·ν(q)`, where
`A09 = Σ q^{n²+n}/(q;q²)_n` and `A11 = Σ q^{n²+n}/(−q;q²)_n`. That leaves **116 series with no relation of any kind tested here**.

**Literature check and Bailey-pair proof for the NOT REDUCED series: not done, and partly not possible.**

- For a NOT REDUCED series this project has no identity at all: no right-hand side, no table hit. There is nothing to prove with a
  Bailey pair, and no proof was attempted or invented.
- A literature check "as for R1" needs either an identity or a per-series search. I ran two spot searches (exact strings below) for
  A14 `Σ q^{n²+n}/(−q;q)_n²` and A05 `Σ q^{n²}/(q;q²)_n²`; the result snippets contained neither. That is not a negative finding.
  For all 116: **[TODO: RESULT]**, and **[CITATION NEEDED]** for any statement about whether they occur in the literature.
- What the result does show: the two-term rule is a weak tool on this set. It finds contiguity in the summation index and little
  else; G01, A09, A11 and A15 show that some of these series are named functions in a form the old library could not see.

Search strings: `"q^{n(n+1)}" "(-q;q)_n^2" sum mock theta function third order companion f(q) "\sum_{n=0}^\infty \frac{q^{n(n+1)}}{(-q;q)_n^2}"`
and `"\frac{q^{n^2}}{(q;q^2)_n^2}" OR "q^{n^2}/(q;q^2)_n^2" sum mock theta Hecke-type double sum`.

## 2. Task 2 — H2 with one more variable

Script `ramanujan_h2_weber.py`, log `ramanujan_h2_weber_log.txt` (95 s). Everything below was fixed in the script header before the run.

**Old set (on record):** `P = (αβ)^{1/8}`, `Q = ((1−α)(1−β))^{1/8}`, `R = (αβ(1−α)(1−β)/256)^{1/24}`, monomials of weight ≤ 4.
No relation for degrees 13, 17, 19, 29; `G₂₉`, `G₇₉` not generated.

**Expanded set: one new variable,** `S = (β(1−β)/(α(1−α)))^{1/24}`, the quotient analogue of `R`, used through

    u = (16/(α(1−α)))^{1/24},   v = (16/(β(1−β)))^{1/24},   u·v = 1/R,   u/v = S.

`P` and `Q` are not used. **Search space, the same for every degree n:** all integer relations `Σ c_ij u^i v^j = 0` with `0 ≤ i, j ≤ n+1`.
Each relation is solved modulo `2^127 − 1`, lifted to integers and re-checked exactly on 80 further coefficients.

| degree | old set | new set | class invariant from the fixed point `u = v` |
|---|---|---|---|
| 5 (control) | relation | relation, 4 monomials | `x = G⁴`: `x² − x − 1 = 0` |
| 7 (control) | relation | relation, 5 monomials | `x = 2^{−1/4}G`: `x − 1 = 0` |
| 11 (control) | relation | relation, 8 monomials | `x = 2^{1/4}G`: `x³ − 2x² + 2x − 2 = 0` |
| **13** | no relation | **relation, 10 monomials** | `x = G⁴`: `x² − 3x − 1 = 0` |
| **17** | no relation | **relation, 15 monomials** | `x = G⁴`: `x⁴ − 5x³ + 4x² − 5x + 1 = 0` |
| **19** | no relation | **relation, 18 monomials** | `x = 2^{1/4}G`: `x³ − 2x − 2 = 0` |
| 23 (control) | relation | relation, 25 monomials | `x = 2^{−1/4}G`: `x³ − x − 1 = 0` |
| **29** | no relation | **relation, 34 monomials** | `x = G⁴`: `x⁶ − 9x⁵ + 5x⁴ + 2x³ − 5x² − 9x − 1 = 0` |
| 31 (control) | relation | relation, 43 monomials | `x = 2^{−1/4}G`: `x³ − x² − 1 = 0` |
| 47 (control) | relation | relation, 93 monomials | `x = 2^{−1/4}G`: `x⁵ − x³ − 2x² − 2x − 1 = 0` |
| 71 (control) | relation | relation, 213 monomials | `x = 2^{−1/4}G`: `x⁷ − 2x⁶ − x⁵ + x⁴ + x³ + x² − x − 1 = 0` |
| **79** | not run | **relation, 263 monomials** | `x = 2^{−1/4}G`: `x⁵ − 3x⁴ + 2x³ − x² + x − 1 = 0` |

Degrees that still generate no relation with the new set: **none** of those run. With the old set alone, 13, 17, 19, 29 still have none.

The degree-13 relation in full:

    u¹⁴ + v¹⁴ + 13(u²v¹² + u¹²v²) + 52(u⁴v¹⁰ + u¹⁰v⁴) + 78(u⁶v⁸ + u⁸v⁶) − u¹³v¹³ + 64uv = 0.

Degrees 17 and 19 are printed in full in the log. In every case exactly one real root `G` in (1, 3) of the fixed-point equation exists
and it equals the product value of `G_n` to 40 digits. For `G₂₉` the sextic in `G⁴` is equivalent to the cubic
`t³ − 9t² + 8t − 16 = 0` for `t = G⁴ − G⁻⁴` (checked numerically to 45 digits); the 1914 paper says `G₂₉` is a root of a cubic and
`G₇₉` of a quintic, without printing them, so I cannot say these are his equations.

**Caveats.**

1. The outcome was predictable. `u` and `v` are Weber's function at `τ` and `nτ`, and the classical theory gives a relation of this
   shape for every such `n`; I knew that before choosing the variable. So "13, 17, 19, 29 now generate a relation" confirms the
   computation. It is not evidence about how Ramanujan found his equations. [CITATION NEEDED: Weber, *Lehrbuch der Algebra* III,
   for the degree bound `n + 1`; not read.]
2. Whether these relations are the forms in the notebooks: [CITATION NEEDED: Berndt, *Ramanujan's Notebooks* Part III, ch. 20; not read].
3. The variable set was not tuned per degree: one variable, one box rule, controls included. It was chosen with knowledge that
   equations of this type exist.

## 3. Task 3 — bivariate generator with one tightening rule

Script `ramanujan_bivariate_generator_tightened.py`, log `ramanujan_bivariate_generator_tightened_log.txt`. Run once.

**The rule, written in the script header before the run.** The frozen stage-1 test calls `F·(q^d;q^d)_∞` flat if its coefficient
maxima grow by at most `1.6·2^k` per octave with `k = 1`. Tightened: the same test with `k = 0` (no power growth), for the reason
that a mock theta function times the right eta factor is a Hecke-type double sum with coefficients of divisor-type size.
Parents, specialisations, multipliers and target matching are unchanged.

**What I knew before the run:** the octave ratios of the 46 unlabelled grammar-A series; not the ratios of any target or any generator
candidate. Two other rules had known outcomes (42 candidates with a stage-4 representation, 52 with a label) and were not used.

| run | candidates, frozen rule | candidates, tightened | targets | verdict |
|---|---|---|---|---|
| main (78 parents) | 133 | **99** | **15 of 17** | **FAIL** (targets met, candidates not met) |
| Euler + Rogers parents only (39) | 66 | 51 | 13 of 17 | FAIL |

The tightening removed 34 candidates and no target. The count is still four times the ceiling. Per the instruction, no second rule was tried.

## 4. Files and how to run

Put the scripts next to `ramanujan_hypotheses.py` and `ramanujan_hecke_probe.py` (i.e. in `src/`), together with the earlier
`ramanujan_h3prime_pre1920.py`, `ramanujan_bivariate_generator.py`, `ramanujan_candidate_composition.py`, `ramanujan_r1_and_residuals.py`.

    python3 ramanujan_reduce_candidates.py ../logs/verification_hecke_probe_2026-12-06.txt    # about 120 s
    python3 ramanujan_h2_weber.py                                                            # about 95 s
    python3 ramanujan_bivariate_generator_tightened.py                                       # about 5 s

## 5. Sources read in this round

- D. Hickerson, E. Mortenson, *Hecke-type double sums, Appell–Lerch sums, and mock theta functions (I)*, arXiv:1208.1421, section 4
  (Eulerian forms (4.10), (4.27), (4.29)–(4.31)), through a page-fetch tool; several other entries of that extraction had lost
  their fraction bars, so only definitions that agree with the existing validated library or with a numerical check were used.
- S. Ramanujan, *Modular equations and approximations to π* (1914), online transcription at ramanujan.sirinudi.org, for the remark
  on `G₂₉`, `G₇₉`.
- Not read: Weber; Berndt Part III; Gordon–McIntosh; Andrews 2012; the literature on the 116 unreduced series.
