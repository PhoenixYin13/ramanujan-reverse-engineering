# Report — Ramanujan reverse engineering (2026-12-06)

## Conclusion, in one paragraph

The success criterion is met in the program sense and **not** met in the epistemological sense. All three hypotheses were implemented as simulators that do not look at their targets, and they ran. Of 5 held-out formulas H2 generated 4, H1 generated 2 (+1 by brute force only), H3 generated 1. But all 5 targets were known in advance, and the variables (P, Q, R), signature tables and grid ranges were chosen with the answers in mind. So this proves "in a frozen small search space these formulas can be generated mechanically, with countable false positives" — it does not prove a person who did not know the answers would choose this space, and it does not prove Ramanujan used it.

Evidence **not** affected by that leak, in three classes: zero-free-parameter censuses; reproduced errors and omissions; objects unknown at the time correctly classified by frozen thresholds. Each is marked in the sections below.

## Update — final results, 2026-12-07 (supersedes the open items in §5–§7)

**No new theorem. Nothing in this repo is claimed to be new.**

- **R1–R24: all 24 are known.** R1 = Slater (38) + (39), termwise, verified to q^1500. R14 traces to Andrews 2012 (1.11) via Mortenson–Sahu. The other 22 reduce to published identities or follow from standard transformations (Heine, Rogers–Fine, q-Gauss). The "16 indefinite-type" residuals in §5 below are therefore resolved, not unchecked.
- **13 extra 1/π series: all known.** Each is a row of Guillera arXiv:1908.05123, Tables 1–2. H2 regenerated 29/36 convergent rational series in that table (16 Ramanujan 1914 + 13 later), none new.
- **H3′ pre-1920 re-run: FAILED.** Standard ≥12/17, ≤25 candidates. Result 6/17, 61 candidates. Hits f, f₀, f₁, ℱ₀, ℱ₁, ℱ₂. Sign-flip is not original (Ramanujan's last letter, Bringmann–Ono, Gordon–McIntosh). Confidence for H3′ as the main mechanism: 50% → ~15%; sign-flip was one operation he used: >80%.
- **Bivariate generator: FAILED.** Main 78 parents, 133 candidates, 15/17. Tightened (one pre-declared k=0 flatness rule): 133 → 99, still 15/17. Euler+Rogers only: 66 → 51, 13/17.
- **H2 Weber completion: done.** Relations generated for degrees 13, 17, 19, 29 and 79. Predictable from Weber theory; confirms computation, not evidence about Ramanujan.
- **116 unreduced series: none survives.** "116 NOT REDUCED" should read 86 (two-term rule missed 30 reductions). 30 are published objects in disguise, G61/G02 are the only pair passing the mock-modularity cusp test and are known (M₂-rank, Lovejoy–Osburn), 80 fail a necessary condition for (mock) modularity (36 irrational growth exponent, 44 fail the all-orders cusp expansion), 4 untestable (A24, A30, A31, A37). Bailey proof attempt failed at the first step (A34, 19 weightings, no closed-form α_n). Full report: `docs/116/REPORT_116.md`.
- **Positive control: 34/34**, not 32. The "all 32 classical named functions" in §5 below is superseded; the log says 34 of 34 labelled functions expressible in grammar X were re-found.
- **Blind-designer experiment and hand timing: not run.** They remain open, listed in §6 as limitations, not as pending results.

On the earlier comment about unnamed class-M members: there is output, but no object that can be claimed as "new". A threshold-free fourth stage (`ramanujan_hecke_probe.py`) recognised three of the "49 unmatched":

- ℱ₀, 7th order, a function from Ramanujan's letter — my label table had missed it.
- The mock theta function introduced by Andrews (2012) and its q → −q image, with Hecke-type double sums matching the literature term by term.

The other 46 still have no representation. In the extended grammar there are 16 further exact identities I cannot recognise; whether they are new, I have no evidence for.

## 1. Evidence base

| Tool | Source | Frequency | Enables |
|---|---|---|---|
| p(n) table, n ≤ 200 | Ramanujan 1919, Proc. Camb. Phil. Soc. XIX, 207–210; table in Hardy–Ramanujan 1918, Proc. LMS (2) XVII, Table IV, pp. 114–115 | He said the congruences were seen while studying this table; of 10 congruences, mod 49 has 4 instances, mod 121 and 125 only 1 each (p(116), p(99)) | Congruences; conjecture δ = 5^a 7^b 11^c, 24λ ≡ 1 (mod δ), admitted with no general proof |
| Modular equations at the self-dual point | 1914, Quart. J. Math. XLV, 350–372, §2, §4, Table I | §2 demos the degree-5 equation; Table I covers 46 values of n | Class invariants; §4 says G₂₃, G₂₉, G₃₁ are roots of cubics, G₄₇, G₇₉ of quintics, G₇₁ of a septic |
| θ-function identities and modular-equation library | Notebooks (Berndt, Part III, Ch. 16–21) | 134, 162, 135, 185, 173, 45 results per chapter | Raw material for coefficient comparison. Berndt on Ch. 19: Ramanujan left no clue to his method |
| e^{π√n} near-integers | 1914 §5 | n = 22, 37, 58, from 64(g²⁴+g⁻²⁴) or 64(G²⁴+G⁻²⁴) | Direct basis for the "integer trace" selection rule in H2 |
| 1/π series | 1914 §13–14 | 17 series; only (28)–(30) state q, (35)–(44) give no n | Eliminate (2K/π)² series (25) against differentiated q-product (27); §14 mentions a "corresponding theory" with q₁, q₂, q₃; (40)–(44) unproved |
| Highly composite numbers table | 1915, Proc. LMS, pp. 358–360 | 102 numbers, to 6,746,328,388,800, from 2, missing 293,318,625,600 | Exponent-structure regularity |
| Asymptotic matching at roots of unity | Letter to Hardy, 1920-01-12 | 17 functions, sole example f(q) | Criterion: Eulerian, exponential singularity at infinitely many roots of unity with closed asymptotics, not θ + O(1); f ± b bounded at even-order roots of unity, limit 4 at q = −e^{−t} |
| Carr, *Synopsis* | [CITATION NEEDED: elliptic-function / modular-equation entry numbers] | — | Base formula library |
| Numerical claims in the first letter | [CITATION NEEDED: Hardy 1940, Lecture 1, (1.10)–(1.14)] | — | Error-onset test |

## 2. Test set (20 cases) and hold-out results

Notation: P = (αβ)^{1/8}, Q = ((1−α)(1−β))^{1/8}, R = 2^{−1/3}(αβ(1−α)(1−β))^{1/24}, always PQ = 2R³. * = hold-out target.

- 1–3: degrees 3, 5, 7 modular equations (training). H2's variables and rules fixed here.
- 4: degree 11: P²+Q²+4R²=1 — H1 ✓ H2 ✓
- 5*: degree 23: P+Q+2R=1 — H1 ✓ H2 ✓
- 6–7: G₅, G₇ — H2 ✓
- 8–9: G₂₃, G₄₇, G₇₁ — H2 ✓, degrees 3, 5, 7 matching §4
- 10*: R(e^{−2π}) — H1 ✓ H2 ✓
- 11–12: R(e^{−2π√5}); reciprocity — H2 ✓
- 13–14: (28) 1+6k; (39) 1123+21460k — H2 ✓
- 15*: (44) 1103+26390k, X=99⁻⁴ — H2 ✓; H1 brute force only
- 16: p(5n+4) ≡ 0 (mod 5) and identity (17) — H1 ✓; H2 training
- 17*: identity (18): Σ p(7n+5) qⁿ — H2 ✓ (7t+49t²); H1 congruence only
- 18: p(25n+24); 24λ ≡ 1 conjecture — H1 ✓, and reproduces the 7³ error
- 19*: f(q)+b(q) → 4 (q → −1) — H3 ✓ (exactly 1 bounded, extrapolated 3.997)
- 20: HCN ≤ 6,746,328,388,800 — H2 ✓ (104, including the one he missed); H1 ✓

Hold-out: **H1 = 2 (+1 brute force), H2 = 4, H3 = 1.**

- H1 false positives: miner accepted 5 congruences, 1 false.
- H2 false positives / over-generation: 0 false relations; all 16 of his rational 1/π series generated, plus 13 additional valid series he did not list.
- H1 brute-force cost for (44): 2,211 integer-relation problems in the m = 9700…9900 window; ~10⁵ from m = 1.

## 3. Hypothesis table

- **H1 — table patterns + analogy.** (i) tables: p(n), d(n), first 14 θ-quotient coefficients, 12-digit R(q); (ii) test p(An+B) ≡ 0 (mod m); (iii) score = entries × log₂m − 18.3 bits, accept ≥ 10 bits; (iv) extract invariants (A = m, 24B ≡ 1) and extrapolate along prime powers; (v) constants: look up symmetric combinations like 1/R − R in a surd table; (vi) modular equations: fit seen shapes Pᵉ+Qᵉ+cRᵉ=1 to new degrees. Falsifiable if an accepted pattern fails outside the table, or he published a proposition with insufficient table support and no structural source. Hold-out 2/5 (+1 brute force).
- **H2 — structural constraints + exact relation detection.** (i) coordinates P, Q, R (or G_n, g_n), R(q), t_ℓ; (ii) monomials of weight ≤ 4, compare coefficients, solve integer relations, re-check on longer expansions; (iii) substitute β = 1−α for G_n; (iv) scan N, keep rational X, b = √(N(1−X)), a from normalisation; (v) scan t^k(R^{−k}−c−R^k) for infinite products, evaluate by η-duality; (vi) write q(q^ℓ;q^ℓ)_∞ Σ p(ℓn+δ) qⁿ as a polynomial in t_ℓ; (vii) HCN: non-increasing-exponent Lagrangian rule. Falsifiable if a blind scan misses any of his rational series, class-invariant degrees disagree with §4, or the required expansions far exceed hand computation. Hold-out 4/5.
- **H3 — Eulerian grammar + triage.** (i) enumerate Σ q^{e(n)} ∏ (±q^c;q^d)_n^{±1} (340); (ii) periodic-exponent → product class; (iii) after multiplying by (q^d;q^d)_∞ coefficients flatten → class M; (iv) numerical modular-transformation test; (v) at roots of unity find θ-products b making U ± b bounded. Falsifiable if a named mock theta falls outside M, or several b pass for f. Hold-out 1/5.
- **H3′ — sign-flip neighbours of product identities (proposed after the fact).** (i) take a "sum = product" identity; (ii) replace q by −q inside Pochhammer symbols; (iii) keep only coefficient-flat ones (H3 step iii, thresholds frozen); (iv) as H3 step v. Targets: f, φ (3rd order), f₀, f₁, ℱ₀. Falsifiable if the fraction of sign-flip neighbours with an explicit representation is no higher than for other class-M series. See §5.

Ranking: hold-out hit rate H2 > H1 > H3. Hand feasibility H1 ≥ H2 > H3′ > H3 (enumerating 340 formulas is not something a person would do). Parsimony H2 > H1 > H3.

## 4. Best hypothesis: executable algorithm (H2 core, H1 for tables, H3′ for Eulerian objects)

Preparation: ~80 terms each of φ, ψ, f(−q), χ; 12-digit values of e^{−π√n}.

1. **Modular equations.** Expand P, Q, R; list weight ≤ 4 monomials PⁱRᵏ, QʲRᵏ; compare coefficients. n = 23 gives P+Q+2R=1; largest case n = 71 is 19 monomials, 77 coefficients.
2. **Class invariants.** β = 1−α gives P = Q = 2^{−1/4} G^{−3}, R = 2^{−1/2} G^{−2}. For n = 23, x = 2^{−1/4} G gives x³ − x − 1 = 0.
3. **Choose N.** N even: ½(g¹²+g⁻¹²); N odd: ½(G¹²−G⁻¹²); keep if integral. N = 58: g² = (5+√29)/2, g¹² = 9801+1820√29, half-trace 9801, X = 99⁻⁴. N = 37: G⁴ = 6+√37, result 882 — the 882 in (39).
4. **Find b.** b = √(N(1−X)). N = 58: 58·(99⁴−1) = 58·29·1820², so b = 26390·(2√2/9801).
5. **Find a.** From Σ s_k(a+bk) X^k = 1/π, solve from the first two terms. N = 58: (1/π)·9801/(2√2) = 1103.0000268, minus two-term correction 0.0000268, gives 1103. This step is my substitute: his paper uses exact elimination; here it is numerical normalisation + integer recognition.
6. **Rogers–Ramanujan continued fraction.** t = q^{1/5}; of 246 candidates (k ≤ 6, |c| ≤ 20) only two are infinite products: 1/R − 1 − R = f(−t)/(t·f(−t²⁵)); 1/R⁵ − 11 − R⁵ = f⁶(−t⁵)/(t⁵·f⁶(−t²⁵)). η-duality evaluates the right sides at the self-dual point as √5 and 5√5; solving the quadratics gives R(e^{−2π}) = √((5+√5)/2) − (1+√5)/2.
7. **Partitions.** ℓ = 5 gives 5t, ℓ = 7 gives 7t+49t². ℓ = 13 coefficients are not all divisible by 13 — correctly predicts no congruence. ℓ = 11 ansatz does not exist — abstains.
8. **Table channel.** Congruences and HCN regularities read directly from tables, extrapolated by 24λ ≡ 1.
9. **Eulerian objects.** From a "sum = product" identity replace (1−qᵏ) by (1+qᵏ), keep coefficient-non-exploding ones, then at q → −1, q → i find θ-products making the difference bounded. Step 9 matches the order in his letter: it first gives (A) Σ q^{n²}/((1−q)²⋯(1−qⁿ)²) and (B) Σ q^{n²}/((1−q)⋯(1−qⁿ)) as closed-asymptotics examples, then the 3rd-order f and 5th-order f are exactly those series with minus signs in the denominators flipped to plus.

## 5. Stage 4 and H3′ results

Stage 4 multiplies each series by a weight-1/2 η-quotient and looks it up in three tables (Appell–Lerch, Hecke-type, f_{a,b,c}; ~100,000 candidates). A hit counts only if exact to q^600. It uses modern tools and is a discovery device, not a model of Ramanujan.

| Item | Count |
|---|---|
| Extended grammar X (15 exponents × ≤3 factors × 8 symbol types × sign bits) | 24,990 formulas, 22,371 distinct series |
| Series with an explicit representation | 192, 411 identities (1 more rejected at higher order) |
| of which: periodic products | 70 |
| labelled mock θ (incl. ±q, q² images) | 79 series, 34 classical functions |
| partial thetas | 7 |
| labelled function × η-quotient | 12 |
| residual | 24 = 8 false-theta type + 16 indefinite type — **all 24 now known, see Update at the top (2026-12-07)** |

- **Positive control.** All 34 labelled functions expressible in grammar X (orders 2, 3, 5, 6, 7, 8, 10) were re-found. [Correction 2026-12-07: the log says 34/34; an earlier prose line said 32.] Of the 14 in his letter, definitions were checked against the letter text; the rest were entered from memory [CITATION NEEDED: Gordon–McIntosh survey, Choi, McIntosh].
- **Andrews's function.** (q²;q²)_∞·Σ q^{2n²}/(−q;q)_{2n} = Σ_{n≥0} Σ_{|j|≤n} (−1)^j q^{4n²+n−j²}(1−q^{6n+3}), independently verified to q^1500. Mortenson calls this series Andrews's new mock theta function, and records Σ q^{2n²}/(q;q)_{2n} as a product identity; the double sum he quotes matches term by term. Andrews, Proc. Steklov Inst. Math. 276 (2012), 21–32. So it is new relative to my program, not relative to the literature.
- **ℱ₀.** (q;q)_∞·ℱ₀(q) = f_{3,4,3}(q²,q²;q), verified to q^1500 (f_{a,b,c} notation as in Mortenson). It had been sitting in grammar A's class M as Σ q^{n²}/((−q;q)_n (q;q²)_n); I had not recognised it.
- **Unscreened stage-1 check.** Stage 4 run on all series, ignoring classification: it flags 25 mock-theta series (17 functions) in old grammar A∪B, all 25 inside the frozen-threshold class M. Only 9 of them took part in tuning the thresholds; 7 I did not know at the time were even in the grammar.
- **16 indefinite-type residual identities** (11 objects under q → −q). Cleanest family is "Slater-type sums with the linear term changed", e.g. (q²;q²)_∞·Σ q^{2n²}/(q;q)_{2n+1} = Σ_{n∈ℤ} q^{4n²+n}/(1−q^{2n+1}), verified to q^1500; (q²;q²)_∞·Σ q^{2n²−n}/(q;q)_{2n+1} = Σ_{n∈ℤ} q^{2n²−n}/(1−q^{2n+1}). Full table in `ramanujan_hecke_probe_log.txt`, R1–R16. **Resolved 2026-12-07: all 24 residuals (R1–R24) are known, see Update at the top; novelty unchecked is no longer the status.**
- **H3′ on A∪B.** 30 product-type series have 38 sign-flip neighbours, of which the 13 in class M are all labelled mock thetas (f, φ, f₀, f₁, ℱ₀, S₀, S₁, X, Andrews's function and its images). Control: of H3's 146 class-M members only 25 are labelled. H3′ recall is 13 of 25.
- **H3′ out-of-sample.** Grammar X minus A∪B was unseen before H3′ was proposed. Sign-flip neighbours in class M: 14/29 have an explicit representation, vs 34/1583 for all other class-M series. Independence expectation is 0.9.

## 6. Still unknown

- **Designer leakage.** [TODO: RESULT] Next experiment: give a person or model who does not know the targets only Carr-level elliptic-function formulas and series tables, and let them choose variables and grids. Pass: reproduce ≥8 of the 16 rational series, with at most 2× my candidate count.
- **H2's variable set is incomplete.** Degrees 13, 17, 19, 29 have no relation in (P, Q, R) at weight ≤ 4; G₂₉, G₇₉ not generated. He has equations of another form for these degrees [CITATION NEEDED: Berndt Part III, Ch. 20]. Whether the generated degree-31, 47, 71 equations are the notebook entries is likewise [CITATION NEEDED].
- **Why he stopped where he did.** Of the 13 extra series, he lists q < 0 alternating series only in the quartic theory. In the quartic theory, N ≤ 1000 with integral 1/X are exactly N = 5, 6, 9, 10, 13, 18, 22, 25, 37, 58 — matching his (35)–(44) one-to-one. But "1/X integral" is my rule inferred from his list; the choice for other signatures is unexplained.
- **The HCN omission.** My enumeration does not miss 293,318,625,600, so this is not algorithmic; no hypothesis explains it.
- **The remaining 46 and R1–R16.** [TODO: RESULT] Next: re-run after adding two-term Hecke sums and (q³), (q⁶), (q⁸) multipliers; prove R1 via Bailey pairs; check R1–R16 in Lovejoy–Osburn, Cui–Gu, etc.
- **Which product identities H3′ should use.** [TODO: RESULT] Re-run using only identities he demonstrably had before 1920. If Σ q^{2n²}/(q;q)_{2n} was in his hands as a product identity but he never wrote the corresponding mock theta, H3′ is damaged [CITATION NEEDED: Andrews–Berndt, Lost Notebook Part II].
- **Hand time.** Not measured [TODO: RESULT]. Next: time the degree-11 and degree-23 coefficient comparisons by hand on paper.

## 7. Confidence

Proposition: "this program, or a close variant of it, is the generating mechanism he actually used in this area."

| Hypothesis | Confidence | What would move it by 20+ points |
|---|---|---|
| H2 | 65%. Components: fixed-point substitution ~85% (his own §2 does this); integer-trace choice of N ~60%; coefficient comparison for modular equations ~55%; numerical method for a ~30% | Up: a manuscript table of g¹²+g⁻¹² integers, or the 13 extra series. Down: blind-designer experiment fails; notebook degree-31/47/71 equations use other variables |
| H1 | Partition congruences and HCN regularities ~90%; as a general mechanism ~25% | Up: a notebook table of θ-quotient or R(q) decimal values |
| H3 | 25% | Down: H3′ reproduces his 17 functions from historically real identity tables with fewer candidates |
| H3′ | ~15% as the main mechanism (>80% that sign-flip was one operation he used) | Up: the experiment above passes (≥12 of 17, ≤25 candidates). Down: he had a mother identity but no corresponding function — **the pre-1920 re-run FAILED 6/17, 61 candidates (2026-12-07), so the 50% figure is superseded** |

H1's 25% rests on three error/omission facts:

- The first letter's 1/θ₄ integer claim holds for n ≤ 19, first fails at n = 20.
- The 24λ ≡ 1 conjecture's first counterexample is at λ = 243, beyond the 200-term table.
- The miner's false positive p(23n+12) ≡ 0 (mod 11) has 9 instances inside the table, n = 242 breaks it. That is more instances than he gave for mod 49, 121, 125 — yet he did not publish it. So he was not doing unstructured mining; it was pattern + structural prior.

## 8. Corrections to earlier claims

- "Product class = modular forms" in round 1 was wrong. Of 24, 2 have asymmetric exponents and do not satisfy the modular transformation law.
- The "49 unidentified" of the previous round were not all unknown. 3 of them are known functions; the fault was my incomplete label table.

## Files

`ramanujan_hypotheses.py` and its log are the main program (~236 s). `ramanujan_hecke_probe.py` and its log are stage 4 and the H3′ test (~90 s, must be in the same directory). Standard library only. No mpmath or sympy, because this session's shell could not install packages; if needed, allow installation in network settings — it takes effect in a new conversation.
