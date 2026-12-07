# PRE_REG_TASK2.md — pre-registration of the second task family

Written before any search code for this family exists or is run. Nothing below may be changed after the run starts.
The SHA-256 of this file and its modification time are written into the run log by the script; the script refuses to run without the file.
Author of the study: Phoenix Yin. This file was drafted by an AI system used as a tool.

## 1. Choice of family (one paragraph)

**Chosen: Rogers–Ramanujan-type sums in a different base**, i.e. rank-one Nahm sums in base q^d together with their sign-flipped companions. **Not chosen: Euler partition congruences.** Reason. The cusp-expansion filter tests one property: whether a q-series is a power of q times a (mock) modular form. For partition congruences that property does not discriminate, because every generating function Σ p(An+B) q^n is a weakly holomorphic modular form (up to a power of q) whether or not a congruence holds, so the filter would accept true and false congruences alike and the experiment would be uninformative by construction. For base-changed Rogers–Ramanujan sums the property is exactly the one of interest, and the truth is known independently of this project: for the unflipped sums it is a theorem (Zagier's classification of modular rank-one Nahm sums, seven triples), and for the flipped sums the known members are functions of Ramanujan's last letter. This removes the main weakness of the 116-series check, where the 80 "non-modular" verdicts had no ground truth other than the filter itself.

## 2. Grammar (frozen)

Candidates are the series

    U(s, d, a, b) = sum_{n>=0} q^((a n^2 + b n)/2) / (s q^d ; q^d)_n

with
- s in {+1, −1}                       (arm P: s = +1, unflipped;  arm M: s = −1, sign-flipped)
- d in {1, 2, 3, 4}                    (the base q^d)
- a in {1, 2, ..., 8}
- b in {−a, −a+2, ..., } up to 2a      (b ≡ a mod 2, so that all exponents are integers; −a ≤ b ≤ 2a)

In the notation Q = q^d, A = a/d, B = b/(2d) this is sum Q^(A n^2/2 + B n)/(sQ;Q)_n with −A/2 ≤ B ≤ A.

## 3. Candidate count and budget

- Expressions generated: 60 per (s, d), **480 in total**. This number is fixed by Section 2; no expression may be added or removed.
- **Candidate budget of the filter: at most 33 of the 480 may receive the verdict PASS.**

## 4. The filter (frozen; no parameter is tuned on this family)

The numerical functions are copied verbatim, by program, from `src/ramanujan_check_116.py` (SHA-256 `a3091782dad24d139ba7…`, the file that produced the 116-series log): `dpi, li2, mirror_expr, pos_forms, growth, as_rational, eval_members, fit_cusp, roots, lnabs_at, other_cusp, product_form`. All thresholds are those of that file:

- **STEP 5 (growth exponent).** For U at q → 1 (all terms positive) and for U(−q) at q → 1 when its terms are positive: κ = max V / π² from dilogarithms, 50 digits. Rational means p/q with q ≤ 3000 within 1e−30. κ not rational at a cusp ⇒ **RULED OUT**.
- **STEP 6 (expansion, κ known).** Where κ is rational and positive: U evaluated at 90 digits at t = 1/T, T = T0 (1 + i/8), i = 0..8, T0 = max(400, 400/(κπ²)); fit ln U − κπ²/t = w ln t + c0 + … + c7 t^7. Pass at the cusp iff |c2| < 1e−12 and |c3| < 1e−8.
- **STEP 7 (other roots of unity, κ fitted).** q = exp(2πi/k) e^(−t), k in the order 2, 3, 4, 6, 8, 5, 10, 12, 16. Growth probe A0 = (L(600) − L(300))/300; the cusp is skipped if A0 < 0.006. Otherwise T0 = min(max(400/A0, 400), 40000), ten points T0 (1 + i/9), fit of A, w, c0..c7; if the fitted κ ≤ 0 or |w| > 3 the cusp is not counted. Pass at the cusp iff |c2| < 1e−8 and |c3| < 1e−5.
- **Verdict.** RULED OUT (STEP 5); **FAIL** if the expansion test fails at any examined cusp; **PASS** if it passes at one cusp at least and fails at none; **NOT TESTABLE** if no examined cusp shows exponential growth.

Two differences from the driver of the 116 run, declared here. Neither can change a verdict.
1. The examination of a candidate stops at its first failing cusp (the 116 driver went on to k ≤ 8). A PASS still requires every one of the eleven cusps to be examined.
2. In STEP 6 a failure at either real cusp gives FAIL. (The 116 driver combined the two real cusps by OR before STEP 7; no series of the 116 run had both, so no 116 verdict depended on it.)

## 5. Hold-out set (30 members; labels only, never read by the filter)

**Arm P, 20 members: every member of the grammar that is a dilation of one of the seven modular rank-one Nahm sums.** Source of the seven triples (A, B): (2, 0), (2, 1), (1, 0), (1, 1/2), (1, −1/2), (1/2, 0), (1/2, 1/2) — Theorem 3.3 of Vlasenko–Zwegers, arXiv:1104.4008, attributed there to Zagier, *The dilogarithm function* (2007); read through a text-extraction tool, not in the original [CITATION NEEDED: Zagier's own statement]. In (d; a, b):

- d = 1: (2, 0), (2, 2), (1, 1), (1, −1)
- d = 2: (4, 0), (4, 4), (2, 0), (2, 2), (2, −2)
- d = 3: (6, 0), (6, 6), (3, 3), (3, −3)
- d = 4: (8, 0), (8, 8), (4, 0), (4, 4), (4, −4), (2, 0), (2, 4)

**Arm M, 10 members: dilations of three functions of Ramanujan's last letter.** f0(q) = Σ q^(n²)/(−q;q)_n and f1(q) = Σ q^(n²+n)/(−q;q)_n (fifth order; definitions as quoted in arXiv:1707.02674, Theorem 1.1), φ(q) = Σ q^(n²)/(−q²;q²)_n (third order; definition as on Andrews's slides "How Ramanujan may have discovered the mock theta functions"; printed source [CITATION NEEDED]). In (d; a, b):

- f0(q^d): (1; 2, 0), (2; 4, 0), (3; 6, 0), (4; 8, 0)
- f1(q^d): (1; 2, 2), (2; 4, 4), (3; 6, 6), (4; 8, 8)
- φ(q), φ(q²): (2; 2, 0), (4; 4, 0)

To my knowledge these are all the members of arm M that are mock theta functions. That list is from memory and may be incomplete; Section 8 says what happens then.

**Prior exposure, disclosed.** (i) G(q) = P(1; 2, 0), f0(q) = M(1; 2, 0) and φ(q) = M(2; 2, 0) were controls in the 116 run and passed the filter there. Recall is therefore reported with and without these three. (ii) Members with d ∈ {1, 2, 4} overlap the grammars of the first study, and a few are among the 116 series (for example Σ q^(n²+2n)/(q;q)_n, Σ q^(2n²)/(−q;q)_n, Σ q^(n(n+1)/2)/(−q²;q²)_n, Σ q^(n²+2n)/(−q⁴;q⁴)_n, Σ q^(3n²)/(q⁴;q⁴)_n), with verdicts already on record. The overlap is counted exactly after the run and results are also reported by base d. The stratum **d = 3** has no base in common with the first study and is the cleanest part of the test: 120 expressions, 6 hold-out members.

## 6. Exact labels computed for every candidate, independently of the filter

- **DEGENERATE:** all coefficients beyond q^40 vanish up to q^600 (the series is a polynomial). Degenerate candidates are excluded from scoring. (Expected by a hand calculation: M(d; d, −d) = 2 for every d.)
- **PRODUCT:** U divided by its constant term is an infinite product with periodic exponents (period ≤ 150, checked to q^400; function `product_form` of the 116 script). This label is exact and does not use the filter. In arm P it should coincide with the hold-out list; any disagreement is reported.

## 7. Outcomes and pass mark

Scored candidates = the 480 minus the degenerate ones.

- R = number of the 30 hold-out members with verdict PASS.
- F = number of scored candidates outside the hold-out with verdict PASS.

**PRE-REGISTERED PASS MARK: R ≥ 27 and F ≤ 3** (recall ≥ 0.90 and precision ≥ 0.90; at most 33 accepted). A hold-out member that is RULED OUT, FAIL or NOT TESTABLE counts as a miss.

Also reported, without a pass mark: counts of PASS / FAIL / RULED OUT / NOT TESTABLE / DEGENERATE per arm and per base; R and F without the three controls of the 116 run; agreement of PASS with the exact PRODUCT label in arm P; wall-clock time.

Theory predicts R = 30 and F = 0. Meeting the pass mark is therefore the minimum bar for the filter, not a discovery; missing it would be a real negative result about the filter or its implementation.

## 8. Candidates outside the hold-out that pass

Every such candidate is flagged in the report with its exact series. It is then adjudicated, in this order, and the adjudication never changes R, F or the pass/fail decision:

1. exact identification, to q^600: is it a dilation or index shift of a hold-out member, an infinite product, or a hold-out member plus/times a polynomial?
2. literature search (Slater's list through the McLaughlin–Sills–Zimmer survey, Lost Notebook, Andrews, Gordon–McIntosh, Lovejoy–Osburn, Hickerson–Mortenson), with the exact queries recorded; outcome FOUND or NOT FOUND;
3. only for a candidate that is NOT FOUND: the series is verified to q^600 against any conjectured closed form, and a Bailey-pair proof is attempted by computing the Bailey inverse α_n (code of the 116 script). If α_n has no closed form the report says "no proof found". No pair is invented, and no novelty is claimed without a proof and a NOT FOUND search.

## 9. What may be done before the run, and re-runs

- Allowed before the run: testing the standalone script on series **outside** the grammar (the third-order f(q) = Σ q^(n²)/(−q;q)_n² and A12 = Σ q^(n²+n)(−q;q²)_n), to confirm that the copied functions reproduce the numbers of the 116 log.
- Not allowed before the run: evaluating any member of the grammar with any part of the filter.
- If the run crashes or is killed it is restarted with identical parameters; every start is recorded in the log. The registered result is the first complete run.

## 10. Declared now for Tasks 2 and 3 (not run in Task 1)

So that they cannot be chosen after seeing Task 1's result. The author may amend this section, with a date, before those tasks start.

- **Task 2 baselines**, each applied to the same 480 expressions and scored against the same hold-out: B1 = the frozen stage-1 triage of the first study (`stage1` of `src/ramanujan_hypotheses.py`, thresholds unchanged), accepting classes P and M; B2 = exact periodic-product recognition (Section 6). Equal budget = the same 480 candidate evaluations and, as time limit, the measured wall-clock of the Task 1 run. Precision, recall, accepted candidates and wall-clock are reported for each method.
- **Task 3 ablation:** the pipeline "grammar → B1 triage → cusp filter" against "grammar → B1 triage". The ablation result is the number of scored candidates outside the hold-out that the triage accepts and the cusp filter rejects. The trivial number with no filter at all (scored candidates minus 30) is reported beside it.

## 11. Designer knowledge (leakage statement)

The designer and the tool know Zagier's list and the definitions of the mock theta functions. The ranges d ≤ 4, a ≤ 8, −a ≤ b ≤ 2a were chosen so that the grammar contains every dilation of the seven triples with integer exponents up to base q⁴. That the grammar contains the hold-out is therefore true by construction and is not a result. The only thing tested is whether a filter frozen on a different family separates those 30 members from the other 450.
