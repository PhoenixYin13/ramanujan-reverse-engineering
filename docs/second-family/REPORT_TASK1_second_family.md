# Task 1 — second task family: the cusp filter on base-changed Rogers–Ramanujan sums

2026-12-07. Script `ramanujan_second_family.py`, log `ramanujan_second_family_log.txt`, per-candidate results `ramanujan_second_family_results.txt`, pre-registration `PRE_REG_TASK2.md`. Tasks 2 and 3 have not been started.

## Bottom line

- **The pre-registered pass mark is met.** The filter, frozen from the 116-series check, accepted **30 of 480** expressions. All 30 are the hold-out members (**R = 30/30**), and no expression outside the hold-out was accepted (**F = 0**). Budget 33, pass mark R ≥ 27 and F ≤ 3.
- **No new identity, no new theorem.** No candidate passed the filter without being in the hold-out, so nothing was flagged and the Bailey step of the addendum was not triggered.
- **The result was predicted by theory**, and the pre-registration said so. It is a test that the filter and its implementation do what they should against labels that do not come from the filter. It is not a discovery.
- **Two things did not go as the pre-registration expected**, both reported below: four infinite products that are not modular, and 137 candidates on which the filter does not decide.

## 1. Family

Chosen: Rogers–Ramanujan-type sums in base q^d with their sign-flipped companions,

    U(s, d, a, b) = Σ_{n≥0} q^((a n² + b n)/2) / (s q^d ; q^d)_n,   s = ±1, d = 1..4, a = 1..8, −a ≤ b ≤ 2a, b ≡ a (mod 2).

Not chosen: Euler partition congruences. The filter tests whether a q-series is a power of q times a (mock) modular form. Every generating function Σ p(An+B) qⁿ has that property whether or not a congruence holds, so the filter cannot separate true congruences from false ones. For the chosen family the property is the one of interest and the truth is known from outside the project: Zagier's classification of modular rank-one Nahm sums for s = +1 (seven triples; Theorem 3.3 of Vlasenko–Zwegers), and functions of Ramanujan's last letter for s = −1.

## 2. Protocol and order of events

Everything was fixed in `PRE_REG_TASK2.md` before any code for the family existed.

| Time (UTC) | Event |
|---|---|
| 12:16:30 | `PRE_REG_TASK2.md` written; SHA-256 `25c07664ec5657519a8e5b3fd84ade4c1825bcac37298656d1d9ef58fc886ced` |
| 12:18:43 | dry run: grammar and hold-out enumerated (480 and 30), nothing evaluated |
| 12:18:59 | self-test on two series outside the grammar: reproduces the 116 log to every printed digit |
| 12:19:13 | registered run started; 111 s |
| after | overlap analysis and Euler check (`ramanujan_second_family_overlap_log.txt`) |

- **Filter.** Twelve functions copied by program, unedited, from `src/ramanujan_check_116.py` (SHA-256 `a3091782…`). All thresholds as in the 116 run. Two driver differences were declared in the pre-registration; neither can change a verdict.
- **Hold-out (30).** Arm P (s = +1): the 20 members that are dilations of Zagier's seven triples. Arm M (s = −1): the 10 members that are f0(q^d), f1(q^d) (fifth order) or φ(q), φ(q²) (third order).
- **Pass mark.** R ≥ 27 and F ≤ 3; at most 33 accepted.
- **One log entry was lost.** The dry run wrote a log entry; the log file was deleted when the script was rebuilt to remove two dead lines, before the self-test. The dry run evaluated nothing. The registered run is the first and only run on the family.

## 3. Results

### 3.1 Verdicts

| | PASS | FAIL | RULED OUT | NOT TESTABLE | DEGENERATE | Total |
|---|---|---|---|---|---|---|
| Arm P (s = +1) | 20 | 38 | 182 | 0 | 0 | 240 |
| Arm M (s = −1) | 10 | 89 | 0 | 137 | 4 | 240 |
| **All** | **30** | **127** | **182** | **137** | **4** | **480** |

Scored candidates: 476 (the 4 degenerate ones are the constant series 2, as the pre-registration predicted).

### 3.2 Known vs NOT FOUND vs fail-modularity

| Outcome | Count |
|---|---|
| Passes the cusp test and is known (hold-out) | 30 |
| Passes the cusp test and is NOT FOUND | **0** |
| Hold-out member that does not pass (miss) | 0 |
| Fails modularity (RULED OUT 182 + FAIL 127) | 309 |
| Not testable | 137 |
| Degenerate, excluded | 4 |

Recall 30/30 = 1.000. Precision 30/30 = 1.000. Without the three controls of the 116 run (G(q), f0(q), φ(q)): 27/27.

### 3.3 By base

| Base | Arm P: PASS / FAIL / RULED OUT | Arm M: PASS / FAIL / NOT TESTABLE / DEG | Hold-out passed | Outside hold-out passed |
|---|---|---|---|---|
| d = 1 | 4 / 2 / 54 | 2 / 32 / 25 / 1 | 6 of 6 | 0 |
| d = 2 | 5 / 8 / 47 | 3 / 15 / 41 / 1 | 8 of 8 | 0 |
| d = 3 | 4 / 11 / 45 | 2 / 32 / 25 / 1 | 6 of 6 | 0 |
| d = 4 | 7 / 17 / 36 | 3 / 10 / 46 / 1 | 10 of 10 | 0 |

The stratum d = 3 shares no base with the first study: 120 expressions, 6 of 6 hold-out members accepted, 0 others accepted.

### 3.4 Margin

- Largest |c₂| among the 175 passing cusp fits: 2.3 × 10⁻⁶⁴.
- Smallest |c₂| among the 127 failing fits: 2.1 × 10⁻³.

Any threshold between those two values gives the same PASS/FAIL split, so the verdicts do not depend on the thresholds inherited from the 116 run. This was observed after the run and was not pre-registered.

### 3.5 Where the failures come from

- Arm P: 182 have an irrational growth exponent (every A = a/d other than 1/2, 1, 2). The other 58 have A ∈ {1/2, 1, 2}; 20 pass and 38 fail the expansion at a real cusp (q → 1 or q → −1). The 20 that pass are exactly the dilations of Zagier's list.
- Arm M: 89 fail the expansion at a root of unity. 137 are not testable: 45 show no exponential growth at any of the cusps examined, and 92 show growth at some cusp but no usable fit.

## 4. Addendum: candidates that pass and are NOT FOUND

**None.** F = 0. No literature search, no q^600 verification against a conjectured closed form and no Bailey-pair attempt was triggered. I did not go looking among the candidates that failed or were not testable; Section 7(d) says what that leaves open.

## 5. What did not go as the pre-registration expected

**5.1 Four infinite products that are not modular.** The pre-registration said the exact PRODUCT label "should coincide with the hold-out list" in arm P. It does not: 24 expressions in arm P are infinite products with periodic exponents, and only 20 are in the hold-out. The other four are

    Σ q^((3n²−n)/2)/(q³;q³)_n = (−q;q³)_∞,     Σ q^((3n²+n)/2)/(q³;q³)_n = (−q²;q³)_∞,
    Σ q^(2n²−n)/(q⁴;q⁴)_n   = (−q;q⁴)_∞,     Σ q^(2n²+n)/(q⁴;q⁴)_n   = (−q³;q⁴)_∞,

each verified to q^600. They are cases of Euler's identity Σ Q^(n(n−1)/2) zⁿ/(Q;Q)_n = (−z;Q)_∞, which makes *every* A = 1 member a product. A product over one residue class is not a modular form. These four are not in Zagier's list, and the filter rejects all four (|c₂| = 1.39 × 10⁻² and 3.13 × 10⁻²). So the theorem and the filter agree, and my expectation was wrong: **"is an infinite product" is not a label for "is modular"**. This matters for Task 2, where product recognition is one of the declared baselines.

**5.2 The filter abstains often in the flipped arm.** 137 of 476 scored candidates (28.8%), all in arm M (137 of 236, 58.1%), are NOT TESTABLE. The filter neither accepts nor rejects them. Among them are the four dilations of σ(q) = Σ q^(n(n+1)/2)/(−q;q)_n, a known function that is not a mock theta function. Six hold-out members also had a cusp with growth and no usable fit; they pass on their other cusps (2 to 10 passing cusps per hold-out member). An unusable fit is therefore not evidence against modularity.

## 6. Overlap with the first study

Twelve of the 116 series are members of this family, directly or as q → −q images. They correspond to 8 expressions. Every verdict agrees with the 116 run.

| 116 id | Expression (s; d; a, b) | 116 run | This run |
|---|---|---|---|
| G64, G09 | (+; 4; 6, −4) | RULED OUT | RULED OUT |
| G11 | (+; 4; 6, 4) | RULED OUT | RULED OUT |
| G67, G14 | (+; 4; 6, 0) | RULED OUT | RULED OUT |
| G16, G69 | (−; 4; 2, 4) | FAIL at k = 8 | FAIL |
| G18, G70 | (−; 4; 2, 0) | FAIL at k = 8 | FAIL |
| G50 | (+; 1; 2, 4) | reduced: q·U = G(q) − H(q) | FAIL |
| A24 | (−; 2; 1, 1) | NOT TESTABLE | NOT TESTABLE |
| A33 | (−; 1; 4, 0) | FAIL | FAIL |

G50 shows what FAIL means: the series is a combination of two modular functions with polynomial coefficients, and is not itself modular.

## 7. Summary in the required format

### (a) Exact counts

Expressions generated 480. Degenerate 4. Scored 476. Accepted (PASS) 30, budget 33. Hold-out 30, of which accepted 30. Accepted outside the hold-out 0. FAIL 127. RULED OUT 182. NOT TESTABLE 137. Errors 0. Wall-clock 111 s.

### (b) What passed, what failed, and why

- **Passed:** the pre-registered pass mark (R = 30 ≥ 27, F = 0 ≤ 3). Candidate counts are part of the score: the filter accepted exactly 30 candidates for 30 targets.
- **Passed:** agreement with the 116 run on all 12 overlapping series.
- **Failed:** my expectation that product recognition would reproduce the hold-out in arm P (24 products against 20 members). The cause is Euler's identity, as in 5.1.
- **Not decided:** 137 candidates. The cause is the set of cusps (orders up to 16) and fits that are unusable when the growth is weak or oscillating.

### (c) What this changes about the paper's claims

**Strengthens, modestly.** Proposed wording, to be added only after the numbers are confirmed:

- Can be said: on a second family of 480 single-symbol sums, with labels taken from a theorem and from Ramanujan's letter and fixed in advance, the filter frozen on the first family accepted all 30 known (mock) modular members and nothing else. This removes the circularity of the 116 check, where "fails modularity" had no ground truth other than the filter.
- Can be said: the filter separates four one-sided Euler products, which are products and are not modular, from the modular ones. Exact product recognition does not.
- Cannot be said: that the filter finds new objects. It found none, here or in the first family.
- Cannot be said: that the filter decides every case. It abstained on 28.8% of this family.
- Cannot be said: that this is an independent success. The outcome was predicted by theory before the run.

The paper's existing numbers are unchanged.

### (d) Limitations

1. **Predicted outcome.** Asymptotic criteria of this kind are how the rank-one classification is obtained. For arm P this experiment checks an implementation against a theorem.
2. **Designer knowledge.** The grid was built to contain every dilation of the seven triples up to base q⁴. That the grammar contains the hold-out is by construction.
3. **Hold-out sources.** Zagier's list was read through a text-extraction tool from Vlasenko–Zwegers, not from Zagier's paper [CITATION NEEDED: Zagier's own statement]. The arm M list is from memory; no extra candidate passed, so nothing contradicts it, but that is not a completeness proof. The definition of σ(q) and its status are from memory [CITATION NEEDED: Andrews–Dyson–Hickerson, Invent. Math. 91 (1988), 391–407].
4. **Narrow family.** One q-Pochhammer symbol per series. The 116 series had up to four. Nothing here tests multi-symbol sums.
5. **Abstentions.** 137 undecided candidates. A (mock) modular object whose singularities lie only at roots of unity of order above 16 would be undecided and would not be flagged.
6. **Numerical tests.** Growth exponents and expansions are computed numerically; irrationality is not proved.
7. **Internal pre-registration.** The file hash is in the log and the order of events is in the session record. There is no external time stamp.
8. **Overlap.** 8 expressions were already judged in the 116 run and 3 hold-out members were its controls. Results are given without them (27/27) and for the clean stratum d = 3 (6/6, 0 others).
9. **Not yet done.** The matched-compute baseline (Task 2) and the ablation (Task 3). Their definitions are already fixed in Section 10 of the pre-registration.

## Sources

- M. Vlasenko, S. Zwegers, *Nahm's conjecture: asymptotic computations and counterexamples*, arXiv:1104.4008. Theorem 3.3 (seven triples, attributed to Zagier, *The dilogarithm function*, 2007). Read through a text-extraction tool.
- Definitions of f0, f1: as quoted in arXiv:1707.02674, Theorem 1.1. Definition of φ: Andrews's slides "How Ramanujan may have discovered the mock theta functions".
- `src/ramanujan_check_116.py`, `logs/ramanujan_check_116_log.txt`, `docs/116/REPORT_116.md` of the repository.

## Files

| File | Content |
|---|---|
| `PRE_REG_TASK2.md` | the pre-registration |
| `ramanujan_second_family.py` | the script (standard library only; `python3 ramanujan_second_family.py`) |
| `ramanujan_second_family_log.txt` | time-stamped log: self-test, registered run, final counts |
| `ramanujan_second_family_results.txt` | one line per expression: label, verdict, fit values |
| `ramanujan_second_family_overlap.py`, `…_overlap_log.txt` | post-run overlap with the 116 series and the Euler check (needs the first study's scripts) |
| `_build_second_family.py` | the program that copied the filter functions into the script |
