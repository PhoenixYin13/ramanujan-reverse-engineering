# Task 3 — ablation: the pipeline with and without the cusp test

2026-12-07. Script `ramanujan_second_family_ablation.py`, log `ramanujan_second_family_ablation_log.txt`, per-expression results `ramanujan_second_family_ablation_results.txt`. `PRE_REG_TASK2.md` was not amended; Section 10 was used as written.

## Bottom line

- **Ablation result: 113.** That is the number of scored candidates outside the hold-out that the triage accepts and the cusp filter rejects (FAIL 101, RULED OUT 12).
- **Beside it: 446** candidates outside the hold-out with no filter at all (476 scored minus 30), and **123** that the triage accepts and on which the cusp filter abstains.
- Without the cusp test the pipeline accepts **265** expressions for 29 targets. With it, **29** for 29 targets and nothing else.
- The cusp test therefore removes all 236 false accepts of the triage from the accepted set, but it positively rejects only 113 of them. The other 123 are left undecided.
- No new identity. None of the 123 undecided survivors has a closed-form Bailey inverse or reduces to a known member; none is claimed to be new.

## 1. Definition

Section 10 of the pre-registration: compare "grammar → B1 triage → cusp filter" with "grammar → B1 triage"; the ablation result is the number of scored candidates outside the hold-out that the triage accepts and the cusp filter rejects; report the trivial number beside it.

One reading had to be fixed, and it was written into the script before the script or any baseline was run (13:00:30 UTC in the session record): **"rejects" means verdict FAIL or RULED OUT.** NOT TESTABLE means the filter neither accepts nor rejects, which is the wording of the Task 1 report. Under the other possible reading ("does not accept") the number would be 236. Both are given so that the choice cannot hide anything.

The cusp filter was executed again on every expression the triage accepts. All 265 recomputed verdicts equal the registered Task 1 verdicts.

## 2. Results

| Pipeline | Accepted | R (hold-out accepted) | F (others accepted) | Precision | Recall | Wall-clock |
|---|---|---|---|---|---|---|
| grammar → triage | **265** | 29 of 30 | 236 | 0.109 | 0.967 | 1.3 s |
| grammar → triage → cusp filter | **29** | 29 of 30 | 0 | 1.000 | 0.967 | 109.2 s (triage 1.3 s + cusp filter 107.9 s) |
| grammar → cusp filter (Task 1, for reference) | **30** | 30 of 30 | 0 | 1.000 | 1.000 | 111 s |

Candidate counts are part of the score. The ablated pipeline reaches 29 of 30 with 265 accepted; the full pipeline reaches the same 29 with 29 accepted.

### What happens to the triage's accepts outside the hold-out

| Arm, base | Scored | Triage accepts | of which hold-out | of which others | Others rejected by the cusp filter | Others NOT TESTABLE | Others PASS |
|---|---|---|---|---|---|---|---|
| P, d = 1 | 60 | 6 | 4 | 2 | 2 | 0 | 0 |
| P, d = 2 | 60 | 13 | 5 | 8 | 8 | 0 | 0 |
| P, d = 3 | 60 | 5 | 3 | 2 | 2 | 0 | 0 |
| P, d = 4 | 60 | 21 | 7 | 14 | 14 | 0 | 0 |
| M, d = 1 | 59 | 57 | 2 | 55 | 32 | 23 | 0 |
| M, d = 2 | 59 | 58 | 3 | 55 | 15 | 40 | 0 |
| M, d = 3 | 59 | 50 | 2 | 48 | 30 | 18 | 0 |
| M, d = 4 | 59 | 55 | 3 | 52 | 10 | 42 | 0 |
| **All** | **476** | **265** | **29** | **236** | **113** | **123** | **0** |

| Quantity | Count |
|---|---|
| **Ablation result (Section 10): triage accepts, cusp filter rejects** | **113** |
| of which FAIL / RULED OUT | 101 / 12 |
| Triage accepts, cusp filter abstains (NOT TESTABLE) | 123 |
| Triage accepts, cusp filter passes, outside the hold-out | 0 |
| All triage accepts outside the hold-out (the other reading) | 236 |
| Trivial number: no filter at all (476 − 30) | 446 |

### Two side results

- **The triage loses a target.** It rejects one hold-out member, `(+; q^3): (3,-3)` = 2(−q³;q³)_∞, so the pipeline with the triage in front has recall 29/30 where the cusp filter alone has 30/30.
- **The triage saves no time here.** The cusp filter took 107.9 s on the 265 triage-accepted expressions and 111 s on all 480 in Task 1. The expressions the triage removes are the cheap ones.

## 3. The 123 survivors that the filter does not reject (constraint 6)

These are accepted by the ablated pipeline, are outside the hold-out, and neither passed nor failed the cusp test. All are in arm M. Exact series, in the notation `(s; q^d): (a,b) …` for U = Σ_{n≥0} q^((a n² + b n)/2) / (s q^d ; q^d)_n:

```
(−; q^1): (3,-3) (3,1) (3,3) (3,5) (5,-5) (5,-3) (5,-1) (5,1) (5,3) (5,5) (5,7) (5,9) (7,-7) (7,-5) (7,-3) (7,-1) (7,1) (7,3) (7,5) (7,7) (7,9) (7,11) (7,13)
(−; q^2): (1,-1) (1,1) (3,-3) (3,-1) (3,1) (3,3) (3,5) (4,-2) (4,2) (4,6) (5,-5) (5,-3) (5,-1) (5,1) (5,3) (5,5) (5,7) (5,9) (6,-6) (6,-2) (6,2) (6,6) (6,10) (7,-7) (7,-5) (7,-3) (7,-1) (7,1) (7,3) (7,5) (7,7) (7,9) (7,11) (7,13) (8,-6) (8,-2) (8,2) (8,6) (8,10) (8,14)
(−; q^3): (1,1) (3,-1) (3,1) (3,5) (5,-5) (5,-3) (5,-1) (5,5) (5,7) (7,-7) (7,-5) (7,-3) (7,-1) (7,1) (7,5) (7,7) (7,11) (7,13)
(−; q^4): (1,-1) (1,1) (2,-2) (2,2) (3,-3) (3,-1) (3,1) (3,3) (3,5) (4,-2) (4,2) (4,6) (5,-5) (5,-3) (5,-1) (5,1) (5,3) (5,5) (5,7) (5,9) (6,-6) (6,-2) (6,2) (6,6) (6,10) (7,-7) (7,-5) (7,-3) (7,-1) (7,1) (7,3) (7,5) (7,7) (7,9) (7,11) (7,13) (8,-6) (8,-2) (8,2) (8,6) (8,10) (8,14)
```

What was done with them, and what was not:

| Step | Outcome |
|---|---|
| Series computed exactly to q^600 | all 123 |
| Exact reduction p0·U = p1·K1 + p2·K2 (+ p3·K3) + r, K_i among f0(q^d), f1(q^d), φ(q^(d/2)), σ(q^d); degrees ≤ 12; checked on q^45…q^579 | reduced: **0** |
| Bailey inverse α_n, n ≤ 8, 19 splittings, 75 normalisations | short α_n: **0**; no short α_n: 123 → **no proof found**, no pair to insert |
| Literature, class level: Hickerson–Mortenson, arXiv:1208.1421, §4, asked for every function of the form Σ q^(quadratic)/(−q^d;q^d)_n | only f0 (4.11), f1 (4.16), φ (4.5), all three in the hold-out |
| Literature, one by one | **not run** for any of the 123 [TODO: RESULT] |
| Verification of a conjectured closed form to q^600 | not applicable: there is no conjectured closed form for any of them |

Two remarks on the literature query. The tool read §4 in full (characters 0–100000 of 169287). It also returned ψ0 (4.13) and ψ1 (4.18), saying that the division bar is not visible in its text. In the project's library those two functions have the symbol in the numerator, and the series with ψ1's exponent and the symbol in the denominator is σ(q), which is not a mock theta function; I treat the tool's reading as a misreading [CITATION NEEDED: check (4.13), (4.18) in the PDF].

The Bailey inverse was computed for all 123 without waiting for a one-by-one literature result. That is a deviation from the order in the addendum. It was done because it is exact and cheap, and because its outcome ("no proof found") does not depend on the search.

**Status of the 123: undecided.** The only thing in their favour is that the stage-1 triage accepts them, and on this family that triage is right about 29 of its 265 accepts. Nothing was looked for among the 113 candidates that the cusp filter rejected.

## 4. Summary in the required format

### (a) Exact counts

480 expressions; 476 scored; 30 hold-out members. Triage accepts 265 = 29 hold-out + 236 others. Of the 236: rejected by the cusp filter 113 (FAIL 101, RULED OUT 12), NOT TESTABLE 123, PASS 0. Full pipeline accepts 29, all in the hold-out. Trivial number 446. Recomputed cusp verdicts differing from Task 1: 0 of 265. Survivors reduced to known members: 0 of 123; with a short Bailey inverse: 0 of 123. Wall-clock: triage 1.3 s, cusp filter on 265 expressions 107.9 s, whole script 158 s.

### (b) What passed, what failed, and why

- **Passed:** the ablation shows an effect. Removing the cusp test raises the accepted set from 29 to 265 with no gain in targets.
- **Passed:** the recomputation agrees with the registered run on all 265 expressions.
- **Partly failed:** the cusp test rejects fewer than half of the triage's false accepts (113 of 236, 47.9%). The rest are not accepted, but only because the filter abstains.
- **Failed:** the triage in front of the filter costs one target and saves no time.

### (c) What this changes about the paper's claims

**Strengthens the claim that the cusp test is the component that does the work; weakens any claim that it decides every case.**

- Can be said: in the pipeline of the first study, on a second family, removing the cusp test leaves 236 accepted non-targets; with it, none is accepted.
- Must be said with it: 113 of those 236 are rejected and 123 are undecided.
- Can be said: on this family the stage-1 triage is not a useful first stage for the cusp filter. It removes one target and almost no computing time.
- Cannot be said: that the 123 undecided survivors are junk. That has not been shown. Nor that any of them is interesting: nothing supports that either.

The paper's existing numbers are unchanged.

### (d) Limitations

1. **The headline number depends on a reading.** "Rejects" was read as FAIL or RULED OUT before the run; the other reading gives 236. Both are reported.
2. **123 undecided survivors.** They were not searched for in the literature one by one, and the cusp filter was not extended to cusps of order above 16 to decide them. Either could change their status.
3. **Reduction and Bailey steps are limited.** Relations were sought only with four known functions per base and degrees up to 12; Bailey inverses only for 19 splittings and n ≤ 8. "No short α_n" is not a proof that no pair exists.
4. **One family, one triage.** The ablation says nothing about multi-symbol series or about other first stages.
5. **Designer knowledge and hold-out**, as in Task 1: precision and recall are measured against a hold-out fixed by a designer who knew the answers.
6. **Timings from one run on one machine.**

## Sources

- D. Hickerson, E. Mortenson, arXiv:1208.1421, §4: (4.5), (4.11), (4.16), as returned by a text-extraction tool.
- `PRE_REG_TASK2.md`, `REPORT_TASK1_second_family.md`, `REPORT_TASK2_baselines.md`.

## Files

`ramanujan_second_family_ablation.py` · `ramanujan_second_family_ablation_log.txt` · `ramanujan_second_family_ablation_results.txt` · tables built by `make_reports_tasks_2_3.py`.

Run: `python3 ramanujan_second_family_ablation.py` in a directory that also holds `ramanujan_second_family.py`, `ramanujan_hypotheses.py`, `PRE_REG_TASK2.md` and `ramanujan_second_family_results.txt`.
