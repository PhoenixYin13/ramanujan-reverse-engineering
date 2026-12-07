# Task 2 — matched-compute baselines on the second family

2026-12-07. Script `ramanujan_second_family_baselines.py`, log `ramanujan_second_family_baselines_log.txt`, per-expression results `ramanujan_second_family_baselines_results.txt`. `PRE_REG_TASK2.md` was not amended (SHA-256 unchanged, `25c07664…`); Section 10 was used as written.

## Bottom line

- **The cusp filter is the only method with full recall and no false accepts**: 30 accepted for 30 targets.
- **B1 (stage-1 triage) accepts 265 expressions to find 29 of the 30 targets.** Precision 0.109. Candidate counts are part of the score: 29 of 30 with 265 accepted is worse than 30 of 30 with 30 accepted.
- **B2 (product recognition) accepts 24 and finds 20 of the 30 targets.** Precision 20/24 = 0.833, with the four one-sided Euler products counted as false positives, as instructed. It finds none of the 10 mock theta members.
- **The cusp filter is by far the slowest**: 111 s against 1.6 s and 2.6 s. All three stayed inside the 111 s limit.
- No new identity. Nothing accepted by a baseline is claimed to be new.

## 1. What was run

Section 10 of the pre-registration, unchanged:

- **B1** = `stage1` of `ramanujan_hypotheses.py` (SHA-256 `59e25c48…`, identical to `src/` in the repository), thresholds unchanged, accepting classes P and M.
- **B2** = exact periodic-product recognition, Section 6: the series divided by its constant term is an infinite product with periodic exponents (period ≤ 150, to q^400).
- **Equal budget** = the same 480 expressions for every method and a time limit of 111 s, the wall-clock of the Task 1 run. An expression not evaluated within the limit would count as not accepted; this did not happen.
- **Cusp filter** = the registered Task 1 run. It was not re-run for this table.

Three readings were written into the script before it was first run (script hash and time are in the session record, 13:00:30 UTC, before any baseline had been evaluated):

1. B1 receives the raw series. The symmetry flag that `stage1` returns for class P is recorded and not used, because Section 10 says "classes P and M".
2. B2 is the PRODUCT label of Section 6 as it stands; products that are not modular are false positives.
3. The scored set is the same 476 expressions as in Task 1.

## 2. Results

R = hold-out members accepted, F = scored expressions outside the hold-out accepted, precision = R/(R+F), recall = R/30.

| Method | Accepted | R (hold-out accepted) | F (others accepted) | Precision | Recall | Wall-clock |
|---|---|---|---|---|---|---|
| cusp filter | **30** | 30 of 30 | 0 | 1.000 | 1.000 | 111 s |
| B1 triage | **265** | 29 of 30 | 236 | 0.109 | 0.967 | 1.6 s |
| B2 products | **24** | 20 of 30 | 4 | 0.833 | 0.667 | 2.6 s |

### By arm

| Method | Arm | Scored | Accepted | Hold-out | Hold-out accepted | Others accepted |
|---|---|---|---|---|---|---|
| cusp filter | P (s = +1) | 240 | 20 | 20 | 20 | 0 |
| cusp filter | M (s = −1) | 236 | 10 | 10 | 10 | 0 |
| B1 triage | P (s = +1) | 240 | 45 | 20 | 19 | 26 |
| B1 triage | M (s = −1) | 236 | 220 | 10 | 10 | 210 |
| B2 products | P (s = +1) | 240 | 24 | 20 | 20 | 4 |
| B2 products | M (s = −1) | 236 | 0 | 10 | 0 | 0 |

### By base

| Base | Hold-out | cusp filter: hold-out / others accepted | B1: hold-out / others accepted | B2: hold-out / others accepted |
|---|---|---|---|---|
| d = 1 | 6 | 6 / 0 | 6 / 57 | 4 / 0 |
| d = 2 | 8 | 8 / 0 | 8 / 63 | 5 / 0 |
| d = 3 | 6 | 6 / 0 | 5 / 50 | 4 / 2 |
| d = 4 | 10 | 10 / 0 | 10 / 66 | 7 / 2 |

The stratum d = 3 has no base in common with the first study. There the cusp filter accepts 6 and nothing else, B1 accepts 5 targets and 50 others, B2 accepts 4 targets and 2 others.

## 3. Accepted candidates, exact series

Notation: `(s; q^d): (a,b) …` stands for U = Σ_{n≥0} q^((a n² + b n)/2) / (s q^d ; q^d)_n, with s = + or −.

**Cusp filter — 30 accepted, all in the hold-out:**

```
(+; q^1): (1,-1) (1,1) (2,0) (2,2)
(+; q^2): (2,-2) (2,0) (2,2) (4,0) (4,4)
(+; q^3): (3,-3) (3,3) (6,0) (6,6)
(+; q^4): (2,0) (2,4) (4,-4) (4,0) (4,4) (8,0) (8,8)
(−; q^1): (2,0) (2,2)
(−; q^2): (2,0) (4,0) (4,4)
(−; q^3): (6,0) (6,6)
(−; q^4): (4,0) (8,0) (8,8)
```

**B2 — 20 accepted in the hold-out:**

```
(+; q^1): (1,-1) (1,1) (2,0) (2,2)
(+; q^2): (2,-2) (2,0) (2,2) (4,0) (4,4)
(+; q^3): (3,-3) (3,3) (6,0) (6,6)
(+; q^4): (2,0) (2,4) (4,-4) (4,0) (4,4) (8,0) (8,8)
```

**B2 — 4 accepted outside the hold-out (false positives):**

```
(+; q^3): (3,-1) (3,1)
(+; q^4): (4,-2) (4,2)
```

These are the one-sided Euler products (−q;q³)_∞, (−q²;q³)_∞, (−q;q⁴)_∞, (−q³;q⁴)_∞ of the Task 1 report, verified there to q^600. They are known objects, they are not modular, and the cusp filter rejects all four. B2 was not redefined to exclude them.

B2 misses the 10 hold-out members of arm M: `(−; q^1): (2,0) (2,2); (−; q^2): (2,0) (4,0) (4,4); (−; q^3): (6,0) (6,6); (−; q^4): (4,0) (8,0) (8,8)`. That is by construction: a mock theta function is not an infinite product.

**B1 — 29 accepted in the hold-out:**

```
(+; q^1): (1,-1) (1,1) (2,0) (2,2)
(+; q^2): (2,-2) (2,0) (2,2) (4,0) (4,4)
(+; q^3): (3,3) (6,0) (6,6)
(+; q^4): (2,0) (2,4) (4,-4) (4,0) (4,4) (8,0) (8,8)
(−; q^1): (2,0) (2,2)
(−; q^2): (2,0) (4,0) (4,4)
(−; q^3): (6,0) (6,6)
(−; q^4): (4,0) (8,0) (8,8)
```

B1 misses one hold-out member: `(+; q^3): (3,-3)`, the series Σ q^((3n²−3n)/2)/(q³;q³)_n = 2(−q³;q³)_∞, which `stage1` puts in class J. I did not investigate why this one and not its three analogues in bases q, q², q⁴.

**B1 — 236 accepted outside the hold-out.** 113 of them are rejected by the cusp filter:

```
(+; q^1): (2,-2) (2,4)
(+; q^2): (2,4) (4,-4) (4,8) (6,-6) (6,-2) (6,2) (6,6) (6,10)
(+; q^3): (3,-1) (3,1)
(+; q^4): (4,-2) (4,2) (4,8) (6,-4) (6,0) (6,4) (6,8) (6,12) (7,11) (7,13) (8,-8) (8,10) (8,14) (8,16)
(−; q^1): (2,-2) (2,4) (4,-4) (4,-2) (4,0) (4,2) (4,4) (4,6) (4,8) (6,-6) (6,-4) (6,-2) (6,0) (6,2) (6,4) (6,6) (6,8) (6,10) (6,12) (8,-8) (8,-6) (8,-4) (8,-2) (8,0) (8,2) (8,4) (8,6) (8,8) (8,10) (8,12) (8,14) (8,16)
(−; q^2): (2,4) (4,-4) (4,8) (6,-4) (6,0) (6,4) (6,8) (6,12) (8,-8) (8,-4) (8,0) (8,4) (8,8) (8,12) (8,16)
(−; q^3): (2,-2) (2,0) (2,2) (2,4) (4,-4) (4,-2) (4,0) (4,2) (4,4) (4,8) (6,-6) (6,-4) (6,-2) (6,2) (6,4) (6,8) (6,10) (6,12) (8,-8) (8,-6) (8,-4) (8,-2) (8,0) (8,2) (8,4) (8,6) (8,10) (8,12) (8,14) (8,16)
(−; q^4): (2,0) (2,4) (4,8) (6,-4) (6,0) (6,4) (6,8) (6,12) (8,-8) (8,16)
```

and on 123 of them the cusp filter abstains (NOT TESTABLE):

```
(−; q^1): (3,-3) (3,1) (3,3) (3,5) (5,-5) (5,-3) (5,-1) (5,1) (5,3) (5,5) (5,7) (5,9) (7,-7) (7,-5) (7,-3) (7,-1) (7,1) (7,3) (7,5) (7,7) (7,9) (7,11) (7,13)
(−; q^2): (1,-1) (1,1) (3,-3) (3,-1) (3,1) (3,3) (3,5) (4,-2) (4,2) (4,6) (5,-5) (5,-3) (5,-1) (5,1) (5,3) (5,5) (5,7) (5,9) (6,-6) (6,-2) (6,2) (6,6) (6,10) (7,-7) (7,-5) (7,-3) (7,-1) (7,1) (7,3) (7,5) (7,7) (7,9) (7,11) (7,13) (8,-6) (8,-2) (8,2) (8,6) (8,10) (8,14)
(−; q^3): (1,1) (3,-1) (3,1) (3,5) (5,-5) (5,-3) (5,-1) (5,5) (5,7) (7,-7) (7,-5) (7,-3) (7,-1) (7,1) (7,5) (7,7) (7,11) (7,13)
(−; q^4): (1,-1) (1,1) (2,-2) (2,2) (3,-3) (3,-1) (3,1) (3,3) (3,5) (4,-2) (4,2) (4,6) (5,-5) (5,-3) (5,-1) (5,1) (5,3) (5,5) (5,7) (5,9) (6,-6) (6,-2) (6,2) (6,6) (6,10) (7,-7) (7,-5) (7,-3) (7,-1) (7,1) (7,3) (7,5) (7,7) (7,9) (7,11) (7,13) (8,-6) (8,-2) (8,2) (8,6) (8,10) (8,14)
```

## 4. What the triage classes contain

| stage-1 class | Scored | cusp PASS | cusp FAIL | cusp RULED OUT | cusp NOT TESTABLE | hold-out members |
|---|---|---|---|---|---|---|
| P (accepted) | 20 | 16 | 4 | 0 | 0 | 16 |
| T0 | 9 | 0 | 0 | 0 | 9 | 0 |
| M (accepted) | 245 | 13 | 97 | 12 | 123 | 13 |
| J | 202 | 1 | 26 | 170 | 5 | 1 |

- Class P holds 20 expressions: 16 hold-out members and the four one-sided Euler products (`(+; q^3): (3,-1) (3,1); (+; q^4): (4,-2) (4,2)`). `stage1` itself flags exactly those four as having asymmetric exponents; the flag is not part of the acceptance rule in Section 10.
- Class M holds 245 expressions, of which 13 are hold-out members. The label "class M" is the one that produced the first study's mock-theta candidates.
- The four dilations of σ(q) are not accepted by B1: σ(q^1): class T0; σ(q^2): class T0; σ(q^3): class T0; σ(q^4): class T0.

## 5. Candidates accepted by a baseline and not found (constraint 6)

- **B2:** its 4 accepted expressions outside the hold-out are Euler products: FOUND (Euler's identity; exact to q^600). Nothing to flag.
- **B1:** of its 236 accepted expressions outside the hold-out, 113 failed the cusp test and were not examined further, as instructed. The other 123 neither passed nor failed it. They are listed above and are handled in the Task 3 report, because they are exactly the survivors of the ablated pipeline. In short: none reduces to a known member, none has a closed-form Bailey inverse, none was searched for individually, and none is claimed to be new.

## 6. Summary in the required format

### (a) Exact counts

480 expressions, 476 scored, 30 hold-out members. Cusp filter: 30 accepted, R = 30, F = 0, 111 s. B1: 265 accepted, R = 29, F = 236, 1.6 s; classes P 20, T0 9, M 245, J 202. B2: 24 accepted, R = 20, F = 4, 2.6 s. Evaluated within the time limit: 480 of 480 for every method.

### (b) What passed, what failed, and why

- The cusp filter beats both baselines on precision and on recall. It beats B1 because flatness of coefficients is a weak property: 232 non-members share it. It beats B2 because product recognition accepts products that are not modular and cannot see mock theta functions.
- B1 has high recall (29 of 30) at about 1/70 of the wall-clock. As a first stage it loses one target.
- B2 is exact and cheap and is right about 20 of its 24 accepts.
- Nothing failed in the sense of an error: no expression hit the time limit and no exception was raised.

### (c) What this changes about the paper's claims

**Strengthens**, with two qualifications.

- Can be said: on the same 480 expressions and the same hold-out, the cusp filter accepted 30 for 30 targets; the first study's triage accepted 265 for 29; exact product recognition accepted 24 for 20.
- Can be said: the triage on which the first study's candidate lists were built (classes P and M) has precision 0.109 on this family; class M alone holds 13 hold-out members among 245 expressions. This agrees with the 116 check.
- Qualification: the cusp filter costs about 40 to 70 times the wall-clock of the baselines. "Equal budget" here means an equal number of evaluations and an equal time limit; the baselines did not need the time.
- Qualification: the comparison is on one family, chosen with the answers known, and the result for B2 was visible in the Task 1 log before this task was run.

The paper's existing numbers are unchanged.

### (d) Limitations

1. **Baselines are one-pass classifiers.** Neither can use additional time, so the equal time limit does not handicap or help them. A learned or tunable baseline was not part of Section 10.
2. **B2's outcome was known in advance.** The PRODUCT label was computed in Task 1 as a pre-registered label. Only B1 was unknown when this task started.
3. **Hold-out built by the designer.** As in Task 1: the grammar contains the hold-out by construction, and the arm M list is from memory.
4. **Precision is measured against the hold-out, not against truth.** 123 of B1's accepts are undecided by the cusp filter. If any of them were (mock) modular, B1's precision would be higher than stated and the cusp filter's recall lower. There is no evidence that any is.
5. **One family, single-symbol sums.** Nothing here measures the baselines on multi-symbol series.
6. **Timings are from one machine and one run each.** The cusp filter's 111 s includes computing the exact labels.

## Files

`ramanujan_second_family_baselines.py` · `ramanujan_second_family_baselines_log.txt` · `ramanujan_second_family_baselines_results.txt` · tables built by `make_reports_tasks_2_3.py`.

Run: `python3 ramanujan_second_family_baselines.py` in a directory that also holds `ramanujan_second_family.py`, `ramanujan_hypotheses.py`, `PRE_REG_TASK2.md` and `ramanujan_second_family_results.txt`.
