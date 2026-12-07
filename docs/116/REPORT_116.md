# The 116 NOT REDUCED series: one status each

2026-12-07. Script `ramanujan_check_116.py`, log `ramanujan_check_116_log.txt` (237 s, pure standard library, exact arithmetic except where a step says "numerical").

## Bottom line

- **No new theorem. Nothing here is claimed to be new.**
- Task 1: the log lists all 116 in full; every one was rebuilt from the project's code with identical text.
- **32 of the 116 are FOUND**: 30 are published objects in disguise (exact reductions), and one mirror pair (G61, G02) is the M2-rank generating function of Lovejoy–Osburn at z = e^(πi/3).
- **The other 84 are not candidates for anything.** 80 of them fail a necessary condition for being a (mock) modular form (36 have an irrational growth exponent, 44 fail the all-orders expansion at a cusp); 4 could not be tested. For 11 of the 84 a direct literature query was run and came back NOT FOUND; for 73 no individual search was run (`[TODO: RESULT]`).
- Task 3: the Bailey inversion was computed for all 86 series that did not reduce. In no case is α_n short. The attempt fails at its first step: there is no right-hand side to prove.
- Correction to the earlier reports: "116 NOT REDUCED" overstated it. The PART C rule missed 30 reductions, and the triage label "class M" is not stable under q → q^m (G81, G73 and others are infinite products in q^4).

## Task 1 — the exact list

`ramanujan_116_list.txt` has the 116 series, cleanest first (fewest q-Pochhammer symbols, then shortest text), each with its source (G01–G81 = generator candidate, A01–A46 = grammar A). The same order is used in the table at the end of this report.

## Task 2 — what was run

Searching the literature for 116 series forms one at a time is not something a search engine can do: formulas are not indexed. I replaced most of it by exact computation against the library, which already holds Slater's list and the classical mock theta functions, and ran web queries only where they could settle something. Each step below is in the script and the log.

| step | test | result |
|---|---|---|
| 2 | U = c q^s K + Laurent polynomial, K in the library closed under q → ±q^m (m ≤ 8): same object up to dilation and a shift of the summation index | **19** |
| 2 | infinite product after undilation and/or index shift (exponents periodic, checked to q^400) | **2** (G33, G81) |
| 2 | Lambert type: summand contains 1/(1 ∓ q^(2n+1)); summed by Euler's identities to (theta product) × (partial theta function) | **4** (G47, G75, G31, G34) |
| 2 | q^a U = c q^t K1 + c′ q^s K2 + polynomial, \|t\| ≤ 3 | **2** (G50, G37) |
| 3 | contiguity family: p0(q) U = p1(q) M1 + p2(q) M2 + r(q) with M_i library members of the family, degrees ≤ 12, verified to q^579 | **3** (A25, G74, G28) |
| | **reduced to library objects** | **30** |
| | not reduced | 86 = 65 independent + 2 combinations of those (G05, G24) + 19 mirror images |

For the 86 that did not reduce, three necessary conditions for "U is q^δ times a (mock) modular form" were tested. All three are numerical, not proofs.

| step | test | result on the 86 |
|---|---|---|
| 5 | growth exponent: t·log U(e^−t) → κπ², κ computed from dilogarithms at the saddle point; κ must be rational at q → 1 and q → −1 | 36 irrational, 21 rational and positive, 29 no growth |
| 6 | where κ > 0: ln U(e^−t) − κπ²/t = w ln t + c0 + c1 t + (exponentially small), so c2 = c3 = 0. Fitted at 90 digits; every member of the contiguity family tested | of 21: **2 pass** (G61, G02), 19 fail |
| 7 | the same at q = ζe^−t, ζ = e^(2πi/k), k = 2, 3, 4, 5, 6, 8, 10, 12, 16 | of 31: 25 fail, 2 pass again (G61, G02), 4 no growth |
| | **verdict** | 36 ruled out, 44 fail, **2 pass**, 4 not testable (A24, A30, A31, A37) |

The controls behave as they should. Rogers–Ramanujan G, the fifth-order f0, φ0, ψ1, the sixth-order ρ and the third-order f, φ, ω pass with |c2| < 10^−63 at every cusp where they grow (f at k = 2, 4, 6, 8, 10, 12, 16 with κ = 1/24, 1/96, …, 1/1536). The Nahm sum with A = 3/2 has irrational κ. A12 = Σ q^(n²+n)(−q;q²)_n, the half-way member between the fifth-order φ0 and φ1, has the same κ = 1/120 but c2 = 0.0200.

In step 6 every family member that passes is either already in the library (third-order ω, ψ, ν(−q); tenth-order φ, ψ) or is G61. The test found nothing the library did not know, except G61.

### The one pair that passes: G61, G02 — FOUND

G61 = Σ q^(n²) (−q;q²)_n (−q²;q²)_n / (−q⁶;q⁶)_n. Since (zq²;q²)_n (q²/z;q²)_n = (−q⁶;q⁶)_n / (−q²;q²)_n at z = e^(πi/3), this is

  Σ q^(n²) (−q;q²)_n / ((zq²;q²)_n (q²/z;q²)_n) at z = e^(πi/3),

the two-variable generating function of the M2-rank of partitions without repeated odd parts, Lovejoy–Osburn [LO] eq. (1.1). Its mock modularity is the subject of [JS] (after Bringmann–Ono–Rhoades). G02 = G61(−q). It passes at q → 1 (κ = 1/72), k = 5 (κ = 1/1800) and k = 12 (κ = 1/288) with w = −1/2, c1 = −1/8, |c2| < 10^−63.

This is the same mechanism as G01 = γ(q) in the Task 1 log (the rank function at a cube root of unity). The M2-rank at sixth roots of unity is treated by Mao; I did not read that paper `[CITATION NEEDED: Mao, M2-rank of partitions without repeated odd parts modulo 6 and 10, Ramanujan J.]`. Whether G61 is a combination of classical mock theta functions was not examined `[TODO: RESULT]`.

### Searches run for the series that did not reduce

- **S1** Exact comparison with the library (455 objects, 2018 with dilations; includes the 45 named mock theta functions and 181 products). No relation for any of the 86 under steps 2–3.
- **S2** arXiv:1208.1421 (Hickerson–Mortenson), queried through the fetch tool for the eight cleanest series by formula (A34, A12, A33, A36, A23, A24, G56, G43, and their q → −q images A35, A10, G78). Answer: none appears. The tool read characters 0–100000 of 169287, which covers the list of mock theta functions in §4 but not §6.1–§8. → NOT FOUND for these 11.
- **S3** Slater's list and the McLaughlin–Sills–Zimmer survey contain sum = product identities. None of the 86 is an infinite product (periods ≤ 150, to q^400), so none can be a sum side there as it stands. Combinations of two or three products were tested only against products in the library or in the family window.
- **S4** Web queries, verbatim: `M2-rank partitions without repeated odd parts generating function modulo 6 and 10 Mao`; `Lovejoy Osburn M2-rank differences for partitions without repeated odd parts generating function`; `Ramanujan lost notebook partial theta identity "q^n/(-q;q)_{2n}" sum q^{12n^2+n}(1-q^{22n+11})`; `Cui Gu "Some new mock theta functions" Advances in Applied Mathematics 2021 Bailey pairs definitions`; `Vlasenko Zwegers Nahm's conjecture asymptotic computations and counterexamples modularity asymptotic expansion q-hypergeometric series`.
- **Not read** `[CITATION NEEDED]`: Slater 1952 and the Lost Notebook in the original (used through [MSZ], [HM]); Andrews 2012 (only (1.14) and its companion are in the library, from a secondary source); Gordon–McIntosh; Lovejoy–Osburn on the Bailey chain; Cui–Gu and Gu–Hao (abstracts only). The 73 series marked NOT SEARCHED were not looked up in any of these.

If steps 5–7 are right, none of the 80 failing series can appear in those papers as a mock theta function. That is an inference from numerical tests, not a literature result.

## Task 3 — the proof attempt

Cleanest NOT FOUND series: **A34 = Σ q^(2n²) (q;q²)_n**.

1. *Numerical verification to q^600.* The series was computed to q^600. There is nothing to verify it against: no identity for A34 is known to the project or was found.
2. *Bailey pair.* For β_n defined by A34 and each of 19 Bailey-lemma weights (bases q, q², q⁴; a ∈ {1, q, q², q³, q⁴}; weights Q^(n²)a^n and (ρ;Q)_n(−ρ)^n Q^(n(n−1)/2) with ρ² = aQ), the unique α_n was computed for n ≤ 8 from the inversion formula. Under 75 normalisations α_n is never a short Laurent polynomial. The same computation recovers the known pairs for G, f0, f, ψ1 and the seventh-order F0. **The proof fails here**: no closed form for α_n, so no pair to insert in Bailey's lemma. I did not invent one.
3. *Why nothing is missing that could be supplied.* A34(−q) = A35 has κ = 0.00491386664254569… at q → 1, not a rational with denominator ≤ 3000 to 30 digits. A theta-type or Hecke-type right-hand side would force κ rational.

The same holds for all 86: step 4 of the script finds a short α_n for none of them. For G61 the Bailey route was not pursued because the object is already in the literature.

Proofs that do exist are elementary and not new. Example (A25): with c_b = Σ q^((n²+bn)/2) (−q)_n/(q;q²)_(n+1), multiplying the summand by 1 − q^(2n+1) and shifting n gives c_b − q c_(b+4) = 1 + q^((1+b)/2)(c_(b+2) + q c_(b+4)). At b = 1, with ρ = c_1, σ = q c_3 and A25 = c_1 − q c_5, this is (1 + q)·A25 = 1 + qρ(q) + σ(q).

## What is and is not established

- Exact: the 30 reductions (to q^579, or q^400 for the two product recognitions). The index-shift and dilation cases are termwise identities; the contiguity and Lambert cases have short proofs of the kind shown above, written out only for A25 `[TODO: PROOF]` for the other six.
- Numerical only: steps 5–7. Irrationality of κ is not proved. "Fails the cusp test" excludes U being a single (mock) modular form times a power of q; it does not exclude a combination with polynomial coefficients of modular objects lying outside the family window (|j| ≤ 4, offsets 0/1).
- Citations read through the fetch tool, not from the journal: [MSZ] (2.16.4), (2.18.6) and their attributions. Partial theta entry numbers in the Lost Notebook: `[CITATION NEEDED]`. Six of the SAME hits are products held in the library without an MSZ number: `[CITATION NEEDED]`.
- Not done: the four untestable series at cusps beyond k = 16; any individual search for 73 series.

## Sources

- [MSZ] McLaughlin, Sills, Zimmer, *Rogers–Ramanujan–Slater type identities*, arXiv:1901.00946: (2.16.4) attributed to Sills, Int. J. Number Theory 3 (2007), eq. (5.5); (2.18.6) attributed to McLaughlin–Sills, J. Math. Anal. Appl. (2008), p. 766, eq. (1.5) `[CITATION NEEDED: volume]`.
- [HM] Hickerson, Mortenson, arXiv:1208.1421, §4.
- [LO] Lovejoy, Osburn, *M2-rank differences for partitions without repeated odd parts*, J. Théor. Nombres Bordeaux 21 (2009) 313–334, arXiv:0705.4535, eq. (1.1).
- [JS] Jennings-Shaffer, Trans. Amer. Math. Soc. 371 (2019) 249–277, arXiv:1601.06674.
- [P] Patkowski, arXiv:1502.02470, eq. (4.6).
- [LN-II] Andrews, Berndt, *Ramanujan's Lost Notebook, Part II*, ch. 6 "Partial theta functions".
- Asymptotic criterion: Vlasenko, Zwegers, arXiv:1104.4008 (Lemma 2.2); arXiv:1902.05199, Theorem 1; Garoufalidis, Zagier, arXiv:1812.07690 (roots of unity).

## Files

`ramanujan_check_116.py` · `ramanujan_check_116_log.txt` · `ramanujan_116_list.txt` · `ramanujan_116_status.txt` · `make_report_116.py`

Run: `python3 ramanujan_check_116.py ramanujan_hecke_probe_log.txt ramanujan_reduce_candidates_log.txt` in the project directory.

## All 116, cleanest first

"FOUND" = identified with a published object (the evidence column gives the identity; U is the series). "NOT FOUND (S1–S4)" = the searches above were run for this series. "NOT SEARCHED" = no individual search; the evidence column gives the modularity test. κ is the growth exponent at the cusp named.

| # | id | series (sum over n >= 0) | source | literature | evidence |
|---|---|---|---|---|---|
| 1 | A34 | `q^(2n^2) (q;q^2)_n` | grammar A mirror image of A35 | NOT FOUND (S1-S4) | RULED OUT (kappa not rational); q -> 1: kappa = 0;  q -> -1: kappa = 0.0049138666425456899757 NOT RATIONAL |
| 2 | A10 | `q^(n^2+n) (q;q^2)_n` | grammar A mirror image of A12 | NOT FOUND (S1-S4) | FAILS the cusp test; no modular member in its family; q -> 1: kappa = 0;  q -> -1: kappa = 1/120 |
| 3 | A35 | `q^(2n^2) (-q;q^2)_n` | grammar A mirror image of A34 | NOT FOUND (S1-S4) | RULED OUT (kappa not rational); q -> 1: kappa = 0.0049138666425456899757 NOT RATIONAL;  q -> -1: kappa = 0; mirror image (q -> -q) of A34 |
| 4 | A12 | `q^(n^2+n) (-q;q^2)_n` | grammar A mirror image of A10 | NOT FOUND (S1-S4) | FAILS the cusp test; no modular member in its family; q -> 1: kappa = 1/120;  q -> -1: kappa = 0; mirror image (q -> -q) of A10 |
| 5 | A33 | `q^(2n^2) 1 / (-q;q)_n` | grammar A | NOT FOUND (S1-S4) | FAILS the cusp test at k = 2, 4, 6, 8; q -> 1: kappa = 0 |
| 6 | A36 | `q^(2n^2) (-q^2;q^2)_n` | grammar A | NOT FOUND (S1-S4) | RULED OUT (kappa not rational); q -> 1: kappa = 0.0049138666425456899757 NOT RATIONAL;  q -> -1: kappa = 0.0049138666425456899757 NOT RATIONAL |
| 7 | A23 | `q^(n(n+1)/2) (-q;q^2)_n` | grammar A | NOT FOUND (S1-S4) | RULED OUT (kappa not rational); q -> 1: kappa = 0.0129708176869838281951 NOT RATIONAL |
| 8 | A24 | `q^(n(n+1)/2) 1 / (-q^2;q^2)_n` | grammar A | NOT FOUND (S1-S4) | NOT TESTABLE (no exponential growth at the cusps tested); q -> 1: kappa = 0 |
| 9 | G50 | `q^((2 n^2 +4 n)/2) 1 / (q;q)_n` | remove x=0 in (q;q^2)_{n+1} [parent 2.14.1] | FOUND | q U = G(q) - H(q), the Rogers-Ramanujan functions = MSZ (2.5.3), (2.5.1) |
| 10 | G56 | `q^((2 n^2 +0 n)/2) (-q^3;q^6)_n` | remove x=0 in (q^2;q^2)_{2n} [parent 2.24.2] mirror image of G78 | NOT FOUND (S1-S4) | RULED OUT (kappa not rational); q -> 1: kappa = 0.0053613364760656593155 NOT RATIONAL |
| 11 | G43 | `q^((3 n^2 -1 n)/2) 1 / (q;q^2)_n` | remove x=0 in (q;q)_n [parent 2.10.5] | NOT FOUND (S1-S4) | RULED OUT (kappa not rational); q -> 1: kappa = 0.0367528000241209766909 NOT RATIONAL |
| 12 | G66 | `q^((6 n^2 -4 n)/2) 1 / (q;q^2)_n` | remove x=0 in (q^4;q^4)_n [parent 2.5.5(-q)] mirror image of G10 | NOT SEARCHED [TODO: RESULT] | RULED OUT (kappa not rational); q -> 1: kappa = 0.0286958489796828384715 NOT RATIONAL |
| 13 | G68 | `q^((6 n^2 +0 n)/2) 1 / (q;q^2)_n` | remove x=0 in (q^4;q^4)_n [parent 2.5.7(-q)] mirror image of G15 | NOT SEARCHED [TODO: RESULT] | RULED OUT (kappa not rational); q -> 1: kappa = 0.0286958489796828384715 NOT RATIONAL |
| 14 | G64 | `q^((6 n^2 -4 n)/2) 1 / (q^4;q^4)_n` | remove x=0 in (-q;q^2)_n [parent 2.5.5(-q)] mirror image of G09 | NOT SEARCHED [TODO: RESULT] | RULED OUT (kappa not rational); q -> 1: kappa = 0.0183764000120604883454 NOT RATIONAL |
| 15 | G67 | `q^((6 n^2 +0 n)/2) 1 / (q^4;q^4)_n` | remove x=0 in (-q;q^2)_n [parent 2.5.7(-q)] mirror image of G14 | NOT SEARCHED [TODO: RESULT] | RULED OUT (kappa not rational); q -> 1: kappa = 0.0183764000120604883454 NOT RATIONAL |
| 16 | G16 | `q^((2 n^2 +4 n)/2) 1 / (-q^4;q^4)_n` | flip x=-1 in (q^4;q^4)_n [parent 2.5.8] mirror image of G69 | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test at k = 8; q -> 1: kappa = 0 |
| 17 | G18 | `q^((2 n^2 +0 n)/2) 1 / (-q^4;q^4)_n` | flip x=-1 in (q^4;q^4)_n [parent 2.5.9] mirror image of G70 | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test at k = 8; q -> 1: kappa = 0 |
| 18 | G40 | `q^((3 n^2 +3 n)/2) 1 / (q;q^2)_{n+1}` | remove x=0 in (q;q)_n [parent 2.10.4] | NOT SEARCHED [TODO: RESULT] | RULED OUT (kappa not rational); q -> 1: kappa = 0.0367528000241209766909 NOT RATIONAL |
| 19 | G45 | `q^((3 n^2 +1 n)/2) 1 / (q;q^2)_{n+1}` | remove x=0 in (q;q)_n [parent 2.10.6] | NOT SEARCHED [TODO: RESULT] | RULED OUT (kappa not rational); q -> 1: kappa = 0.0367528000241209766909 NOT RATIONAL |
| 20 | G78 | `(-1)^n q^((2 n^2 +0 n)/2) (q^3;q^6)_n` | remove x=0 in (q^2;q^2)_{2n} [parent 2.24.2(-q)] mirror image of G56 | NOT FOUND (S1-S4) | RULED OUT (kappa not rational); q -> -1: kappa = 0.0053613364760656593155 NOT RATIONAL; mirror image (q -> -q) of G56 |
| 21 | G19 | `q^((4 n^2 +4 n)/2) 1 / (q^4;q^8)_{n+1}` | half half-shift [parent 2.5.9] | FOUND | = phi(q^4), tenth-order phi  [HM (4.43)] |
| 22 | G63 | `(-1)^n q^((2 n^2 +0 n)/2) (-q^2;q^2)_n` | remove x=0 in (q;q)_{2n+1} [parent 2.4.7(-q)] | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test; no modular member in its family; q -> -1: kappa = 1/120 |
| 23 | G17 | `q^((4 n^2 +12 n)/2) 1 / (q^4;q^8)_{n+1}` | half half-shift [parent 2.5.8] | FOUND | = q^-4 psi(q^4), tenth-order psi  [HM (4.44)] |
| 24 | G10 | `(-1)^n q^((6 n^2 -4 n)/2) 1 / (-q;q^2)_n` | remove x=0 in (q^4;q^4)_n [parent 2.5.5] mirror image of G66 | NOT SEARCHED [TODO: RESULT] | RULED OUT (kappa not rational); q -> -1: kappa = 0.0286958489796828384715 NOT RATIONAL; mirror image (q -> -q) of G66 |
| 25 | G15 | `(-1)^n q^((6 n^2 +0 n)/2) 1 / (-q;q^2)_n` | remove x=0 in (q^4;q^4)_n [parent 2.5.7] mirror image of G68 | NOT SEARCHED [TODO: RESULT] | RULED OUT (kappa not rational); q -> -1: kappa = 0.0286958489796828384715 NOT RATIONAL; mirror image (q -> -q) of G68 |
| 26 | G09 | `(-1)^n q^((6 n^2 -4 n)/2) 1 / (q^4;q^4)_n` | remove x=0 in (-q;q^2)_n [parent 2.5.5] mirror image of G64 | NOT SEARCHED [TODO: RESULT] | RULED OUT (kappa not rational); q -> -1: kappa = 0.0183764000120604883454 NOT RATIONAL; mirror image (q -> -q) of G64 |
| 27 | G11 | `(-1)^n q^((6 n^2 +4 n)/2) 1 / (q^4;q^4)_n` | remove x=0 in (-q;q^2)_{n+1} [parent 2.5.6] | NOT SEARCHED [TODO: RESULT] | RULED OUT (kappa not rational); q -> -1: kappa = 0.0183764000120604883454 NOT RATIONAL |
| 28 | G14 | `(-1)^n q^((6 n^2 +0 n)/2) 1 / (q^4;q^4)_n` | remove x=0 in (-q;q^2)_n [parent 2.5.7] mirror image of G67 | NOT SEARCHED [TODO: RESULT] | RULED OUT (kappa not rational); q -> -1: kappa = 0.0183764000120604883454 NOT RATIONAL; mirror image (q -> -q) of G67 |
| 29 | G69 | `(-1)^n q^((2 n^2 +4 n)/2) 1 / (-q^4;q^4)_n` | flip x=-1 in (q^4;q^4)_n [parent 2.5.8(-q)] mirror image of G16 | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test at k = 8; q -> -1: kappa = 0; mirror image (q -> -q) of G16 |
| 30 | G70 | `(-1)^n q^((2 n^2 +0 n)/2) 1 / (-q^4;q^4)_n` | flip x=-1 in (q^4;q^4)_n [parent 2.5.9(-q)] mirror image of G18 | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test at k = 8; q -> -1: kappa = 0; mirror image (q -> -q) of G18 |
| 31 | G13 | `(-1)^n q^((6 n^2 +4 n)/2) 1 / (-q;q^2)_{n+1}` | remove x=0 in (q^4;q^4)_n [parent 2.5.6] | NOT SEARCHED [TODO: RESULT] | RULED OUT (kappa not rational); q -> -1: kappa = 0.0286958489796828384715 NOT RATIONAL |
| 32 | A37 | `q^(2n^2) (q;q)_n(q;q)_n` | grammar A | NOT SEARCHED [TODO: RESULT] | NOT TESTABLE (no exponential growth at the cusps tested); q -> 1: kappa = 0 |
| 33 | A08 | `q^(n^2) (q;q^2)_n(-q;q^2)_n` | grammar A | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test at k = 4, 8; q -> 1: kappa = 0 |
| 34 | A04 | `q^(n^2) (-q;q)_n / (q;q^2)_n` | grammar A | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test; no modular member in its family; q -> 1: kappa = 1/15 |
| 35 | A02 | `q^(n^2) (-q;q^2)_n / (-q;q)_n` | grammar A | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test at k = 4, 8; q -> 1: kappa = 0 |
| 36 | A38 | `q^(2n^2) (q;q)_n / (-q;q^2)_n` | grammar A | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test at k = 2, 6; q -> 1: kappa = 0 |
| 37 | A01 | `q^(n^2) (q;q)_n / (-q^2;q^2)_n` | grammar A | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test at k = 4, 8; q -> 1: kappa = 0 |
| 38 | A05 | `q^(n^2) 1 / (q;q^2)_n(q;q^2)_n` | grammar A | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test; no modular member in its family; q -> 1: kappa = 1/10 |
| 39 | A14 | `q^(n^2+n) 1 / (-q;q)_n(-q;q)_n` | grammar A | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test at k = 2, 4, 6, 8; q -> 1: kappa = 0 |
| 40 | A18 | `q^(n^2+n) (-q;q)_n / (q;q^2)_n` | grammar A | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test; no modular member in its family; q -> 1: kappa = 1/15 |
| 41 | A40 | `q^(2n^2) 1 / (-q;q)_n(q;q^2)_n` | grammar A | NOT SEARCHED [TODO: RESULT] | RULED OUT (kappa not rational); q -> 1: kappa = 0.0201724115969903013598 NOT RATIONAL |
| 42 | A41 | `q^(2n^2) (-q;q^2)_n / (-q;q)_n` | grammar A | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test at k = 4, 8; q -> 1: kappa = 0 |
| 43 | A06 | `q^(n^2) 1 / (q;q^2)_n(-q;q^2)_n` | grammar A | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test; no modular member in its family; q -> 1: kappa = 1/40 |
| 44 | A16 | `q^(n^2+n) (-q;q^2)_n / (-q;q)_n` | grammar A | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test at k = 4, 8; q -> 1: kappa = 0 |
| 45 | A39 | `q^(2n^2) (q;q)_n / (-q^2;q^2)_n` | grammar A | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test at k = 4, 8; q -> 1: kappa = 0 |
| 46 | A43 | `q^(2n^2) 1 / (q;q^2)_n(q;q^2)_n` | grammar A mirror image of A45 | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test; modular members in its family; q -> 1: kappa = 1/12;  q -> -1: kappa = 0 |
| 47 | A03 | `q^(n^2) 1 / (-q;q)_n(-q^2;q^2)_n` | grammar A | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test at k = 2, 4, 6, 8; q -> 1: kappa = 0 |
| 48 | A07 | `q^(n^2) (-q^2;q^2)_n / (q;q^2)_n` | grammar A | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test; no modular member in its family; q -> 1: kappa = 1/16 |
| 49 | A13 | `q^(n^2+n) (q;q)_n / (-q^2;q^2)_n` | grammar A | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test at k = 4, 8; q -> 1: kappa = 0 |
| 50 | A19 | `q^(n^2+n) (-q;q^2)_n / (q;q^2)_n` | grammar A mirror image of A21 | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test; no modular member in its family; q -> 1: kappa = 1/16;  q -> -1: kappa = 0 |
| 51 | A21 | `q^(n^2+n) (q;q^2)_n / (-q;q^2)_n` | grammar A mirror image of A19 | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test; no modular member in its family; q -> 1: kappa = 0;  q -> -1: kappa = 1/16; mirror image (q -> -q) of A19 |
| 52 | A30 | `q^(n(n+1)/2) (q;q^2)_n(-q;q^2)_n` | grammar A | NOT SEARCHED [TODO: RESULT] | NOT TESTABLE (no exponential growth at the cusps tested); q -> 1: kappa = 0 |
| 53 | A25 | `q^(n(n+1)/2) (-q;q)_n / (q;q^2)_n` | grammar A | FOUND | (1 + q) U = 1 + q rho(q) + sigma(q), sixth-order rho, sigma  [HM sect. 4] |
| 54 | A27 | `q^(n(n+1)/2) (-q;q)_n(-q^2;q^2)_n` | grammar A | NOT SEARCHED [TODO: RESULT] | RULED OUT (kappa not rational); q -> 1: kappa = 0.0433962491588951117928 NOT RATIONAL |
| 55 | A42 | `q^(2n^2) 1 / (-q;q)_n(-q^2;q^2)_n` | grammar A | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test at k = 2, 4, 6, 8; q -> 1: kappa = 0 |
| 56 | A44 | `q^(2n^2) (q;q^2)_n / (-q^2;q^2)_n` | grammar A mirror image of A46 | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test at k = 4, 8; q -> 1: kappa = 0;  q -> -1: kappa = 0 |
| 57 | A45 | `q^(2n^2) 1 / (-q;q^2)_n(-q;q^2)_n` | grammar A mirror image of A43 | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test; modular members in its family; q -> 1: kappa = 0;  q -> -1: kappa = 1/12; mirror image (q -> -q) of A43 |
| 58 | A17 | `q^(n^2+n) 1 / (-q;q)_n(-q^2;q^2)_n` | grammar A | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test at k = 2, 4, 6, 8; q -> 1: kappa = 0 |
| 59 | A46 | `q^(2n^2) (-q;q^2)_n / (-q^2;q^2)_n` | grammar A mirror image of A44 | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test at k = 4, 8; q -> 1: kappa = 0;  q -> -1: kappa = 0; mirror image (q -> -q) of A44 |
| 60 | A28 | `q^(n(n+1)/2) (-q;q^2)_n / (q;q^2)_n` | grammar A | NOT SEARCHED [TODO: RESULT] | RULED OUT (kappa not rational); q -> 1: kappa = 0.0759369576582115687550 NOT RATIONAL |
| 61 | A32 | `q^(n(n+1)/2) (-q;q^2)_n(-q^2;q^2)_n` | grammar A | NOT SEARCHED [TODO: RESULT] | RULED OUT (kappa not rational); q -> 1: kappa = 0.0367528000241209766909 NOT RATIONAL |
| 62 | A29 | `q^(n(n+1)/2) (-q^2;q^2)_n / (q;q^2)_n` | grammar A | NOT SEARCHED [TODO: RESULT] | RULED OUT (kappa not rational); q -> 1: kappa = 0.0759369576582115687550 NOT RATIONAL |
| 63 | G35 | `q^((1 n^2 +1 n)/2) (-q;q^2)_n(-q;q)_n` | remove x=0 in (q;q)_{2n+1} [parent 2.8.7] | NOT SEARCHED [TODO: RESULT] | RULED OUT (kappa not rational); q -> 1: kappa = 0.0433962491588951117928 NOT RATIONAL |
| 64 | G37 | `q^((1 n^2 +3 n)/2) (-q;q)_n / (q;q)_n` | remove x=0 in (q;q^2)_{n+1} [parent 2.10.1] | FOUND | q U = MSZ (2.4.5) - MSZ (2.4.3)  (both products; Lebesgue's identity at a = -q^2 and a = -q) |
| 65 | A31 | `q^(n(n+1)/2) 1 / (-q;q^2)_n(-q^2;q^2)_n` | grammar A | NOT SEARCHED [TODO: RESULT] | NOT TESTABLE (no exponential growth at the cusps tested); q -> 1: kappa = 0 |
| 66 | G04 | `q^((2 n^2 +0 n)/2) (-1;q)_n / (q;q^2)_n` | remove x=0 in (q;q)_n [parent 2.3.3] | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test; no modular member in its family; q -> 1: kappa = 1/15 |
| 67 | G42 | `q^((3 n^2 -1 n)/2) 1 / (q;q^2)_n(-q;q)_n` | flip x=-1 in (q;q)_n [parent 2.10.5] | NOT SEARCHED [TODO: RESULT] | RULED OUT (kappa not rational); q -> 1: kappa = 0.0217266939194523171193 NOT RATIONAL |
| 68 | G36 | `q^((1 n^2 +1 n)/2) (-1;q^2)_n / (q;q^2)_n` | remove x=0 in (q;q)_n [parent 2.8.8] | NOT SEARCHED [TODO: RESULT] | RULED OUT (kappa not rational); q -> 1: kappa = 0.0759369576582115687550 NOT RATIONAL |
| 69 | G57 | `q^((4 n^2 +0 n)/2) (q^3;q^6)_n / (q;q^2)_n` | remove x=0 in (q^2;q^2)_{2n} [parent 2.36.6] mirror image of G79 | NOT SEARCHED [TODO: RESULT] | RULED OUT (kappa not rational); q -> 1: kappa = 0.0104833541951326735176 NOT RATIONAL;  q -> -1: kappa = 0 |
| 70 | G05 | `q^((2 n^2 +0 n)/2) (-q;q)_n / (q;q^2)_{n+1}` | remove x=0 in (q;q)_n [parent 2.3.4] | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test; no modular member in its family; q -> 1: kappa = 1/15; combination of other series of this list (see log) |
| 71 | G24 | `q^((2 n^2 +2 n)/2) (-q;q)_n / (q;q^2)_{n+1}` | remove x=0 in (q;q)_n [parent 2.6.5] | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test; no modular member in its family; q -> 1: kappa = 1/15; combination of other series of this list (see log) |
| 72 | G21 | `q^((2 n^2 +4 n)/2) (-q;q^2)_n / (-q^4;q^4)_n` | flip x=-1 in (q^4;q^4)_n [parent 2.6.2] mirror image of G72 | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test at k = 8; q -> 1: kappa = 0 |
| 73 | G39 | `q^((3 n^2 +3 n)/2) 1 / (q;q^2)_{n+1}(-q;q)_n` | flip x=-1 in (q;q)_n [parent 2.10.4] | NOT SEARCHED [TODO: RESULT] | RULED OUT (kappa not rational); q -> 1: kappa = 0.0217266939194523171193 NOT RATIONAL |
| 74 | G44 | `q^((3 n^2 +1 n)/2) 1 / (q;q^2)_{n+1}(-q;q)_n` | flip x=-1 in (q;q)_n [parent 2.10.6] | NOT SEARCHED [TODO: RESULT] | RULED OUT (kappa not rational); q -> 1: kappa = 0.0217266939194523171193 NOT RATIONAL |
| 75 | G65 | `q^((6 n^2 -4 n)/2) 1 / (q;q^2)_n(-q^4;q^4)_n` | flip x=-1 in (q^4;q^4)_n [parent 2.5.5(-q)] | NOT SEARCHED [TODO: RESULT] | RULED OUT (kappa not rational); q -> 1: kappa = 0.0192980609593084155487 NOT RATIONAL |
| 76 | G74 | `q^((4 n^2 +4 n)/2) 1 / (q;q^2)_n(-q^2;q^2)_n` | remove x=0 in (q^2;q^2)_n [parent 2.7.2(-q)] mirror image of G28 | FOUND | (1 + q) U = 2 + q M1 - M2, M1, M2 = the companion of Andrews 2012 (1.14) and Andrews 2012 (1.14), at -q |
| 77 | G79 | `q^((4 n^2 +0 n)/2) (-q^3;q^6)_n / (-q;q^2)_n` | remove x=0 in (q^2;q^2)_{2n} [parent 2.36.6(-q)] mirror image of G57 | NOT SEARCHED [TODO: RESULT] | RULED OUT (kappa not rational); q -> 1: kappa = 0;  q -> -1: kappa = 0.0104833541951326735176 NOT RATIONAL; mirror image (q -> -q) of G57 |
| 78 | G28 | `q^((4 n^2 +4 n)/2) 1 / (-q;q^2)_n(-q^2;q^2)_n` | remove x=0 in (q^2;q^2)_n [parent 2.7.2] mirror image of G74 | FOUND | (1 - q) U = 2 - q M1 - M2, M2 = sum q^(2n^2)/(-q;q)_2n = Andrews 2012 (1.14), M1 = its companion sum q^(2n^2+2n)/(-q;q)_(2n+1) |
| 79 | G32 | `q^((1 n^2 +1 n)/2) (-q^2;q^2)_n / (q;q^2)_{n+1}` | remove x=0 in (q;q)_n [parent 2.8.6] | NOT SEARCHED [TODO: RESULT] | RULED OUT (kappa not rational); q -> 1: kappa = 0.0759369576582115687550 NOT RATIONAL |
| 80 | G23 | `q^((4 n^2 +4 n)/2) (-q^4;q^4)_n / (q^4;q^8)_{n+1}` | half half-shift [parent 2.6.3] | FOUND | = rho(q^4), sixth-order rho  [HM sect. 4] |
| 81 | G22 | `q^((4 n^2 +12 n)/2) (-q^4;q^4)_n / (q^4;q^8)_{n+1}` | half half-shift [parent 2.6.2] | FOUND | = q^-4 sigma(q^4), sixth-order sigma  [HM sect. 4] |
| 82 | G72 | `(-1)^n q^((2 n^2 +4 n)/2) (q;q^2)_n / (-q^4;q^4)_n` | flip x=-1 in (q^4;q^4)_n [parent 2.6.2(-q)] mirror image of G21 | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test at k = 8; q -> -1: kappa = 0; mirror image (q -> -q) of G21 |
| 83 | G46 | `q^((6 n^2 +8 n)/2) 1 / (q^4;q^4)_{n+1}(q;q^2)_{n+1}` | half half-shift [parent 2.10.6] | FOUND | = q^-1 (P - 1), P = MSZ (2.5.5) with q -> -q (a product) |
| 84 | G52 | `q^((4 n^2 +8 n)/2) 1 / (q^4;q^4)_{n+1}(q;q^2)_{n+1}` | half half-shift [parent 2.14.2] | FOUND | = q^-2 (P - 1), P = sum q^(2n^2)/((q;q^2)_n (q^4;q^4)_n), an infinite product in the library  [CITATION NEEDED: its number in MSZ] |
| 85 | G41 | `q^((6 n^2 +12 n)/2) 1 / (q^4;q^4)_{n+1}(q;q^2)_{n+1}` | half half-shift [parent 2.10.4] | FOUND | = q^-3 (P - 1), P = sum q^(3n^2)/((q;q^2)_n (q^4;q^4)_n), an infinite product in the library  [CITATION NEEDED: its number in MSZ] |
| 86 | G51 | `q^((4 n^2 +12 n)/2) 1 / (q^4;q^4)_{n+1}(q;q^2)_{n+1}` | half half-shift [parent 2.14.1] | FOUND | = q^-4 (P - 1), P = sum q^(2n^2+2n)/((q;q^2)_n (q^4;q^4)_n), an infinite product in the library  [CITATION NEEDED: its number in MSZ] |
| 87 | G54 | `q^((4 n^2 +8 n)/2) 1 / (q^4;q^4)_{n+1}(q^2;q^4)_{n+1}` | half half-shift [parent 2.20.5] | FOUND | = q^-2 (P(q^2) - 1), P = sum q^(n^2)/(q;q)_2n = MSZ (2.20.2), Slater 79/98 |
| 88 | G53 | `q^((4 n^2 +12 n)/2) 1 / (q^4;q^4)_{n+1}(q^2;q^4)_{n+1}` | half half-shift [parent 2.20.1] | FOUND | = q^-4 (P(q^2) - 1), P = sum q^(n^2+n)/(q;q)_2n = MSZ (2.20.3), Slater 99 |
| 89 | G12 | `(-1)^n q^((6 n^2 +4 n)/2) 1 / (-q;q^2)_{n+1}(-q^4;q^4)_n` | flip x=-1 in (q^4;q^4)_n [parent 2.5.6] | NOT SEARCHED [TODO: RESULT] | RULED OUT (kappa not rational); q -> -1: kappa = 0.0192980609593084155487 NOT RATIONAL |
| 90 | G03 | `q^((2 n^2 +0 n)/2) (-1;q)_n / (q;q^2)_n(-q;q)_n` | flip x=-1 in (q;q)_n [parent 2.3.3] | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test; modular members in its family; q -> 1: kappa = 1/24 |
| 91 | G38 | `q^((1 n^2 +1 n)/2) (-1;q)_n / (q;q^2)_n(-q;q)_n` | flip x=-1 in (q;q)_n [parent 2.10.3] | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test; modular members in its family; q -> 1: kappa = 1/20 |
| 92 | G62 | `q^((2 n^2 +2 n)/2) (-1;q^2)_n / (q;q^2)_n(-q^2;q^2)_n` | flip x=-1 in (q;q)_{2n} [parent 2.3.6(-q)] mirror image of G07 | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test; modular members in its family; q -> 1: kappa = 1/24;  q -> -1: kappa = 0 |
| 93 | G07 | `q^((2 n^2 +2 n)/2) (-1;q^2)_n / (-q;q^2)_n(-q^2;q^2)_n` | flip x=-1 in (q;q)_{2n} [parent 2.3.6] mirror image of G62 | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test; modular members in its family; q -> 1: kappa = 0;  q -> -1: kappa = 1/24; mirror image (q -> -q) of G62 |
| 94 | G47 | `q^((2 n^2 +4 n)/2) (q;q^2)_n / (q;q^2)_{n+1}(q^2;q^2)_n` | flip x=-1 in (-q;q^2)_n [parent 2.12.2] mirror image of G75 | FOUND | = (-q;q^2)_inf * sum_k q^k/(-q;q^2)_(k+1); inner sum = sum (-1)^n q^(6n^2+4n) (1 + q^(4n+2)) to q^579, a partial theta function  [LN-II ch. 6; entry number CITATION NEEDED] |
| 95 | G58 | `q^((4 n^2 +0 n)/2) (q^3;q^6)_n / (q^2;q^4)_n(q^4;q^4)_n` | remove x=0 in (q;q^2)_n [parent 2.36.6] mirror image of G80 | NOT SEARCHED [TODO: RESULT] | RULED OUT (kappa not rational); q -> 1: kappa = 0.0269743300036298406237 NOT RATIONAL;  q -> -1: kappa = 0.0603473637868969837975 NOT RATIONAL |
| 96 | G61 | `q^((2 n^2 +0 n)/2) (-q;q^2)_n(-q^2;q^2)_n / (-q^6;q^6)_n` | root x=exp(pi i/3) in (q^2;q^2)_n^2 [parent 2.1.10(-q)] mirror image of G02 | FOUND | = R2(e^(pi i/3); q), the M2-rank generating function sum q^(n^2) (-q;q^2)_n/((z q^2;q^2)_n (q^2/z;q^2)_n) at z = e^(pi i/3)  [LO (1.1)] |
| 97 | G80 | `q^((4 n^2 +0 n)/2) (-q^3;q^6)_n / (q^2;q^4)_n(q^4;q^4)_n` | remove x=0 in (q;q^2)_n [parent 2.36.6(-q)] mirror image of G58 | NOT SEARCHED [TODO: RESULT] | RULED OUT (kappa not rational); q -> 1: kappa = 0.0603473637868969837975 NOT RATIONAL;  q -> -1: kappa = 0.0269743300036298406237 NOT RATIONAL; mirror image (q -> -q) of G58 |
| 98 | G48 | `q^((2 n^2 +4 n)/2) (-q;q^2)_n / (-q;q^2)_{n+1}(-q^2;q^2)_n` | flip x=-1 in (q;q)_{2n+1} [parent 2.12.2] mirror image of G76 | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test at k = 4, 8; q -> 1: kappa = 0 |
| 99 | G55 | `q^((2 n^2 +0 n)/2) (-q^3;q^6)_n / (-q^2;q^4)_n(-q^4;q^4)_n` | flip x=-1 in (q^2;q^2)_{2n} [parent 2.24.2] mirror image of G77 | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test at k = 3, 4, 8; q -> 1: kappa = 0 |
| 100 | G02 | `(-1)^n q^((2 n^2 +0 n)/2) (q;q^2)_n(-q^2;q^2)_n / (-q^6;q^6)_n` | root x=exp(pi i/3) in (q^2;q^2)_n^2 [parent 2.1.10] mirror image of G61 | FOUND | = G61(-q)  [LO (1.1) at z = e^(pi i/3), q -> -q] |
| 101 | G76 | `(-1)^n q^((2 n^2 +4 n)/2) (q;q^2)_n / (q;q^2)_{n+1}(-q^2;q^2)_n` | flip x=-1 in (q;q)_{2n+1} [parent 2.12.2(-q)] mirror image of G48 | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test at k = 4, 8; q -> -1: kappa = 0; mirror image (q -> -q) of G48 |
| 102 | G25 | `q^((4 n^2 +8 n)/2) (-q;q^2)_{n+1} / (q^4;q^4)_{n+1}(q;q^2)_{n+1}` | half half-shift [parent 2.6.5] | FOUND | = q^-2 (P - 1), P = MSZ (2.3.5) with q -> -q (a product) |
| 103 | G75 | `(-1)^n q^((2 n^2 +4 n)/2) (-q;q^2)_n / (-q;q^2)_{n+1}(q^2;q^2)_n` | flip x=-1 in (-q;q^2)_n [parent 2.12.2(-q)] mirror image of G47 | FOUND | = G47(-q) = (q;q^2)_inf * sum_k (-q)^k/(q;q^2)_(k+1): product times the same partial theta function |
| 104 | G77 | `(-1)^n q^((2 n^2 +0 n)/2) (q^3;q^6)_n / (-q^2;q^4)_n(-q^4;q^4)_n` | flip x=-1 in (q^2;q^2)_{2n} [parent 2.24.2(-q)] mirror image of G55 | NOT SEARCHED [TODO: RESULT] | FAILS the cusp test at k = 4, 6, 8; q -> -1: kappa = 0; mirror image (q -> -q) of G55 |
| 105 | G49 | `q^((4 n^2 +12 n)/2) (-q^4;q^4)_n / (q^4;q^4)_{n+1}(q^2;q^4)_{n+1}` | half half-shift [parent 2.12.2] | FOUND | = (1/2) q^-4 (P(q^2) - 1), P = MSZ (2.3.6), Lost Notebook II Entry 4.2.10, Slater 48 |
| 106 | G30 | `q^((8 n^2 +8 n)/2) 1 / (q^2;q^4)_{n+1}(-q^4;q^4)_n(-q^2;q^4)_{n+1}` | half half-shift [parent 2.7.3] | FOUND | = F2(q^4), seventh-order F2; this very series is Patkowski (4.6)  [P] |
| 107 | G33 | `q^((2 n^2 +4 n)/2) (-q^2;q^4)_{n+1} / (q^4;q^4)_{n+1}(q;q^2)_{n+1}` | half half-shift [parent 2.8.6] | FOUND | 1 + q U = sum q^(n^2) (-q^2;q^4)_n/((q;q^2)_n (q^4;q^4)_n) = f(-q^8,-q^8)/psi(-q) = MSZ (2.16.4)  [Sills 2007, (5.5)] |
| 108 | G59 | `q^((2 n^2 +4 n)/2) (-q;q^2)_{n+1} / (q^4;q^4)_{n+1}(q^2;q^4)_{n+1}` | half half-shift [parent 3.21.2] | FOUND | = q^-1 (P - 1), P = sum q^(n^2)/((q;q^2)_n (q^4;q^4)_n), an infinite product in the library  [CITATION NEEDED: its number in MSZ] |
| 109 | G60 | `q^((2 n^2 +8 n)/2) (-q;q^2)_{n+1} / (q^4;q^4)_{n+1}(q^2;q^4)_{n+1}` | half half-shift [parent 3.21.3] | FOUND | = q^-3 (P - 1), P = sum q^(n^2+2n)/((q;q^2)_n (q^4;q^4)_n), an infinite product in the library  [CITATION NEEDED: its number in MSZ] |
| 110 | G29 | `q^((8 n^2 +16 n)/2) 1 / (q^2;q^4)_{n+1}(-q^4;q^4)_n(-q^2;q^4)_{n+1}` | half half-shift [parent 2.7.2] | FOUND | = F1(q^4), seventh-order F1 (library normalisation)  [HM sect. 4] |
| 111 | G26 | `q^((4 n^2 +8 n)/2) (-q^2;q^4)_{n+1} / (q^4;q^4)_{n+1}(q^2;q^4)_{n+1}` | half half-shift [parent 2.6.12] | FOUND | = q^-2 (P - 1), P = sum q^(2n^2) (-q^2;q^4)_n/((q^2;q^4)_n (q^4;q^4)_n), an infinite product in the library  [CITATION NEEDED: its number in MSZ] |
| 112 | G73 | `q^((8 n^2 +16 n)/2) 1 / (q^2;q^4)_{n+1}(q^4;q^4)_{n+1}(-q^2;q^4)_{n+1}` | half half-shift [parent 2.7.1(-q)] | FOUND | = q^-4 (P(q^4) - 1), P = sum q^(n^2)/((q;q)_n (q;q^2)_n) = MSZ (2.14.3), Slater 61 |
| 113 | G27 | `q^((8 n^2 +16 n)/2) 1 / (q^2;q^4)_{n+1}(-q^4;q^4)_{n+1}(-q^2;q^4)_{n+1}` | half half-shift [parent 2.7.1] | FOUND | = q^-4 (F0(q^4) - 1), seventh-order F0  [HM sect. 4] |
| 114 | G31 | `q^((1 n^2 +3 n)/2) (-q;q)_n(q;q^2)_n / (q;q^2)_{n+1}(q^2;q^2)_n` | flip x=-1 in (-q;q^2)_n [parent 2.8.5] | FOUND | = (-q;q)_inf * sum_k q^k/(-q;q)_(2k+1); inner sum has coefficients 0, +-1 only (partial theta type)  [LN-II ch. 6; entry number CITATION NEEDED] |
| 115 | G34 | `q^((1 n^2 +1 n)/2) (-q;q)_n(q;q^2)_n / (q;q^2)_{n+1}(q^2;q^2)_n` | flip x=-1 in (-q;q^2)_n [parent 2.8.7] | FOUND | = (-q;q)_inf * sum_k q^k/(-q;q)_(2k); inner sum has coefficients 0, +-1 only (partial theta type)  [LN-II ch. 6; entry number CITATION NEEDED] |
| 116 | G81 | `q^((8 n^2 +8 n)/2) (-q^12;q^12)_n / (q^8;q^8)_n(q^4;q^8)_{n+1}(-q^4;q^4)_n` | half half-shift [parent 2.36.6(-q)] | FOUND | U(q) = W(q^4), W = sum q^(n(n+1)) (-q^3;q^3)_n/((-q;q)_n (q;q)_(2n+1)) = MSZ (2.18.6)  [McLaughlin-Sills 2008, (1.5)] |
