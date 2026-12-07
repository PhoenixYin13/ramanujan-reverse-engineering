# The 13 extra 1/π series of the H2 sweep: exact list, values, literature check

Date: 2026-12-07. Repository state checked: commit `8a7a728`.
All computations are exact rational / integer arithmetic, pure Python standard library. mpmath and sympy were not used.

## 0. Bottom line

- **All 13 are FOUND. None is new.** Each one is a row of the standard tables of rational Ramanujan-type series
  (J. Guillera, *Bilateral Ramanujan-like series for 1/π^k and their congruences*, arXiv:1908.05123, Tables 1–2).
- **Task 3 was not triggered** (it applies only if at least one series is NOT FOUND). No proof was attempted and none is claimed.
- What the sweep did: it regenerated **29 of the 36** known convergent rational series of this type — the 16 rational series of
  Ramanujan's 1914 paper and 13 that were found by later authors. The 7 it did not produce lie outside its grid (§4).

## 1. Task 1 — the exact list

Source: `logs/ramanujan_hypotheses_log.txt`, section `H2(d) blind sweep for 1/pi series`, lines 108–141. The section prints
29 series; 16 carry the mark `<-- Ramanujan (nn)`; the 13 unmarked rows are the extras. **The log lists all 13 in full**
(signature `r`, nome `q`, `X`, `A`, `B`, `C`), together with the error against `C/π` at its 70-digit working precision.
It does **not** print decimal values; the values below were computed now by `ramanujan_pi_extras_check.py`.

Series form (from `ramanujan_hypotheses.py`, table `RATIO`):

    Σ_{k≥0} s_k (A + B·k) X^k = C/π,     s_k = (1/2)_k (1/r)_k (1−1/r)_k / k!³
    r=2: s_k = C(2k,k)³/64^k      r=3: s_k = (2k)!(3k)!/(k!⁵·108^k)
    r=4: s_k = (4k)!/(k!⁴·256^k)  r=6: s_k = (6k)!/((3k)!·k!³·1728^k)

| # | r | q | X | A + Bk | C |
|---|---|---|---|---|---|
| E1 | 2 | `−e^{−π√4}` | −1/8 | 1 + 6k | 2√2 |
| E2 | 3 | `+e^{−π√(8/3)}` | 1/2 | 1 + 6k | 3√3 |
| E3 | 3 | `−e^{−π√3}` | −9/16 | 1 + 5k | (4/3)√3 |
| E4 | 4 | `+e^{−π√4}` | 32/81 | 1 + 7k | 9/2 |
| E5 | 4 | `−e^{−π√7}` | −256/3969 | 8 + 65k | 9√7 |
| E6 | 6 | `+e^{−π√8}` | 27/125 | 3 + 28k | 5√5 |
| E7 | 6 | `+e^{−π√16}` | 8/1331 | 5 + 63k | (11/4)√33 |
| E8 | 6 | `−e^{−π√7}` | −64/125 | 8 + 63k | 5√15 |
| E9 | 6 | `−e^{−π√11}` | −27/512 | 15 + 154k | 32√2 |
| E10 | 6 | `−e^{−π√19}` | −1/512 | 25 + 342k | 32√6 |
| E11 | 6 | `−e^{−π√27}` | −9/64000 | 31 + 506k | (160/9)√30 |
| E12 | 6 | `−e^{−π√43}` | −1/512000 | 263 + 5418k | (640/3)√15 |
| E13 | 6 | `−e^{−π√67}` | −1/85184000 | 10177 + 261702k | 1760√330 |

Numerical values of the series (60 digits, truncated; each agrees with `C/π` to more than 110 digits, with a rigorous
tail bound; `ramanujan_pi_extras_check_log.txt`):

    E1   0.900316316157106069555199191006740582664574149955220625571437
    E2   1.653986686265376148533979494938908324192159441099921958398098
    E3   0.735105193895722732681768664417292588529848640488854203732488
    E4   1.432394487827058021919953870352629258310136811664108038729006
    E5   7.579519188260263017135587651330255598486567777330892925321018
    E6   3.558812717085885292383813382019015325177775119249581976964984
    E7   5.028515476036731865669395755014884173104947845887501387743710
    E8   6.164044440614998055649690943434775450011635407504741823188627
    E9   14.405061058513697112883187056107849322633186399283530009142999
    E10  24.950297639477635452987777608744216350190942929062183267487516
    E11  30.994756433735851848143837959022514700332036951310117293548938
    E12  262.999229466239917041053480253217085867163110720202317789381431
    E13  10176.999778356429180811273108379715791074518770992559907147605047

## 2. Task 2 — literature check, one by one

A row `(s, z_0, a_0, a_1, v_0, χ_0)` of Guillera's Tables 1–2 stands for
`Σ (1/2)_n (s)_n (1−s)_n / n!³ · (a_0 + a_1·n) z_0^n = v_0·√(−χ_0)/π`. The script checks, for every row, that it is the same
identity as the log's (same `z_0`; `(a_0, a_1) = m·(A, B)` and `v_0·√(−χ_0) = m·C` for one rational `m`) and that the row as
printed sums to `v_0·√(−χ_0)/π` to 110 digits.

| # | verdict | Guillera, arXiv:1908.05123, Tables 1–2 | m | further sources read |
|---|---|---|---|---|
| E1 | **FOUND** | row #2: `z_0 = −1/2³`, `a = (1, 6)`, `v_0 = 1`, `χ_0 = −8` | 1 | Aycock list |
| E2 | **FOUND** | row #28: `z_0 = 1/2`, `a = (1, 6)`, `v_0 = 3`, `χ_0 = −3` | 1 | Aycock list |
| E3 | **FOUND** | row #22: `z_0 = −9/16`, `a = (3, 15)`, `v_0 = 4`, `χ_0 = −3` | 3 | survey p. 578, credited to Chan–Liaw–Tan [p. 95]; Aycock list |
| E4 | **FOUND** | row #14: `z_0 = 32/81`, `a = (4, 28)`, `v_0 = 9`, `χ_0 = −4` | 4 | survey p. 579, credited to Berndt–Chan–Liaw [p. 145]; Aycock list |
| E5 | **FOUND** | row #9: `z_0 = −16²/63²`, `a = (8, 65)`, `v_0 = 9`, `χ_0 = −7` | 1 | Aycock list |
| E6 | **FOUND** | row #41: `z_0 = (3/5)³`, `a = (6, 56)`, `v_0 = 5`, `χ_0 = −20` | 2 | Aycock list |
| E7 | **FOUND** | row #43: `z_0 = (2/11)³`, `a = (40, 504)`, `v_0 = 11`, `χ_0 = −132` | 8 | Aycock list (linear factor garbled in the extraction) |
| E8 | **FOUND** | row #34: `z_0 = −(4/5)³`, `a = (8, 63)`, `v_0 = 5`, `χ_0 = −15` | 1 | Aycock list |
| E9 | **FOUND** | row #35: `z_0 = −(3/8)³`, `a = (15, 154)`, `v_0 = 16`, `χ_0 = −8` | 1 | Aycock list |
| E10 | **FOUND** | row #36: `z_0 = −1/8³`, `a = (25, 342)`, `v_0 = 16`, `χ_0 = −24` | 1 | Aycock list (sign of `z` lost in the extraction) |
| E11 | **FOUND** | row #37: `z_0 = −9/40³`, `a = (279, 4554)`, `v_0 = 80`, `χ_0 = −120` | 9 | Aycock list |
| E12 | **FOUND** | row #38: `z_0 = −1/80³`, `a = (789, 16254)`, `v_0 = 640`, `χ_0 = −15` | 3 | Aycock list |
| E13 | **FOUND** | row #39: `z_0 = −1/440³`, `a = (10177, 261702)`, `v_0 = 880`, `χ_0 = −1320` | 1 | Aycock list |

How the rows were read: through a page-fetch tool that returns machine-extracted text. I gave the tool only `s` and `z_0` and
asked for the row number and `a_0, a_1, v_0, χ_0`; all 13 answers match the independently generated `(A, B, C)` of the log
exactly (up to the factor `m`), which is the check that the transcription is right.

**Ramanujan (1914).** The paper's series are eqs. (28)–(44). Read in an online transcription: no series has base −1/8; the
(1/3, 2/3) family has only the bases 2/27 and 4/125; the (1/4, 3/4) series have steps 20, 28, 260, 644, 21460, 8, 10, 40, 280,
26390 (no 7, no 65); the (1/6, 5/6) family has only 4/125 and (4/85)³. So none of the 13 is in the 1914 paper, as the log says.

**Searches run** (web search, exact strings):

1. `Chan Cooper "Rational analogues of Ramanujan's series for 1/π" table of 36 rational series hypergeometric 1/2 1/6 5/6 "261702" "10177"`
2. `Guillera "Tables of Ramanujan series with rational values of z"`
3. `Borwein class number one series 1/pi "154n+15" OR "154 n + 15" "342n+25" OR "342 n + 25" "506n+31" OR "506 n + 31" "5418n+263" OR "5418 n + 263" "261702"`
4. `Chan Liaw Tan "Ramanujan's class invariant" "new class of series for 1/π" cubic "(5k+1)" "9/16" "(6k+1)" "3\sqrt{3}"`
5. `Ramanujan "Modular equations and approximations to π" 1914 Quarterly Journal full text series (28) (44) "1103" "26390" "21460" pdf`

**Not read — [CITATION NEEDED].** Who first published E1, E2 and E5–E13: I did not read Borwein–Borwein (*Pi and the AGM*, 1987;
*More Ramanujan-type series for 1/π*, 1988), the Chudnovskys (1988), Chan–Liaw–Tan (2001) or Berndt–Chan–Liaw (2001) themselves,
nor Guillera's home-page tables. The attributions for E3 and E4 are the survey's, not checked against the originals. Chan–Cooper
(2012) has tables of the rational series for levels 1–4 (Tables 3–6) and conjectures them complete, but the extraction of its
rows was too garbled to confirm individual entries. None of this affects the verdict FOUND: that rests on the table rows above.

## 3. Task 3 — not triggered

Task 3 applies only if at least one series is NOT FOUND. All 13 are FOUND, so no proof was attempted.
For the record: 110-digit agreement is not a proof, and this report does not claim to have proved any of the 13.
Proofs exist in the literature; the abstract of arXiv:2101.12592 states that the paper gives a unified proof for all existing
rational hypergeometric Ramanujan identities for 1/π (abstract read, proof not checked by me).

## 4. What this means for the project

- The standard list has 44 rational series of this type, 8 of them divergent (Guillera, arXiv:1908.05123), i.e. 36 convergent
  ones; arXiv:2101.12592 also counts exactly 36. The sweep produced 29 of them: 16 of Ramanujan's and these 13.
- The 7 it did not produce, as far as I can identify them from Aycock's reproduction of Guillera's list: `z = −1` in the
  classical base (the sweep discards `|X| ≥ 1`); the cubic alternating series with `z = −1/16, −1/80, −1/2¹⁰, −1/3024, −1/500²`
  (their `N` is not on the sweep's grid); and the Chudnovsky series `z = −1/53360³` (`N = 163 > 100`).
- Suggested wording for `README.md` line 20 and `docs/REPORT.md` line 52: "H2 regenerates 29 of the 36 known convergent rational
  Ramanujan-type series, including all 16 rational series of the 1914 paper; the other 13 are known series due to later authors."
  `README.md` line 81 (literature check for R1–R24 and the 13 extra series) can be ticked: both checks are done, both negative.

## 5. Passed, failed, open

- **Passed:** the log lists all 13 in full; all 13 (and the 16 controls) sum to `C/π` to 110 digits; all 13 identified with a
  published table row.
- **Failed:** nothing new was found. The question "is any of the 13 new?" has the answer no.
- **Open:** first-publication attributions for E1, E2, E5–E13 ([CITATION NEEDED] above); row-level confirmation in Chan–Cooper.

## 6. Files and how to run

    python3 ramanujan_pi_extras_check.py ../logs/ramanujan_hypotheses_log.txt     # under one second

`ramanujan_pi_extras_check.py` needs no other file of the project; `ramanujan_pi_extras_check_log.txt` is its output.

## 7. Sources read in this round

- J. Guillera, *Bilateral Ramanujan-like series for 1/π^k and their congruences*, arXiv:1908.05123 (Tables 1–2, eq. (2)).
- A. Aycock, *On proving some of Ramanujan's formulas for 1/π with an elementary method*, arXiv:1309.1140
  (section "List of Ramanujan series for rational values of z", after Guillera's home-page tables).
- S. Ramanujan, *Modular equations and approximations to π*, Quart. J. Math. 45 (1914) 350–372, eqs. (28)–(44),
  in the transcription at ramanujan.sirinudi.org.
- N. D. Baruah, B. C. Berndt, H. H. Chan, *Ramanujan's series for 1/π: a survey*, Amer. Math. Monthly 116 (2009) 567–587 (pp. 578–579).
- H. H. Chan, S. Cooper, *Rational analogues of Ramanujan's series for 1/π*, Math. Proc. Cambridge Philos. Soc. (2012),
  doi:10.1017/S0305004112000254 (Tables 3–6 and the completeness conjecture; rows not confirmed).
- *Rational hypergeometric Ramanujan identities for 1/π^c: survey and generalizations*, arXiv:2101.12592 (abstract and
  introduction as shown in the search result; author names not shown there).
- J. Guillera, *A method for proving Ramanujan series for 1/π*, arXiv:1807.07394 (Tables 1–4, partly legible).
