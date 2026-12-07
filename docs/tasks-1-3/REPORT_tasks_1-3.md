# Tasks 1–3: R1 literature check, R1 proof, bivariate generator

Date: 2026-12-07. Repository state checked: commit `8a7a728` (no later commit on `origin/main` at the time of writing).
All computations are exact (integers and rationals), pure Python standard library. mpmath and sympy were not used.

## 0. Bottom line

- **No new theorem was produced and none is claimed.** The stated goal of this round was not met.
- **R1 is not new.** It is Slater (39) plus `q` times Slater (38), by a termwise identity. Its right-hand side is a degenerate
  Appell–Lerch sum (two theta functions); the series is a sum of two theta quotients, not a mock theta function.
  The proof is elementary and complete. No Bailey pair is needed and none was invented.
- **All 24 residuals R1–R24 are now accounted for**: each is a known identity or a one- or two-step consequence of classical
  theorems. The description "16 genuinely indefinite / Appell–Lerch type" in `docs/REPORT.md` was wrong and is corrected in §3.
- **Task 3: FAIL** against the unmoved pass mark. 15 of 17 targets (≥ 12: met), 133 candidates (≤ 25: not met).
- **On the record:** H3′ failed its pre-registered pre-1920 test (6 of 17 targets, 61 candidates). It was not re-run as a main
  generator here.

## 1. Task 1 — literature check for R1

Statement, as printed in `logs/verification_hecke_probe_2026-12-06.txt` line 122 (and `logs/ramanujan_hecke_probe_log.txt`
lines 366–368):

    R1  [class M] sum q^(2n^2) 1 / (q^2;q^2)_n(q;q^2)_{n+1}   x (q^2)^1   = (1/2) * 2 sum_{n in Z} q^((8 n^2 +2 n)/2) / (1 - q^(2n+1))

that is

    (q²;q²)_∞ · Σ_{n≥0} q^{2n²}/(q;q)_{2n+1}  =  Σ_{n∈ℤ} q^{4n²+n}/(1 − q^{2n+1}).

**Verdict.**

- *Verbatim:* **NOT FOUND** in what I could read directly (one paper in full, the survey in part; see below).
- *By reduction:* **FOUND.** R1 is the sum of two entries of Slater's list:
  - `f(q³,q⁵)/f(−q²) = Σ q^{2n²}/(q;q)_{2n}` — eq. (2.8.10) of the survey of Mc Laughlin, Sills and Zimmer, attributed there
    to Jackson (1928, p. 170, 5th equation) and Slater (39);
  - `f(q,q⁷)/f(−q²) = Σ q^{2n(n+1)}/(q;q)_{2n+1}` — eq. (2.8.9) of the same survey, Slater (38).

  Termwise, `1/(q;q)_{2n+1} = 1/(q;q)_{2n} + q^{2n+1}/(q;q)_{2n+1}`, so the series of R1 is (39) + `q`·(38). See §2.
- *Equivalent forms asked for:* `q → −q` gives R2, which reduces the same way; `q → q²` is a relabelling; an Appell–Lerch
  reparametrisation has nothing to find, because the bilateral sum on the right collapses to `f(q³,q⁵) + q·f(q,q⁷)` (§2, step 3).

**Searches run** (web search, exact strings):

1. `"q^{2n^2}" "(q;q)_{2n+1}" sum identity Slater Appell-Lerch OR "mock theta" OR "theta"`
2. `Lovejoy Osburn mock theta double sums Bailey pairs "(q)_{2n+1}" "q^{2n^2}" identity`
3. `Cui Gu new mock theta functions Eulerian forms "(q;q)_{2n+1}" "q^{2n^2}" Appell-Lerch sums partial fraction`
4. `Borwein Garvan q-series identity sum q^{2n^2}/(q;q)_{2n+1} even odd dissection Euler identity Slater 38 39`

**Read directly** (through a page-fetch tool that returns machine-extracted text, not the typeset pages):

- J. Mc Laughlin, A. V. Sills, P. Zimmer, *Rogers–Ramanujan–Slater type identities*, arXiv:1901.00946 — **in part**: three
  windows of the text, plus a targeted extraction of (2.8.9), (2.8.10), (2.3.3), (2.3.4) and of the bibliography entries for
  Slater and Jackson. In the part read there is no entry `Σ q^{2n²}/(q;q)_{2n+1}`. The rest of the survey: [CITATION NEEDED].
- A. Dhar, A. Goswami, R. Li, *Separable integer partition classes and Slater's list – II*, arXiv:2606.27702v2 — the whole PDF,
  by the same tool: it has `q^{2n²+n}` and `q^{2n²+3n}` over `(q;q)_{2n+1}` ((4.13), (4.14)) and (4.22); it does not contain
  `Σ q^{2n²}/(q;q)_{2n+1}`.

**Not read — [CITATION NEEDED]:** Lovejoy–Osburn (2013, 2017), Cui–Gu and co-authors, Borwein–Borwein–Garvan,
Gordon–McIntosh (2000), and Slater's 1952 paper itself (L. J. Slater, *Further identities of the Rogers–Ramanujan type*,
Proc. London Math. Soc. 54 (1952) 147–167; the numbers (38), (39) are taken from the survey). For these only search-result
snippets were inspected. What would settle it: the full texts. This gap does not affect the conclusion, because the reduction
to (38) + (39) already shows R1 is not new.

## 2. Task 2 — proof of R1

Numerical check first: R1 holds exactly to `q^1500` (`ramanujan_r1_and_residuals_log.txt`, PART A). Then the proof,
with `(q)_m = (q;q)_m`.

**Step 1 (termwise).** `1/(q)_{2n+1} = 1/(q)_{2n} + q^{2n+1}/(q)_{2n+1}`, hence

    Σ q^{2n²}/(q)_{2n+1} = Σ q^{2n²}/(q)_{2n} + q · Σ q^{2n²+2n}/(q)_{2n+1}.

**Step 2 (Slater (39) and (38)).**

    (q²;q²)_∞ Σ q^{2n²}/(q)_{2n}      = f(q³,q⁵) = Σ_k q^{4k²−k},
    (q²;q²)_∞ Σ q^{2n²+2n}/(q)_{2n+1} = f(q,q⁷)  = Σ_k q^{4k²−3k}.

These two are the even and the odd part (in `m`) of Euler's identity `Σ_m z^m q^{m(m−1)/2}/(q)_m = (−z;q)_∞` at `z = q^{1/2}`,
followed by the Jacobi triple product. So nothing beyond Euler and Jacobi is used.

**Step 3 (antisymmetry).** The summand of `Σ_{n∈ℤ} q^{4n²+5n+2}/(1 − q^{2n+1})` changes sign under `n → −n−1`, so that sum is 0.
Since `q^{4n²+n}/(1 − q^{2n+1}) = q^{4n²+n}(1 + q^{2n+1}) + q^{4n²+5n+2}/(1 − q^{2n+1})`,

    Σ_{n∈ℤ} q^{4n²+n}/(1 − q^{2n+1}) = Σ_n q^{4n²+n} + q Σ_n q^{4n²+3n} = f(q³,q⁵) + q·f(q,q⁷).

Steps 1–3 give R1. ∎

**Closed form.** `Σ q^{2n²}/(q)_{2n+1} = ½[(1 + q^{1/2})(−q^{1/2};q)_∞ + (1 − q^{1/2})(q^{1/2};q)_∞]`: the odd part of Euler's
identity at `z = q^{−1/2}`.

**What this means.** The series of R1 is a sum of two theta quotients. It is not a mock theta function, and R1 is the two
Slater products in disguise. Bailey pairs: not needed, none invented. Steps 1 and 3 are proved above; step 2 is cited;
all three, the conclusion and the closed form are machine-checked to `q^1500`. No `[TODO: PROOF]` remains for R1.

## 3. The residual list R1–R24: every entry is accounted for

`ramanujan_r1_and_residuals.py`, PART C: a residual counts as reduced if `U = c·q^s·K + c′·q^{s′}·K′ + const` holds exactly to
`q^600` with `K`, `K′` from a pool of 224 known objects (periodic products of the grammar, the labelled functions and
eta-quotient multiples of the probe log, the transcribed survey identities). PART D settles the rest; all 29 of its checks
are exact to `q^600`.

| residual | status | what it is |
|---|---|---|
| R1, R2 | known | Slater (39) + `q`·Slater (38); R2 is R1 with `q → −q` |
| R3 | known | Slater (33) [Rogers 1894] − `q`·Slater (31) [Rogers 1917] |
| R4, R5 | known | `½[(−q;q)_∞ + (q;q)_∞]`, which is eq. (4.22) of Dhar–Goswami–Li; R5 is R4 with `q → −q` |
| R6, R7 | known | R6 = `(1 + q)·(−q;q)_∞`; R7 is R6 with `q → −q` |
| R8 | known | Slater (19) [Rogers 1894] − `q`·Slater (15) [Rogers 1917] |
| R9 | known | Lost Notebook II, Entry 4.2.7 [Slater (25)] + `q`·Entry 4.2.11 |
| R10, R11 | known | Entry 5.3.2 [Slater (29)] + `q`·Entry 3.4.4 [Slater (50)]; R11 is R10 with `q → −q` |
| R12, R13 | known | 2·Slater (8) − (product × `φ(−q)`); the second piece is eq. (4.23) of Dhar–Goswami–Li; R13 is R12 with `q → −q` |
| R15 | known | Entry 5.3.6 [Slater (4)] + `q`·(product × `ν(−q)`), by Heine (III.1) and `ν(−q) = Σ q^k (−q;q²)_k` |
| R14 | known | `Σ q^{n²}(−q;q)_n²/(q;q)_{2n}`: Andrews 2012, eq. (1.11), as quoted by Mortenson–Sahu, arXiv:2208.00796, (2.12), (2.15); a mixed mock modular form by their (2.18) |
| R16 | known | termwise, `R14 = f(q,q²)/f(−q) − q·R16`; the product is survey eq. (2.3.4) |
| R23, R17 | classical | `(q;q)_∞ Σ q^{n²+n}/(q;q)_n² = Σ_{n≥0} (−1)^n q^{n(n+1)/2}` (Heine); `R17 = R23(q²)` |
| R18, R24 | classical | `(q;q)_∞ Σ q^{n(n+1)/2}(−q;q)_n/(q;q)_n² = (−q;q)_∞ · (1 − Σ_{m≥1} q^{m(3m−1)/2}(1 − q^m))` (q-Gauss, Heine, Rogers–Fine); `R24 = R18(q²)` |
| R21, R22, R19, R20 | classical | `(q²;q²)_∞ Σ q^{n²+2n}(−q;q²)_n/(q²;q²)_n² = (−q;q²)_∞ Σ_{n≥0} q^{3n²+2n}(1 − q^{2n+1})` (Heine, Rogers–Fine); `R22 = R21(−q)`; `R19 = (−q;q²)_∞/(q²;q²)_∞ + q·R21`; `R20 = R19(−q)` |

Residuals with no reduction or proof path: **0 of 24**.

**Correction to the earlier report.** `docs/REPORT.md` (lines 90, 96, 106) and `README.md` (line 35) describe R1–R16 as
indefinite-type candidates and call R1 the cleanest of them. That was an artefact of the label test, which compared each series
with one labelled function at a time. A symbol with index `n+1` splits a series into two series of the same grammar,
`(x;q²)_{n+1} = (x;q²)_n·(1 − x q^{2n})`, and each half is already a labelled object. In addition the label library lacked
Andrews 2012 (1.11) and the Heine-type false theta identities. The residual list contains no candidate for a new identity.

**How R17–R24 follow.** Heine's transformation (Gasper–Rahman (III.2)) with `a → ∞`, `c` equal to the base (`q`, or `q²` in
base `q²`) and `z` chosen so that `bz/c` is the base turns `Σ (b)_n(−1)^n q^{n(n−1)/2} z^n/((q)_n(c)_n)` into
`(c/b)_∞/(c)_∞ · Σ (b)_n (c/b)^n`; the Rogers–Fine identity (Fine (14.1)) turns the last sum into a false theta series.
The three instances used are checked line by line in PART D. These theorems are cited, not re-proved.

**By-product: a folding lemma (proved; novelty not claimed).** With

    f_{a,b,c}(x,y;q) = (Σ_{r,s≥0} − Σ_{r,s<0}) (−1)^{r+s} x^r y^s q^{a·C(r,2) + b·rs + c·C(s,2)} :

> If `a ≡ b (mod 2)`, `m = (a+b)/2` and `d = (b−a)/2`, then `f_{a,b,a}(q^d·y, y; q) = f_{m,m,a}(q^d·y, y; q)` as formal series in `y`.

*Proof.* Collect the terms with `r + s = u`. Both sides carry `(−1)^u y^u q^{a·C(u,2)}` and the same sign. What remains is
`q^{d·r(2u−2r+1)}` on the left and `q^{d·r(2u−r+1)/2}` on the right, with `r` running over `0..u` (`u ≥ 0`) or `u+1..−1` (`u ≤ −2`).
The map `r ↦ 2r` if `2r` lies in that range, `r ↦ 2u+1−2r` otherwise, is a bijection of the range onto itself and carries the
left exponent to the right one. ∎

It explains why the probe printed `(q;q)_∞·R14` as `f_{3,5,3}(−q³,−q²;q)` while Mortenson–Sahu write `f_{4,4,3}(−q³,−q²;q)`:
the two are equal (`a = 3`, `b = 5`, `y = −q²`). I did not search the literature for this lemma; it is a two-line reindexing
and may well be folklore.

**Numerical only, not proved here:** `(q;q)_∞·R16 = ½·f_{3,2,1}(−q⁴, q²; q)` (the probe's form). It is not needed for the
status of R16.

## 4. Task 3 — bivariate generator

Design (fixed in the header of `ramanujan_bivariate_generator.py` before the run; run once; nothing tuned afterwards):

- **parents:** the 52 validated sum = product identities attributed to Euler, Rogers (1894, 1917) or Ramanujan's lost notebook,
  transcribed from the survey, plus 26 images under `q → −q`: 78 parents;
- **family:** a parameter `x` inserted into one symbol as written, `(q^c;q^d)_m → (x q^c;q^d)_m`; a squared symbol becomes the
  symmetric pair `(x q^c;q^d)_m (q^c/x;q^d)_m`;
- **specialisations** (exactly one per candidate): sign-flip `x = −1`; remove-denominator `x = 0`; roots of unity
  `x = i, e^{2πi/3}, e^{πi/3}` on squared symbols; half-shift `n → n + ½` followed by `q → q²`;
- **triage:** the frozen stage-1 rule (class M); **targets:** the 17 functions of the letter;
- **pass mark (unchanged):** ≥ 12 targets and ≤ 25 candidates.

| run | parents | neighbours | candidates | targets | verdict |
|---|---|---|---|---|---|
| main | 78 | 302 | **133** | **15 of 17** | **FAIL** (targets met, candidates not met) |
| secondary, declared before the run: Euler + Rogers parents only | 39 | 144 | 66 | 13 of 17 | FAIL |

Of the 11 functions H3′ missed, 9 are now generated (first route found):

| category | functions |
|---|---|
| sign-flip | φ, ψ (3rd order) |
| roots of unity | χ (3rd order), `x = e^{πi/3}` in `Σ q^{n²}/(q;q)_n²` |
| remove-denominator | φ₀, ψ₀, φ₁, ψ₁ (5th order) |
| half-shift | F₀, F₁ (5th order) |
| still missed | χ₀, χ₁ (5th order) |

χ₀ and χ₁ have a linear exponent `q^n` and are two-term combinations of generated functions: `χ₀(q) = 2F₀(q) − φ₀(−q)` and
`χ₁(q) = 2F₁(q) + φ₁(−q)/q` (both checked exactly to `q^400`). A single specialisation cannot produce them.

Candidates by operation (a candidate reachable in two ways counted twice): flip 48, remove 49, half 34, root 7.
No operation other than "root" stays under the ceiling on its own, so no subset chosen after the fact would pass either.

**Post-hoc description, information only** (`ramanujan_candidate_composition.py`; it rebuilds the candidate set, checks that the
counts agree with the generator log, and does not re-judge the test): of the 133 candidates, 52 carry a label in the library —
24 series are 15 of the letter's functions, 28 series are 20 other named mock theta functions (9 documented in the lost notebook,
2 in Watson 1936, 9 later). 81 carry no label. No label does not mean new: the first unlabelled candidate,
`Σ q^{n²}(q;q)_n/(q³;q³)_n`, is the sixth-order function γ(q), which the library lacks.

**Caveats.**

1. The recall figure is not an out-of-sample result. The four operations come from the literature that already describes how
   the 17 functions arise, and from the task statement. The candidate count is the informative number, and it misses the
   ceiling by a factor of five.
2. "Pre-1920" is generous for the lost-notebook parents; the secondary run without them fails as well.
3. Class M is a coarse triage, not a test of mock modularity.

## 5. Record: H3′

H3′ (sign-flip neighbours as the generator) failed the pre-registered pre-1920 test: 6 of 17 targets with 61 candidates against
≥ 12 and ≤ 25 (`ramanujan_h3prime_pre1920.py` and its log, supplied again because the repository does not contain them).
At commit `8a7a728` the repository still calls H3′ "the headline result" (`README.md` line 18), lists "H3′ 50%" (line 49),
and has the pre-1920 re-run and the R1–R24 literature check as unchecked next steps (lines 81, 83). Those lines, and
`docs/REPORT.md` lines 90, 96, 106, should be updated to the results above.

## 6. Passed, failed, open

**Passed**

- R1: exact to `q^1500`; elementary proof complete; identified with Slater (38) + (39).
- R1–R24: 13 two-term reductions (PART C) and 29 exact checks (PART D); 0 of 24 left without a reduction or a proof path.
- Folding lemma: proved, and tested for 14 pairs `(a,b)` to `q^300`.
- Task 3 recall bar: 15 of 17.

**Failed**

- The goal of this round, a new theorem.
- Task 3 pass mark: 133 candidates against a ceiling of 25 (secondary run: 66).
- H3′, on the record: 6 of 17 with 61 candidates.

**Open**

- Full-text checks not done — [CITATION NEEDED]: Lovejoy–Osburn, Cui–Gu, Borwein et al., Gordon–McIntosh, Slater 1952, and the
  unread part of the survey; Andrews 2012 (1.11) is cited through Mortenson–Sahu, not read directly; the Lost Notebook entry
  numbers and Slater numbers in §3 are as transcribed from the survey in an earlier round and were not re-read.
- The 81 unlabelled class-M candidates of the generator and the 46 unmatched class-M series of grammar A — [TODO: RESULT]:
  run the two-term reduction of PART C and a larger label library over them before calling any of them a candidate.
- The 13 extra 1/π series: literature check not done — [TODO: RESULT].
- χ₀ and χ₁ are not generated by a single specialisation.
- Whether a single-sum grammar of this complexity can yield a new identity at all. This round is evidence against:
  24 of 24 residuals turned out to be known or classical. Computer searches of this kind on the product side are prior art
  as well (Bowman, Mc Laughlin and Sills), and the identities they turned up were provable by known methods.

## 7. Files and how to run

Put the four scripts next to `ramanujan_hypotheses.py` and `ramanujan_hecke_probe.py` (i.e. in `src/`).

    python3 ramanujan_r1_and_residuals.py ../logs/verification_hecke_probe_2026-12-06.txt    # about 95 s
    python3 ramanujan_bivariate_generator.py                                                  # about 10 s
    python3 ramanujan_candidate_composition.py                                                # about 3 s
    python3 ramanujan_h3prime_pre1920.py                                                      # the failed H3′ test

The first script must be given the verification log: `logs/ramanujan_hecke_probe_log.txt` in the repository is a PDF extraction
with wrapped lines and cannot be parsed.

| file | content |
|---|---|
| `ramanujan_r1_and_residuals.py`, `ramanujan_r1_and_residuals_log.txt` | Tasks 1–2 and the status of R1–R24 |
| `ramanujan_bivariate_generator.py`, `ramanujan_bivariate_generator_log.txt` | Task 3 |
| `ramanujan_candidate_composition.py`, `ramanujan_candidate_composition_log.txt` | post-hoc description of the Task 3 candidates |
| `ramanujan_h3prime_pre1920.py`, `ramanujan_h3prime_pre1920_log.txt` | the failed H3′ test; also imported by the three scripts above |

## 8. Sources used in this round

- J. Mc Laughlin, A. V. Sills, P. Zimmer, *Rogers–Ramanujan–Slater type identities*, arXiv:1901.00946 (eqs. (2.3.3), (2.3.4),
  (2.8.9), (2.8.10)). The fetch tool returned (2.3.3) with `(−1)^n` in the numerator; the reading `(−1;q)_n` used in the
  scripts is the one that gives the stated product.
- A. Dhar, A. Goswami, R. Li, *Separable integer partition classes and Slater's list – II*, arXiv:2606.27702v2
  (eqs. (4.13), (4.14), (4.22)–(4.24)).
- E. T. Mortenson, A. Sahu, *Expressing q-series in terms of building blocks of Hecke-type double-sums*, arXiv:2208.00796,
  DOI 10.1142/S1793042123500707 (Proposition 2.6, eqs. (2.12), (2.15), (2.18); their reference [1] is G. E. Andrews,
  *q-orthogonal polynomials, Rogers–Ramanujan identities, and mock theta functions*, Proc. Steklov Inst. Math. 276 (2012) 21–32).
- Heine's transformations: Gasper–Rahman, *Basic Hypergeometric Series*, (III.1)–(III.3), as quoted in arXiv:math/0501528
  and arXiv:1708.01957.
- Rogers–Fine identity: N. J. Fine, *Basic Hypergeometric Series and Applications*, eq. (14.1), as quoted in arXiv:1309.6669
  and arXiv:1812.01424.
- Second representation of ν: arXiv:1709.03213, Theorem 2, eq. (9).
- γ(q) of order 6: as quoted in arXiv:2007.03664 and in arXiv:1208.1421, eq. (4.29).
- Prior computer searches on the product side: D. Bowman, J. Mc Laughlin, A. V. Sills, *Some more identities of the
  Rogers–Ramanujan type*, arXiv:math/0607202 (Ramanujan J. 18 (2009) 307–325).
