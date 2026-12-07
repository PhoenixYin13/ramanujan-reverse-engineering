# Simulating Ramanujan: Runnable Models of Discovery, Pre-Registered Hold-Out Tests, and Negative Results

**Phoenix Yin**
[affiliation and e-mail: to be added by the author]

*Workshop draft. All citation-needed markers were resolved 2026-12-07; sources read only in part are marked as such in the reference list.*

---

## Abstract

We ask whether parts of Ramanujan's discovery process can be written as runnable programs and scored like any other predictive model. Three hypotheses are implemented as simulators that do not read their targets: table-pattern mining with analogy (H1), structural constraints with exact integer-relation detection (H2), and an Eulerian-series grammar with triage (H3). On five held-out formulas, H2 regenerates 4, H1 regenerates 2 (plus 1 by brute force only), and H3 regenerates 1. A blind sweep by H2 regenerates all 16 of Ramanujan's rational series for $1/\pi$ and 13 further valid series; all 13 are already in the literature. Every attempt to go further failed its pre-registered standard. A sign-flip generator restricted to pre-1920 identities recovered 6 of 17 mock theta functions with 61 candidates, against a standard of at least 12 with at most 25. A bivariate generator recovered 15 of 17, but with 133 candidates. All 24 residual identities and all 116 unreduced series were examined; none is new. A second-family validation, pre-registered before the run, applied the cusp-expansion filter frozen on the first family to 480 base-changed Rogers–Ramanujan sums: it accepted all 30 known (mock) modular members and nothing else. Matched-compute baselines (stage-1 triage: 265 accepted for 29 targets; product recognition: 24 for 20) and an ablation (removing the filter raises the accepted set from 29 to 265) show the filter is the component doing the work; it abstains on 123 of the triage's false accepts, so it does not decide every case. The program succeeds in the program sense and not in the epistemological sense: the targets were known in advance and the search space was designed with the answers in view. No new theorem is claimed.

---

## 1 Introduction

Srinivasa Ramanujan left a very large body of formulas and almost no account of how he arrived at them. A frequently repeated anecdote has him attributing his results to the goddess Namagiri; the earliest written source is the memoir by P. V. Seshu Aiyar and R. Ramachandra Rao printed in his *Collected Papers* (1927), as summarised by Kanigel (1991). Hardy, who never asked Ramanujan about his methods, treated the story as a fable. We use the anecdote only as a statement of the problem: the process was opaque to his contemporaries and remains so. We make no claim about its nature.

The question studied here is narrower and can be tested. A hypothesis about how a family of results was found is usually stated in prose: he "saw the pattern in the table", he "compared coefficients", he "changed a sign". We ask whether such a hypothesis can be written as a program, run without access to the results it is supposed to explain, and scored on formulas held out from its design.

We call such a program a *simulator*. It consists of a frozen search space, a procedure that emits candidate formulas, and an acceptance rule. It is scored by which held-out formulas it emits, how many other candidates it emits, and how many of those are false.

This paper reports three simulators, two later generator hypotheses that were tested against pass marks fixed before the runs, and an audit of everything the programs produced beyond their targets. The outcome is mixed, and the negative part is the larger one:

- One simulator (H2) regenerates four of five held-out formulas and, in a blind sweep, 29 of the 36 convergent rational series for $1/\pi$ in a published table.
- Both generator hypotheses for the mock theta functions failed their pre-registered pass marks.
- The by-products (24 residual identities, 13 additional series, 116 unreduced series) turned out to be known, to reduce to known objects, or to fail a necessary condition for being the kind of object sought. Four series could not be tested.

**What is and is not claimed.** We claim that, in a frozen and small search space, these formulas can be generated mechanically with a countable number of false positives. We do not claim a new theorem or a new identity. We do not claim that Ramanujan used these procedures, and we do not claim that a designer ignorant of the answers would have chosen this search space. Section 6 explains why the second kind of claim is out of reach of this design.

**Contributions.** (i) Three hypotheses about discovery, implemented as simulators and scored on a 20-case test set with 5 held-out targets. (ii) Pass marks fixed before the generator runs, with all failures reported. (iii) A complete audit of by-products against the literature and against exact and numerical tests. (iv) A statement of designer leakage as the limiting factor, and a necessary-condition test that could serve as a filter in future work. (v) A pre-registered second-family validation of that filter, with matched-compute baselines and an ablation, reported in Section 5.7.

---

## 2 Related Work

**Historical reconstruction.** Andrews [7] asks what would have led Ramanujan to consider mock theta functions at all and offers what its abstract calls a plausible answer. Its argument is Ramanujan's study of Heine's transformation of Eulerian series, which produces functions with closed exponential asymptotics at roots of unity, suggesting functions that behave like theta functions near the unit circle without being theta functions. Full text: *Phil. Trans. R. Soc. A* 378 (2019), 20180436. Reconstructions of this kind are arguments from the mathematical record. They are not executed and are not scored on held-out material.

**Catalogues of identities.** Slater's list [14] and its expansion by McLaughlin, Sills and Zimmer [1] collect identities of Rogers–Ramanujan type; the survey attempts to give the earliest known reference for each identity, which is what allows a search to be restricted to identities available before 1920. We used [1] as the source of parent identities and of their attributions. We read [1] in part and did not read [14].

**Mock theta functions.** Ramanujan's last letter to Hardy, dated 12 January 1920 and reproduced in Berndt and Rankin (1995), lists 17 functions. In the letter the first examples are presented next to Eulerian series for theta functions from which they differ by signs in the denominators, so the sign-flip relation is in the source itself. It is not an observation of this paper. Bringmann and Ono [6] obtained the coefficients of the third-order function $f(q)$ by realising it as the holomorphic part of a Maass–Poincaré series, building on work of Zwegers [16]. Gordon and McIntosh [15] introduced eight functions of order eight in 2000. Gordon and McIntosh [15] develop a method for obtaining mock theta functions from ordinary theta functions by performing operations on their $q$-series expansions; the abstract states this explicitly. Whether those operations are exactly the sign changes of Slater-type identities used here was not verified against the full text, and we do not claim it. Hickerson and Mortenson [2] express the classical functions through Appell–Lerch sums and Hecke-type double sums; our look-up tables follow their notation. Lovejoy and Osburn (Adv. Math. 238 (2013), 442–458) construct families of $q$-hypergeometric multisums which are mock theta functions by a change of base in Bailey pairs; we use their two-variable $M_2$-rank generating function [3] in Section 5.6.

**Modularity of $q$-hypergeometric series.** Nahm's conjecture, in a precise formulation due to Zagier, ties the modularity of certain $q$-hypergeometric series to a torsion condition in the Bloch group, found through their asymptotics (Zagier, *The dilogarithm function*, Frontiers in Number Theory, Physics, and Geometry II, Springer, 2007, pp. 3–65). Vlasenko and Zwegers [8] carry out the asymptotic computation in higher rank and give counterexamples to that formulation. The necessary-condition tests of Section 4.6 are of this type.

**Computer search.** Automated search for identities and constants is an established activity, including conjecture-generating systems such as the Ramanujan Machine (Raayoni et al., *Nature* 590 (2021), 67–73). Those systems are judged by the new statements they produce. The present study asks a different question: whether a *stated account of a historical discovery* reproduces held-out historical results under a fixed candidate budget.

**Gap.** We are not aware of a study that scores executable models of a mathematician's discovery process on held-out formulas against pass marks fixed in advance. We did not carry out a systematic literature search on this point, so this is a statement of ignorance, not of priority.

---

## 3 Hypotheses as Simulators

**Evidence base.** The targets and the tools assumed available come from Ramanujan's 1914 paper on modular equations and $\pi$ [12], his work on partition congruences and on highly composite numbers, and the 1920 letter. The partition paper is Ramanujan, *Proc. Cambridge Philos. Soc.* 19 (1919), 207–210; the highly composite numbers paper is Ramanujan, *Proc. London Math. Soc.* (2) 14 (1915), 347–409; the letter is reproduced in Berndt and Rankin (1995).

**H1: table patterns and analogy.** The simulator holds tables: $p(n)$ for $n \le 200$, a divisor table, leading coefficients of theta quotients, and decimal values of the Rogers–Ramanujan continued fraction $R(q)$. It tests patterns $p(An+B) \equiv 0 \pmod m$, scores each by the number of table entries times $\log_2 m$ minus a multiple-testing penalty, and accepts above a fixed threshold. Accepted patterns are extrapolated by analogy, for example along prime powers.

**H2: structural constraints and exact relation detection.** The simulator works in fixed coordinates. For a modular equation of degree $n$ these are
$$P=(\alpha\beta)^{1/8},\quad Q=((1-\alpha)(1-\beta))^{1/8},\quad R=2^{-1/3}(\alpha\beta(1-\alpha)(1-\beta))^{1/24}.$$
It lists monomials of weight at most 4, compares coefficients of $q$-expansions, solves for integer relations, and re-checks on longer expansions. Class invariants follow from the substitution $\beta = 1-\alpha$. For $1/\pi$ it scans $N$, keeps rational $X$, and fixes the two constants of the series from $N$, $X$ and a normalisation. For $R(q)$ it scans combinations $t^k(R^{-k} - c - R^k)$ for infinite products. For partitions it expresses $q\,(q^\ell;q^\ell)_\infty \sum p(\ell n+\delta)q^n$ as a polynomial in a fixed variable $t_\ell$. For highly composite numbers it applies a Lagrangian rule on exponents.

**H3: Eulerian grammar and triage.** The simulator enumerates series
$$\sum_{n\ge 0} q^{e(n)} \prod_i (\pm q^{c_i};q^{d_i})_n^{\pm 1}$$
from a fixed grammar (340 formulas in the base version). A series with periodic product exponents is classed as a product. A series whose coefficients flatten after multiplication by $(q^d;q^d)_\infty$ is placed in a class M of mock-theta candidates. Members of M are then examined at roots of unity for theta products $b$ that make $U \pm b$ bounded.

**Stage 4 (Hecke probe).** An extended grammar X is searched exhaustively. Each series is multiplied by a weight-$1/2$ eta quotient and looked up in tables of Appell–Lerch sums, Hecke-type double sums and the functions $f_{a,b,c}$ of [2]. A hit counts only if it is exact to $q^{600}$. This stage uses modern tools. It is a discovery device and a positive control, not a model of Ramanujan.

**Generator hypotheses.** Two further hypotheses concern how the 17 functions of the letter could be generated from identities already known.

- *H3′ (sign flip).* Take a "sum = product" identity, replace $q$ by $-q$ inside $q$-Pochhammer symbols, and keep the neighbours that fall in class M under the frozen thresholds. H3′ was proposed after the stage-4 results had been seen.
- *Bivariate generator.* Apply four operations to the same parents: sign flip, removal of a denominator factor, specialisation at a root of unity, and a half-shift.

---

## 4 Evaluation Protocol

### 4.1 Test set and hold-out

The test set has 20 cases drawn from the evidence base. Five were designated as hold-out targets before the simulators were run: the degree-23 modular equation; the value $R(e^{-2\pi})$; Ramanujan's series (44) for $1/\pi$; his identity for $\sum p(7n+5)q^n$; and the limit $f(q)+b(q)\to 4$ as $q \to -1$. A simulator is credited with a target only if it emits it without reading it. The targets were hidden from the programs. They were not hidden from the designer; Section 6 returns to this.

### 4.2 Pass marks for the generators

For H3′ the pass mark was written into the project report before the historically restricted run: at least 12 of the 17 functions of the letter, with at most 25 candidates, using only parent identities attributable to before 1920. The same pass mark was carried over unchanged to the bivariate generator. One tightening rule (class-M flatness without a growth allowance) was declared before it was run, and it was run once.

"Pre-registered" here means recorded in the project's own report and task statements before the run. Nothing was deposited in a public registry.

### 4.3 False positives and over-generation

For each simulator we report what else it accepted. A simulator that emits a target among thousands of unranked candidates has not generated it in any useful sense, so candidate counts are part of every result.

### 4.4 Positive control

Stage 4 is checked by whether it re-finds, with labels applied only after the search, every named mock theta function expressible in grammar X.

### 4.5 Audit of by-products

Everything the programs verified beyond their targets was treated as a possible new result and checked. This covers the residual identities of stage 4 (R1–R24), the additional $1/\pi$ series, and the class-M series left without a representation.

### 4.6 Necessary conditions for (mock) modularity

For series left without any representation we tested three necessary conditions for being a power of $q$ times a (mock) modular form. All three are numerical.

1. *Growth exponent.* For a series $U$ with positive terms, $t\log U(e^{-t}) \to \kappa\pi^2$ as $t \to 0^+$, where $\kappa$ is computed from dilogarithm values at the saddle point of the summand. A (mock) modular form requires $\kappa$ rational. The test is applied at $q\to 1$ and, where the terms are positive, at $q \to -1$.
2. *All-orders expansion.* Where $\kappa$ is rational and positive, $\log U(e^{-t}) - \kappa\pi^2/t = w\log t + c_0 + c_1 t + c_2t^2 + \dots$, and modularity forces $c_2 = c_3 = \dots = 0$ up to exponentially small terms. The coefficients are fitted from evaluations at 90 digits.
3. *Other roots of unity.* The same expansion is fitted at $q = \zeta e^{-t}$ for roots of unity $\zeta$ of order up to 16.

Known mock theta functions and Rogers–Ramanujan series serve as controls; they pass with $|c_2| < 10^{-63}$ at every cusp tested.

### 4.7 Implementation

All programs are pure Python using only the standard library. Series identities are checked in exact integer or rational arithmetic. Every number in Section 5 is copied from a log written by an executed script. The repository is `github.com/PhoenixYin13/ramanujan-reverse-engineering`. The scripts for the later stages (the audit of R1–R24, the pre-1920 H3′ run, the bivariate generator, the Weber completion, the check of the additional $1/\pi$ series and the 116-series check) are committed in that repository. The second-family validation (pre-registration, scripts, logs and per-expression results for Tasks 1–3) is committed in `docs/second-family/`, `src/` and `logs/` of the same repository.

---

## 5 Results

### 5.1 Hold-out

**Table 1. Hold-out results (5 targets).** "–" means not generated, including targets outside the simulator's domain.

| Held-out target | H1 | H2 | H3 |
|---|---|---|---|
| Degree-23 modular equation, $P+Q+2R=1$ | ✓ | ✓ | – |
| $R(e^{-2\pi})$ | ✓ | ✓ | – |
| Series (44) for $1/\pi$: $1103+26390k$, $X=99^{-4}$ | brute force only | ✓ | – |
| Identity for $\sum p(7n+5)q^n$ | congruence only (not credited) | ✓ | – |
| $f(q)+b(q)\to 4$ as $q\to -1$ | – | – | ✓ |
| **Total** | **2/5 (+1 brute force only)** | **4/5** | **1/5** |

H1 reaches series (44) only by brute force: 2,211 integer-relation problems in a window that was itself chosen with the answer in view. We do not count it. H3 finds exactly one theta product $b$ for which the difference is bounded and extrapolates the limit as 3.997.

### 5.2 H2 in detail

*Modular equations.* With monomials of weight at most 4 in $(P,Q,R)$, H2 finds relations for degrees 11, 23, 31, 47 and 71. At that stage it found none for degrees 13, 17, 19 and 29.

*Completion with Weber-type variables.* A later run with a different variable set finds relations for degrees 13, 17, 19, 29 and 79. This outcome is consistent with the classical theory of Weber's functions and Ramanujan's class invariants, as developed in Berndt's *Ramanujan's Notebooks, Part III* (1991); we state no bound on the degree of the relation, which was not verified. It confirms the computation. It is not evidence about Ramanujan.

*Rogers–Ramanujan continued fraction.* Of 246 candidate combinations, exactly 2 are infinite products. These two yield $R(e^{-2\pi})$.

*Series for $1/\pi$.* A blind sweep regenerates all 16 of the rational series in [12] and 13 additional valid series. Together these are 29 of the 36 convergent rational series in Guillera's table [5]. **None of the 13 is new**: each is a row of Tables 1–2 of [5].

*Partitions.* For $\ell = 5$ and $\ell = 7$ the simulator returns the correct identities. For $\ell = 13$ it returns False, which is correct: there is no congruence of this shape. For $\ell = 11$ its ansatz does not exist and it abstains.

*Highly composite numbers.* The enumeration yields 104 record-setters up to 6,746,328,388,800, of which 18 are superior highly composite. This bound is the upper limit of the table in Ramanujan's highly composite numbers paper (1915), which lists 102 numbers up to 6,746,328,388,800.

H2 emitted no false relation in these runs.

### 5.3 H1 in detail

On $p(1),\dots,p(200)$ the miner tested 330,708 patterns and accepted 5. Four are true: $p(5n+4)\equiv 0 \pmod 5$, $p(7n+5)\equiv 0 \pmod 7$, $p(11n+6)\equiv 0 \pmod{11}$ and $p(25n+24)\equiv 0 \pmod{25}$. One is a false positive: $p(23n+12)\equiv 0 \pmod{11}$ holds for every instance inside the table and fails beyond it.

The false positive is informative. Unstructured mining at this threshold accepts a statement that Ramanujan did not publish, although it has more supporting instances in the table than some congruences he did publish; the counts are those in Ramanujan's 1919 paper itself, which lists 10 congruences with their instances in the $p(n)$ table to $n=200$. Table mining alone is therefore not an adequate model.

### 5.4 H3 and stage 4

Grammar X contains 24,990 expressions, which give 22,371 distinct series. Stage 4 found 411 identities, exact to $q^{600}$, for 192 series; one further candidate was rejected at higher order. The positive control passed: 34 of 34 labelled functions expressible in the grammar were re-found. The remaining 24 identities, R1–R24, had no label.

**R1–R24 are not new.** All 24 reduce to published identities or follow from standard transformations (Heine, Rogers–Fine, $q$-Gauss). R1 is a termwise combination of Slater's identities (38) and (39), in the numbering reproduced in [1]; the reduction was checked to $q^{1500}$, and the literature check for it also used [11]. R14 is a function of Andrews [13], identified through [9]. No new identity resulted.

*Out-of-sample enrichment.* The part of grammar X outside the two original grammars had not been examined when H3′ was proposed. There, 14 of 29 class-M sign-flip neighbours have an explicit representation (48.3%), against 34 of 1,583 for all other class-M series (2.1%), a ratio of about 22. This is statistical evidence that *one operation* is associated with mock theta functions. It is not evidence for a generator, as the next subsection shows.

### 5.5 The generator hypotheses failed

**Table 2. Generator tests against the pass mark: at least 12 of 17 targets and at most 25 candidates.**

| Test | Parents | Targets generated | Candidates | Verdict |
|---|---|---|---|---|
| H3′, pre-1920 parents | 78 | 6/17 | 61 | **FAIL** (both criteria) |
| Bivariate, main | 78 | 15/17 | 133 | **FAIL** (candidate cap) |
| Bivariate, Euler + Rogers parents only | 39 | 13/17 | 66 | **FAIL** (candidate cap) |
| Bivariate, main, tightened | 78 | 15/17 | 99 | **FAIL** (candidate cap) |
| Bivariate, Euler + Rogers, tightened | 39 | 13/17 | 51 | **FAIL** (candidate cap) |

*H3′.* The six functions generated are $f$ (third order), $f_0$ and $f_1$ (fifth order), and $\mathcal F_0$, $\mathcal F_1$, $\mathcal F_2$ (seventh order). The first three come from identities of Euler and Rogers; the seventh-order functions come from Rogers's modulus-14 identities, Slater (59)–(61). The 11 misses are structural: they require a half-shift, the removal of a denominator, cube roots of unity, or a changed linear exponent. No choice of threshold repairs this.

*Bivariate generator.* Adding three operations recovers 15 of the 17 targets; the two missed are the fifth-order $\chi_0$ and $\chi_1$. The recall criterion is met. The candidate cap is not: 133 candidates against 25. The one pre-declared tightening rule reduces 133 to 99 and 66 to 51 and changes no verdict. The generator emits roughly eight other candidates for every target it reaches.

### 5.6 The 116 unreduced series

The class-M candidates of the bivariate generator and of the base grammar that carried no label were first passed through a two-term reduction rule, which left 116 series recorded as "not reduced". These were then examined one by one (Table 3).

**Table 3. The 116 series.**

| Outcome | Count | Detail |
|---|---|---|
| Published objects in disguise | 30 | 19 are a named mock theta function or a Slater-type product after $q \to q^m$ and an index shift; 2 are infinite products; 4 are a theta product times a partial theta function; 5 are two-term or contiguity combinations |
| Behave like a mock modular form, and are known | 2 | G61 and G02, a mirror pair: the $M_2$-rank generating function, eq. (1.1) of [3], specialised at a sixth root of unity; that function is known to be the holomorphic part of a harmonic Maass form [4] |
| Fail a necessary condition for (mock) modularity | 80 | 36 have an irrational growth exponent at $q\to\pm1$; 44 fail the all-orders expansion at a root of unity ($|c_2| \ge 10^{-3}$ where 0 is required) |
| Could not be tested | 4 | A24, A30, A31, A37 |
| **Total** | **116** | |

The 30 reductions are exact, verified to $q^{579}$ (the two product recognitions to $q^{400}$). For instance, one of the 19 is $\mathcal F_2(q^4)$ for the seventh-order function $\mathcal F_2$, and it appears in exactly that form in [10]. The reductions also correct the record: "116 not reduced" should have read 86, because the two-term rule had missed 30 reductions.

**No series emerges as a candidate, and no new theorem results.** The only pair that passes the tests of Section 4.6 is already in the literature, and four series remain untested.

*Proof attempt.* A proof by Bailey pairs was attempted for the cleanest series not found, A34 $=\sum q^{2n^2}(q;q^2)_n$. The Bailey-inverse sequence $\alpha_n$ was computed for 19 weightings. None has a closed form. There is no pair to insert in Bailey's lemma and no right-hand side to prove, so the attempt failed at its first step. No pair was invented.

### 5.7 Second-family validation

The 116-series check left a circularity: "fails modularity" had no ground truth other than the filter itself. A second family, with labels fixed by a theorem and by Ramanujan's letter before the run, tests whether the filter frozen on the first family separates known (mock) modular members from the rest. The grammar is $U(s,d,a,b)=\sum_{n\ge0} q^{(an^2+bn)/2}/(sq^d;q^d)_n$ with $s=\pm1$, $d=1,\dots,4$, $a=1,\dots,8$, $-a\le b\le 2a$, $b\equiv a\pmod 2$: 480 expressions. The hold-out has 30 members: 20 dilations of the seven modular rank-one Nahm sums of Zagier's classification (Theorem 3.3 of Vlasenko and Zwegers [8], attributed there to Zagier) and 10 dilations of the fifth-order functions $f_0$, $f_1$ and the third-order function $\phi$ of the last letter. The pre-registered pass mark was $R\ge27$ and $F\le3$ (at most 33 accepted), with $R$ the hold-out members accepted and $F$ the others accepted. The filter's twelve numerical functions were copied verbatim from the 116-series script, thresholds unchanged. The pre-registration, its SHA-256 and the run log are in the repository; the pre-registration hash is unchanged by the later tasks.

**Table 4. Matched-compute baselines on the second family (480 expressions, 30 hold-out members).**

| Method | Accepted | $R$ | $F$ | Precision | Recall |
|---|---|---|---|---|---|
| Cusp filter | 30 | 30 | 0 | 1.000 | 1.000 |
| Stage-1 triage (B1) | 265 | 29 | 236 | 0.109 | 0.967 |
| Product recognition (B2) | 24 | 20 | 4 | 0.833 | 0.667 |

**Task 1: the filter passes its pass mark.** It accepted exactly 30 expressions, all 30 hold-out members and nothing else ($R=30/30$, $F=0$), in 111 s. The cleanest stratum, base $d=3$, which shares no base with the first study, has 120 expressions: 6 of 6 hold-out members accepted, 0 others. The verdicts do not depend on the thresholds: the largest $|c_2|$ among passing fits is $2.3\times10^{-64}$ and the smallest among failing fits is $2.1\times10^{-3}$. No candidate passed without being in the hold-out, so no literature search and no Bailey attempt was triggered, and no new identity results. The outcome was predicted by theory before the run, and the pre-registration said so; it is a check that the filter and its implementation do what they should, not a discovery. Twelve of the 116 series belong to this family; every verdict agrees with the 116 run.

Two expectations in the pre-registration were wrong, and both are reported. First, exact product recognition does not reproduce the hold-out in the unflipped arm: 24 expressions are infinite products, but only 20 are hold-out members. The other four are one-sided Euler products, $(-q;q^3)_\infty$, $(-q^2;q^3)_\infty$, $(-q;q^4)_\infty$ and $(-q^3;q^4)_\infty$, verified to $q^{600}$; a product over one residue class is not a modular form, and the filter rejects all four. Second, the filter abstains often in the flipped arm: 137 of 476 scored candidates (28.8%), all in that arm, are NOT TESTABLE.

**Task 2: matched-compute baselines.** On the same 480 expressions and the same hold-out, the stage-1 triage of the first study (classes P and M) accepted 265 expressions for 29 targets, and exact product recognition accepted 24 for 20 targets (Table 4). The triage misses one hold-out member, $(+;q^3)$: $(3,-3)$, which it puts in class J; the reason was not investigated. Product recognition finds none of the 10 mock theta members, by construction, and its four false positives are the Euler products above, counted as such and not redefined away. The filter is 40 to 70 times slower than the baselines (111 s against 1.6 s and 2.6 s); all three finished inside the 111 s limit.

**Task 3: ablation.** Removing the cusp filter from the pipeline "grammar → triage → cusp filter" raises the accepted set from 29 to 265 with no gain in targets. Of the triage's 236 false accepts, the filter rejects 113 (FAIL 101, RULED OUT 12) and abstains on 123; with no filter at all the number is 446. The 123 undecided survivors are all in the flipped arm: none reduces to a known member, none has a closed-form Bailey inverse, and none was searched in the literature one by one, so their status is undecided — neither shown to be junk nor suggested to be interesting. The triage as a first stage also loses one target and saves no time (the filter took 107.9 s on the 265 survivors against 111 s on all 480). All 265 recomputed cusp verdicts agree with the registered Task 1 run.

---

## 6 Discussion

**Program sense and epistemological sense.** In the program sense the project succeeds: the hypotheses were made executable, the programs ran without reading their targets, and H2 in particular regenerates most of what it was asked for, with no false relations and a small, fully identified surplus. In the epistemological sense it does not succeed, and this design cannot make it succeed.

**Designer leakage.** The five hold-out targets were hidden from the programs and known to the designer. The coordinates $P$, $Q$, $R$, the weight bound, the signature tables and the grid ranges were all chosen by someone who knew which formulas should come out. A hold-out score under these conditions measures whether the formulas *can* be generated in a small frozen space. It does not measure whether a person ignorant of the answers would have chosen that space, and it says nothing about whether Ramanujan did. The experiment that would address this, in which a designer blind to the targets chooses the variables and grids, has not been run; see Limitations.

Some observations are less exposed to this leak, because they are not outcomes the designer was aiming at: the miner's false positive, the abstention at $\ell = 11$, and the fact that class-M thresholds frozen earlier already contained mock theta series the designer had not recognised. They are suggestive, not decisive.

**What the failures show.** The sign-flip result has a definite shape. As a statistical association it is strong: a 22-fold enrichment on series not seen when the hypothesis was formed. As a generator it fails: 6 of 17. The author's subjective credences, which are judgements and not outputs of any computation, moved accordingly: about 15% that sign flip is the main mechanism behind the functions of the letter, and above 80% that it is one operation Ramanujan used.

The bivariate generator fails in the opposite way: recall without precision. A model of discovery has to account for what was *not* written down as well as for what was. A procedure that emits 133 candidates for 15 targets leaves that part unexplained.

**What the audit shows.** Within a low-complexity single-sum grammar, exact look-up re-found every known function it could express and did not find anything new. With four untested exceptions, each unlabelled output was a known object (directly, or under a dilation, an index shift or a contiguity relation) or failed a necessary condition for modularity. This is negative evidence about this grammar and these tables. It does not prove that such a grammar contains nothing new.

The audit also exposed a weakness in our own triage. The class-M label is not stable under $q \to q^m$, and it admitted 80 series that the cusp tests reject. The all-orders expansion separated the one mock-modular pair from the rest and passed every control. We suggest it as a filter for future generators. We make no claim for it beyond this data set.

The second-family validation strengthens that suggestion modestly and states its limits in the same breath. On a family whose labels come from a theorem and from the letter rather than from the filter, the frozen filter accepted all 30 known members and nothing else, and the baselines and the ablation show it is the component doing the work. But it abstains on 123 of the triage's false accepts, the triage in front of it loses a target, and the outcome was predicted by theory. The filter is a sieve with a known abstention rate, not a decider.

---

## 7 Limitations

1. **Designer leakage.** Targets were known in advance; variables, tables and grid ranges were chosen with the answers in mind. The hold-out scores do not support any claim about how Ramanujan worked.
2. **Small hold-out.** Five targets. No statistical statement about hit rates is possible.
3. **Internal pre-registration.** Pass marks were fixed in the project record, not in a public registry. H3′ itself was proposed after seeing stage-4 results; only its historically restricted re-run had a prior pass mark.
4. **Numerical tests are not proofs.** The modularity tests of Section 4.6 are numerical. Irrationality of a growth exponent is not proved.
5. **Polynomial-coefficient combinations are not ruled out.** Failing the cusp test excludes a single (mock) modular form times a power of $q$. It does not exclude a combination, with polynomial coefficients in $q$, of modular objects outside the family that was searched.
6. **Four series untested.** A24, A30, A31 and A37 show no exponential growth at any root of unity examined.
7. **Literature coverage.** Of the 84 series not identified with a published object, 73 were **not searched** individually; for 11 a direct query of one source, read in part, returned nothing. "Not found" is not "new" in either case.
8. **Unread sources.** Several sources were used only through secondary references or abstracts; each is marked as such in the reference list. In particular the statement that all 24 residual identities are known rests partly on reductions by standard transformations, not on locating each identity in print.
9. **Weber completion.** The claim that the additional modular relations are consistent with classical theory is stated without a verified degree bound; no bound is claimed.
10. **Single designer, AI-assisted code.** The programs were written with an AI system used as a tool and have not been independently audited. Hand feasibility of the H2 computations has not been measured; see Limitations.
11. **Second-family labels.** The grid was built to contain every dilation of Zagier's seven triples up to base $q^4$, so containing the hold-out is by construction. Zagier's list was read through Vlasenko and Zwegers [8], not from Zagier's paper, and the flipped-arm list is from memory; no extra candidate passed, but that is not a completeness proof.
12. **Undecided survivors.** In the second family, 123 candidates accepted by the triage were neither rejected nor accepted by the filter. They were not searched in the literature one by one; the Bailey inverse was computed before, not after, a literature result, departing from the order fixed in the addendum; and a tool's reading of two functions in Hickerson and Mortenson [2], $\psi_0$ and $\psi_1$, is flagged for a check against the PDF. Their status is undecided.

---

## 8 Conclusion

Hypotheses about how Ramanujan found his formulas can be turned into programs and scored. One of them, structural constraints with exact relation detection, regenerates four of five held-out formulas and 29 of 36 known rational series for $1/\pi$. That is a result about what a small frozen search space can produce. It is not a result about Ramanujan, because the space was designed by someone who knew the answers.

The attempts to explain the mock theta functions by a generator failed their pass marks, and the audit of every by-product found nothing new. We report these failures in full because they are the informative part: a single operation can be strongly associated with a class of objects without generating it, and recall is easy to buy with candidates.

A second-family validation, pre-registered before the run, shows the one component that does work: the cusp-expansion filter, frozen on the first family, accepted all 30 known (mock) modular members of 480 base-changed Rogers–Ramanujan sums and nothing else, while the triage it replaces accepted 265 for 29 targets and product recognition 24 for 20. Removing the filter raises the accepted set from 29 to 265. The filter abstains on 123 candidates, so it is a sieve, not a decider, and it found nothing new.

This is a methods paper with negative results. It contributes a protocol (frozen search space, held-out targets, candidate budgets fixed in advance, positive controls, a complete audit) and an honest account of where that protocol stops. No new theorem is claimed.

---

## Statement on AI assistance

Code, logs and this draft were produced with an AI system (Claude, Anthropic) used as a tool under the author's direction. The system is not an author. The author is responsible for all content.

---

## References

*Notes in brackets record what was actually read; remove them before submission. No volume, page or DOI has been supplied from memory.*

[1] J. Mc Laughlin, A. V. Sills, P. Zimmer. Rogers–Ramanujan–Slater type identities. arXiv:1901.00946. [Read in part.]

[2] D. Hickerson, E. Mortenson. Hecke-type double sums, Appell–Lerch sums, and mock theta functions (I). arXiv:1208.1421. [Read in part: §4 and roughly the first 60% of the text.]

[3] J. Lovejoy, R. Osburn. $M_2$-rank differences for partitions without repeated odd parts. J. Théor. Nombres Bordeaux 21 (2009), no. 2, 313–334. arXiv:0705.4535. [Eq. (1.1) and introduction read.]

[4] C. Jennings-Shaffer. The generating function of the $M_2$-rank of partitions without repeated odd parts as a mock modular form. Trans. Amer. Math. Soc. 371 (2019), 249–277. arXiv:1601.06674. [Abstract only.]

[5] J. Guillera. Bilateral Ramanujan-like series for $1/\pi^k$ and their congruences. arXiv:1908.05123. [Tables 1–2 read.]

[6] K. Bringmann, K. Ono. The $f(q)$ mock theta function conjecture and partition ranks. Invent. Math. 165 (2006), 243–266. [Bibliographic record and abstract only.]

[7] G. E. Andrews. How Ramanujan may have discovered the mock theta functions. *Phil. Trans. R. Soc. A* 378 (2019), 20180436. doi:10.1098/rsta.2018.0436.

[8] M. Vlasenko, S. Zwegers. Nahm's conjecture: asymptotic computations and counterexamples. arXiv:1104.4008. [Excerpt only.]

[9] E. T. Mortenson, A. Sahu. Expressing $q$-series in terms of building blocks of Hecke-type double-sums. arXiv:2208.00796. [Read in part.]

[10] A. E. Patkowski. On some new Bailey pairs and new expansions for some mock theta functions. arXiv:1502.02470. [Excerpt only: eq. (4.6).]

[11] A. Dhar, A. Goswami, R. Li. Separable integer partition classes and Slater's list – II. arXiv:2606.27702. [Read through a text-extraction tool.]

[12] S. Ramanujan. Modular equations and approximations to $\pi$. *Quart. J. Math.* 45 (1914), 350–372.

[13] G. E. Andrews. $q$-orthogonal polynomials, Rogers–Ramanujan identities, and mock theta functions. *Proc. Steklov Inst. Math.* 276 (2012), 21–32. [NOT read; used through [9].]

[14] L. J. Slater. Further identities of the Rogers–Ramanujan type. *Proc. London Math. Soc.* (2) 54 (1952), 147–167. doi:10.1112/plms/s2-54.2.147. [NOT read; identity numbers taken from [1].]

[15] B. Gordon, R. J. McIntosh. Some eighth order mock theta functions. *J. London Math. Soc.* (2) 62 (2000), 321–335. doi:10.1112/S0024610700008735. [NOT read; abstract read.]

[16] S. P. Zwegers. Mock $\vartheta$-functions and real analytic modular forms. Contemp. Math. 291 (2001), 269–277. [NOT read; entry seen in the reference list of [6].]

**Previously unverified items, now checked (2026-12-07):** Andrews 2019, Slater 1952, Gordon–McIntosh 2000, Zagier 2007, Lovejoy–Osburn Bailey chain 2013, Ramanujan 1919 / 1915, Berndt–Rankin 1995, Ramanujan Machine 2021 — all verified against bibliographic records above. Remaining honest limits: several sources were read only in part or through abstracts, as marked; the Gordon–McIntosh sign-change claim is NOT verified and is not claimed; no degree bound for the Weber completion is claimed.

Additional references added 2026-12-07: Kanigel, *The Man Who Knew Infinity* (1991); Berndt & Rankin, *Ramanujan: Letters and Commentary*, AMS Hist. Math. 9 (1995); Berndt, *Ramanujan's Notebooks, Part III*, Springer (1991); Zagier, *The dilogarithm function*, Frontiers in Number Theory, Physics, and Geometry II, Springer (2007), pp. 3–65; Raayoni et al., *Nature* 590 (2021), 67–73; Lovejoy & Osburn, *Adv. Math.* 238 (2013), 442–458.
