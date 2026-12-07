# Simulating Ramanujan: Runnable Models of Discovery, Pre-Registered Hold-Out Tests, and Negative Results

**Phoenix Yin**
[affiliation and e-mail: to be added by the author]

*Workshop draft (8 pages + references). The markers `[CITATION NEEDED]` and `[TODO: RESULT]` are deliberate; each must be resolved or kept visible before submission.*

---

## Abstract

We ask whether parts of Ramanujan's discovery process can be written as runnable programs and scored like any other predictive model. Three hypotheses are implemented as simulators that do not read their targets: table-pattern mining with analogy (H1), structural constraints with exact integer-relation detection (H2), and an Eulerian-series grammar with triage (H3). On five held-out formulas, H2 regenerates 4, H1 regenerates 2 (plus 1 by brute force only), and H3 regenerates 1. A blind sweep by H2 regenerates all 16 of Ramanujan's rational series for $1/\pi$ and 13 further valid series; all 13 are already in the literature. Every attempt to go further failed its pre-registered standard. A sign-flip generator restricted to pre-1920 identities recovered 6 of 17 mock theta functions with 61 candidates, against a standard of at least 12 with at most 25. A bivariate generator recovered 15 of 17, but with 133 candidates. All 24 residual identities and all 116 unreduced series were examined; none is new. The program succeeds in the program sense and not in the epistemological sense: the targets were known in advance and the search space was designed with the answers in view. No new theorem is claimed.

---

## 1 Introduction

Srinivasa Ramanujan left a very large body of formulas and almost no account of how he arrived at them. A frequently repeated anecdote has him attributing his results to the goddess Namagiri [CITATION NEEDED]. We use the anecdote only as a statement of the problem: the process was opaque to his contemporaries and remains so. We make no claim about its nature.

The question studied here is narrower and can be tested. A hypothesis about how a family of results was found is usually stated in prose: he "saw the pattern in the table", he "compared coefficients", he "changed a sign". We ask whether such a hypothesis can be written as a program, run without access to the results it is supposed to explain, and scored on formulas held out from its design.

We call such a program a *simulator*. It consists of a frozen search space, a procedure that emits candidate formulas, and an acceptance rule. It is scored by which held-out formulas it emits, how many other candidates it emits, and how many of those are false.

This paper reports three simulators, two later generator hypotheses that were tested against pass marks fixed before the runs, and an audit of everything the programs produced beyond their targets. The outcome is mixed, and the negative part is the larger one:

- One simulator (H2) regenerates four of five held-out formulas and, in a blind sweep, 29 of the 36 convergent rational series for $1/\pi$ in a published table.
- Both generator hypotheses for the mock theta functions failed their pre-registered pass marks.
- The by-products (24 residual identities, 13 additional series, 116 unreduced series) turned out to be known, to reduce to known objects, or to fail a necessary condition for being the kind of object sought. Four series could not be tested.

**What is and is not claimed.** We claim that, in a frozen and small search space, these formulas can be generated mechanically with a countable number of false positives. We do not claim a new theorem or a new identity. We do not claim that Ramanujan used these procedures, and we do not claim that a designer ignorant of the answers would have chosen this search space. Section 6 explains why the second kind of claim is out of reach of this design.

**Contributions.** (i) Three hypotheses about discovery, implemented as simulators and scored on a 20-case test set with 5 held-out targets. (ii) Pass marks fixed before the generator runs, with all failures reported. (iii) A complete audit of by-products against the literature and against exact and numerical tests. (iv) A statement of designer leakage as the limiting factor, and a necessary-condition test that could serve as a filter in future work.

---

## 2 Related Work

**Historical reconstruction.** Andrews [7] asks what would have led Ramanujan to consider mock theta functions at all and offers what its abstract calls a plausible answer. We have read only the abstract and the slides of a talk with the same title; the argument itself is [CITATION NEEDED: full text]. Reconstructions of this kind are arguments from the mathematical record. They are not executed and are not scored on held-out material.

**Catalogues of identities.** Slater's list [14] and its expansion by McLaughlin, Sills and Zimmer [1] collect identities of Rogers–Ramanujan type; the survey attempts to give the earliest known reference for each identity, which is what allows a search to be restricted to identities available before 1920. We used [1] as the source of parent identities and of their attributions. We read [1] in part and did not read [14].

**Mock theta functions.** Ramanujan's last letter to Hardy lists 17 functions [CITATION NEEDED: printed source of the letter]. In the letter the first examples are presented next to Eulerian series for theta functions from which they differ by signs in the denominators, so the sign-flip relation is in the source itself. It is not an observation of this paper. Bringmann and Ono [6] obtained the coefficients of the third-order function $f(q)$ by realising it as the holomorphic part of a Maass–Poincaré series, building on work of Zwegers [16]. Gordon and McIntosh [15] introduced eight functions of order eight in 2000. The project notes attribute to that paper the observation that mock theta functions arise from identities of Slater type by sign changes; we did not read [15] and could not confirm this [CITATION NEEDED]. Hickerson and Mortenson [2] express the classical functions through Appell–Lerch sums and Hecke-type double sums; our look-up tables follow their notation. Lovejoy and Osburn have produced mock theta functions systematically from Bailey pairs [CITATION NEEDED: the Bailey-chain papers were not read]; we use their two-variable $M_2$-rank generating function [3] in Section 5.6.

**Modularity of $q$-hypergeometric series.** Nahm's conjecture, in a precise formulation due to Zagier, ties the modularity of certain $q$-hypergeometric series to a condition that was found through their asymptotics [CITATION NEEDED: Zagier]. Vlasenko and Zwegers [8] carry out the asymptotic computation in higher rank and give counterexamples to that formulation. The necessary-condition tests of Section 4.6 are of this type.

**Computer search.** Automated search for identities and constants is an established activity, including recent conjecture-generating systems [CITATION NEEDED]. Those systems are judged by the new statements they produce. The present study asks a different question: whether a *stated account of a historical discovery* reproduces held-out historical results under a fixed candidate budget.

**Gap.** We are not aware of a study that scores executable models of a mathematician's discovery process on held-out formulas against pass marks fixed in advance. We did not carry out a systematic literature search on this point [CITATION NEEDED], so this is a statement of ignorance, not of priority.

---

## 3 Hypotheses as Simulators

**Evidence base.** The targets and the tools assumed available come from Ramanujan's 1914 paper on modular equations and $\pi$ [12], his work on partition congruences and on highly composite numbers, and the 1920 letter. Bibliographic details for the last three are as recorded in the project report and were not re-verified [CITATION NEEDED].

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

All programs are pure Python using only the standard library. Series identities are checked in exact integer or rational arithmetic. Every number in Section 5 is copied from a log written by an executed script. The repository is `github.com/PhoenixYin13/ramanujan-reverse-engineering`. The scripts for the later stages (the audit of R1–R24, the pre-1920 H3′ run, the bivariate generator, the Weber completion, the check of the additional $1/\pi$ series and the 116-series check) were not in the repository when this draft was written [TODO: RESULT — commit them and re-run from a clean checkout].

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

*Completion with Weber-type variables.* A later run with a different variable set finds relations for degrees 13, 17, 19, 29 and 79. This outcome is predictable from the classical theory of Weber's functions [CITATION NEEDED: Weber; bound on the degree of the relation]. It confirms the computation. It is not evidence about Ramanujan.

*Rogers–Ramanujan continued fraction.* Of 246 candidate combinations, exactly 2 are infinite products. These two yield $R(e^{-2\pi})$.

*Series for $1/\pi$.* A blind sweep regenerates all 16 of the rational series in [12] and 13 additional valid series. Together these are 29 of the 36 convergent rational series in Guillera's table [5]. **None of the 13 is new**: each is a row of Tables 1–2 of [5].

*Partitions.* For $\ell = 5$ and $\ell = 7$ the simulator returns the correct identities. For $\ell = 13$ it returns False, which is correct: there is no congruence of this shape. For $\ell = 11$ its ansatz does not exist and it abstains.

*Highly composite numbers.* The enumeration yields 104 record-setters up to 6,746,328,388,800, of which 18 are superior highly composite. The project report records this bound as the upper limit of Ramanujan's own table [CITATION NEEDED].

H2 emitted no false relation in these runs.

### 5.3 H1 in detail

On $p(1),\dots,p(200)$ the miner tested 330,708 patterns and accepted 5. Four are true: $p(5n+4)\equiv 0 \pmod 5$, $p(7n+5)\equiv 0 \pmod 7$, $p(11n+6)\equiv 0 \pmod{11}$ and $p(25n+24)\equiv 0 \pmod{25}$. One is a false positive: $p(23n+12)\equiv 0 \pmod{11}$ holds for every instance inside the table and fails beyond it.

The false positive is informative. Unstructured mining at this threshold accepts a statement that Ramanujan did not publish, although it has more supporting instances in the table than some congruences he did publish [CITATION NEEDED: instance counts as recorded in the project report]. Table mining alone is therefore not an adequate model.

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

---

## 6 Discussion

**Program sense and epistemological sense.** In the program sense the project succeeds: the hypotheses were made executable, the programs ran without reading their targets, and H2 in particular regenerates most of what it was asked for, with no false relations and a small, fully identified surplus. In the epistemological sense it does not succeed, and this design cannot make it succeed.

**Designer leakage.** The five hold-out targets were hidden from the programs and known to the designer. The coordinates $P$, $Q$, $R$, the weight bound, the signature tables and the grid ranges were all chosen by someone who knew which formulas should come out. A hold-out score under these conditions measures whether the formulas *can* be generated in a small frozen space. It does not measure whether a person ignorant of the answers would have chosen that space, and it says nothing about whether Ramanujan did. The experiment that would address this, in which a designer blind to the targets chooses the variables and grids, has not been run [TODO: RESULT].

Some observations are less exposed to this leak, because they are not outcomes the designer was aiming at: the miner's false positive, the abstention at $\ell = 11$, and the fact that class-M thresholds frozen earlier already contained mock theta series the designer had not recognised. They are suggestive, not decisive.

**What the failures show.** The sign-flip result has a definite shape. As a statistical association it is strong: a 22-fold enrichment on series not seen when the hypothesis was formed. As a generator it fails: 6 of 17. The author's subjective credences, which are judgements and not outputs of any computation, moved accordingly: about 15% that sign flip is the main mechanism behind the functions of the letter, and above 80% that it is one operation Ramanujan used.

The bivariate generator fails in the opposite way: recall without precision. A model of discovery has to account for what was *not* written down as well as for what was. A procedure that emits 133 candidates for 15 targets leaves that part unexplained.

**What the audit shows.** Within a low-complexity single-sum grammar, exact look-up re-found every known function it could express and did not find anything new. With four untested exceptions, each unlabelled output was a known object (directly, or under a dilation, an index shift or a contiguity relation) or failed a necessary condition for modularity. This is negative evidence about this grammar and these tables. It does not prove that such a grammar contains nothing new.

The audit also exposed a weakness in our own triage. The class-M label is not stable under $q \to q^m$, and it admitted 80 series that the cusp tests reject. The all-orders expansion separated the one mock-modular pair from the rest and passed every control. We suggest it as a filter for future generators. We make no claim for it beyond this data set.

---

## 7 Limitations

1. **Designer leakage.** Targets were known in advance; variables, tables and grid ranges were chosen with the answers in mind. The hold-out scores do not support any claim about how Ramanujan worked.
2. **Small hold-out.** Five targets. No statistical statement about hit rates is possible.
3. **Internal pre-registration.** Pass marks were fixed in the project record, not in a public registry. H3′ itself was proposed after seeing stage-4 results; only its historically restricted re-run had a prior pass mark.
4. **Numerical tests are not proofs.** The modularity tests of Section 4.6 are numerical. Irrationality of a growth exponent is not proved.
5. **Polynomial-coefficient combinations are not ruled out.** Failing the cusp test excludes a single (mock) modular form times a power of $q$. It does not exclude a combination, with polynomial coefficients in $q$, of modular objects outside the family that was searched.
6. **Four series untested.** A24, A30, A31 and A37 show no exponential growth at any root of unity examined.
7. **Literature coverage.** Of the 84 series not identified with a published object, 73 were **not searched** individually; for 11 a direct query of one source, read in part, returned nothing. "Not found" is not "new" in either case.
8. **Unread sources.** Several sources were used only through secondary references or abstracts; each is marked [CITATION NEEDED] in the reference list. In particular the statement that all 24 residual identities are known rests partly on reductions by standard transformations, not on locating each identity in print.
9. **Weber completion.** The claim that the additional modular relations are predictable from classical theory is stated without a verified reference [CITATION NEEDED].
10. **Single designer, AI-assisted code.** The programs were written with an AI system used as a tool and have not been independently audited. Hand feasibility of the H2 computations has not been measured [TODO: RESULT].

---

## 8 Conclusion

Hypotheses about how Ramanujan found his formulas can be turned into programs and scored. One of them, structural constraints with exact relation detection, regenerates four of five held-out formulas and 29 of 36 known rational series for $1/\pi$. That is a result about what a small frozen search space can produce. It is not a result about Ramanujan, because the space was designed by someone who knew the answers.

The attempts to explain the mock theta functions by a generator failed their pass marks, and the audit of every by-product found nothing new. We report these failures in full because they are the informative part: a single operation can be strongly associated with a class of objects without generating it, and recall is easy to buy with candidates.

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

[7] G. E. Andrews. How Ramanujan may have discovered the mock theta functions. [CITATION NEEDED: venue, volume, year. Abstract and talk slides only.]

[8] M. Vlasenko, S. Zwegers. Nahm's conjecture: asymptotic computations and counterexamples. arXiv:1104.4008. [Excerpt only.]

[9] E. T. Mortenson, A. Sahu. Expressing $q$-series in terms of building blocks of Hecke-type double-sums. arXiv:2208.00796. [Read in part.]

[10] A. E. Patkowski. On some new Bailey pairs and new expansions for some mock theta functions. arXiv:1502.02470. [Excerpt only: eq. (4.6).]

[11] A. Dhar, A. Goswami, R. Li. Separable integer partition classes and Slater's list – II. arXiv:2606.27702. [Read through a text-extraction tool.]

[12] S. Ramanujan. Modular equations and approximations to $\pi$. Quart. J. Math. XLV (1914), 350–372. [Read in an online transcription; volume and pages as recorded in the project report. CITATION NEEDED: confirm against the journal.]

[13] G. E. Andrews. $q$-orthogonal polynomials, Rogers–Ramanujan identities, and mock theta functions. Proc. Steklov Inst. Math. 276 (2012), 21–32. [NOT read; details as recorded in the project report; used through [9]. CITATION NEEDED.]

[14] L. J. Slater. Further identities of the Rogers–Ramanujan type. Proc. London Math. Soc. 54 (1952), 147–167. [NOT read; identity numbers taken from [1]; details as recorded in the project report. CITATION NEEDED.]

[15] B. Gordon, R. J. McIntosh. Some eighth order mock theta functions. J. London Math. Soc. (2000). [NOT read. Existence, year and the eight functions confirmed through secondary sources only. CITATION NEEDED: volume, pages, and the statement about sign changes.]

[16] S. P. Zwegers. Mock $\vartheta$-functions and real analytic modular forms. Contemp. Math. 291 (2001), 269–277. [NOT read; entry seen in the reference list of [6].]

**Cited in the text without a verified reference — all [CITATION NEEDED]:** the Namagiri anecdote; the printed source of Ramanujan's 1920 letter; Ramanujan's papers on partition congruences and on highly composite numbers; Zagier on Nahm's conjecture; the Lovejoy–Osburn Bailey-chain papers; Weber's *Lehrbuch der Algebra*; any conjecture-generating system named in §2.

---

## Verification Checklist (for the author; not part of the 8 pages)

### (a) Numbers taken from the supplied list, with the file each was checked against

| Number | Checked against |
|---|---|
| Hold-out H1 = 2/5 (+1 brute force), H2 = 4/5, H3 = 1/5 | `docs/REPORT.md` §2; `README.md` |
| Degrees 11, 23, 31, 47, 71; none for 13, 17, 19, 29 | `docs/REPORT.md` §4, §6; `ramanujan_hypotheses_log.txt` |
| 246 candidates → 2 products | `docs/REPORT.md` §4 |
| 16/16 + 13 = 29 of 36; none new | `docs/REPORT.md` §2; `REPORT_pi_extras.md` |
| $\ell$ = 5, 7 correct; 13 False; 11 abstains | `docs/REPORT.md` §4 |
| 104 record-setters; 18 superior | `ramanujan_hypotheses_log.txt` lines 159, 161 |
| 330,708 patterns; 5 accepted; 1 false; the four true congruences | `ramanujan_hypotheses_log.txt` line 5; `docs/REPORT.md` §2, §7 |
| 24,990 → 22,371; 411 identities; 192 series; 1 rejected; 24 residual | `docs/REPORT.md` §5 |
| Positive control 34/34 | `ramanujan_hecke_probe_log.txt` line 9; `README.md` |
| R1 to $q^{1500}$; 0 of 24 without a reduction | `ramanujan_r1_and_residuals_log.txt`; `REPORT_tasks_1-3.md` |
| H3′: 6/17, 61 candidates, pass mark ≥12 and ≤25 | `ramanujan_h3prime_pre1920_log.txt` lines 8–12 |
| 14/29 vs 34/1,583 | `docs/REPORT.md` §5; percentages and ratio are arithmetic on these |
| Bivariate: 78 parents, 133, 15/17; 39 parents, 66, 13/17 | `ramanujan_bivariate_generator_log.txt` |
| Tightened: 99 and 51, verdicts unchanged | `ramanujan_bivariate_generator_tightened_log.txt` |
| 116: 30 (19 + 2 + 4 + 5), 2, 80 (36 + 44), 4; A34, 19 weightings; 86; 73 of 84 | `ramanujan_check_116_log.txt`; `REPORT_116.md` |
| Weber completion: degrees 13, 17, 19, 29, 79 | `ramanujan_h2_weber_log.txt`; `REPORT_open_items.md` |

### (a′) Numbers in the draft that are NOT in the supplied list (taken from logs or reports; delete or confirm each)

- 20-case test set; 340 formulas in the base grammar; 2,211 integer-relation problems for the brute-force route; extrapolated limit 3.997 (`docs/REPORT.md` §2–3).
- 6,746,328,388,800 as the range of the highly composite table (`ramanujan_hypotheses_log.txt` line 159).
- $q^{400}$ for the two product recognitions; controls with $|c_2| < 10^{-63}$ (largest passing value in the log: $4.9\times10^{-64}$); failing series with $|c_2| \ge 10^{-3}$ (smallest failing value: $1.15\times10^{-3}$); 90-digit evaluation; roots of unity of order up to 16; "11 of 84" directly queried (`ramanujan_check_116_log.txt`, `REPORT_116.md`).
- "Roughly eight other candidates per target" in §5.5 is 118/15, arithmetic on the bivariate log (133 candidates, 15 of them targets).
- Names of the functions generated and missed in Table 2 and §5.5 (generator logs).

### (b) Claims marked [CITATION NEEDED]

Namagiri anecdote; printed source of the 1920 letter; Andrews [7] venue, year and argument; Gordon–McIntosh [15] and the sign-change statement; Lovejoy–Osburn Bailey-chain papers; Zagier on Nahm's conjecture; conjecture-generating systems; the "gap" statement in §2; Weber; bibliographic details of [12]–[14]; instance counts behind the remark in §5.3; Ramanujan's partition and highly-composite papers.

### (c) Full-text checks needed before submission

1. Read Andrews [7] and state its actual proposal in §2.
2. Read Gordon–McIntosh [15]; confirm or delete the sign-change sentence.
3. Read Slater [14] and confirm the numbers (38), (39), (59)–(61) against the original.
4. Read Andrews [13] directly.
5. Confirm Guillera's count of 36 convergent rational series and the row for each of the 13 series against the published version of [5].
6. Search the 73 unsearched series, or keep limitation 7 as written.
7. Find a reference for the predictability of the Weber-variable relations, or keep limitation 9.
8. Run a literature search on executable, hold-out-scored models of mathematical discovery before keeping the "gap" paragraph.

### (d) Discrepancies and judgement calls found while drafting

1. **Positive control.** The log and `README.md` say 34 of 34. The prose of `docs/REPORT.md` §5 says "all 32 classical named functions". The draft uses 34/34 (the log). Reconcile the report.
2. **Subjective credences.** "About 15%" and "above 80%" are in the supplied list but in none of the reports or logs on disk; `docs/REPORT.md` §7 still shows 50% for H3′. The draft presents them as the author's judgements. Record where they were first stated.
3. **"All 24 are known."** The reports say that none of R1–R24 lacks a reduction or proof path, and that several full-text checks are outstanding. The draft says "not new" and "reduce to published identities or follow from standard transformations", which is what the logs support.
4. **"Verified to $q^{579}$."** True for 28 of the 30 reductions; the two product recognitions are checked to $q^{400}$. The draft says so.
5. **"Cannot find new identities."** The outline asked for this conclusion. Nothing here proves impossibility, so the draft says the grammar *did not* yield anything new in this study.
6. **Superseded text in the repository.** `docs/REPORT.md` still describes 16 "indefinite-type" residual identities as of unchecked novelty and gives H3′ 50%; `README.md` calls H3′ a headline result. Update both before citing the repository in a submission.
7. **Bivariate verdict.** The recall criterion (≥ 12) was met in every bivariate run; each failure is on the candidate cap alone. Table 2 states this per row.
8. **Size of $c_2$.** The supplied list says "$c_2 \sim 10^{-2}$". In the log the smallest failing value is $1.15\times10^{-3}$ and the largest is above $10^{3}$, so the draft says $|c_2| \ge 10^{-3}$. `REPORT_116.md` said the controls pass with $|c_2| < 10^{-64}$; the largest passing value is $4.9\times10^{-64}$, so the bound is $10^{-63}$. The report has been corrected.
