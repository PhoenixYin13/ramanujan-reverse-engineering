# Ramanujan Reverse Engineering

**Can Ramanujan's formula discovery be written down as a runnable procedure?**

This repo turns that question into code. Three hypotheses are implemented as blind simulators — they never see their targets — and scored on 5 held-out Ramanujan formulas.

No mysticism. No black-box model. Pure standard-library Python, with every number reproducible from the scripts in `src/`.

## Results at a glance — final, 2026-12-07

| Simulator | Idea | Hold-out (5 formulas) |
|---|---|---|
| **H1** | Table patterns + analogy | 2/5 (+1 by brute force only) |
| **H2** | Structural constraints + exact integer relations | **4/5** |
| **H3** | Eulerian grammar + triage | 1/5 |
| **H3′** | Sign-flip neighbours of product identities | Pre-registered test **FAILED: 6/17**, 61 candidates |

**Bottom line: no new theorem. Nothing in this repo is claimed to be new.**

The program succeeds in the program sense, but not in the epistemological sense: the 5 hold-out targets were known in advance, and the variables, tables, and grid ranges were chosen with the answers in mind. That is designer leakage, stated up front in `docs/REPORT.md`.

H2 is the strongest simulator: it regenerates **29/36** convergent rational 1/π series in Guillera's table — 16/16 of Ramanujan's 1914 rational series, plus 13 additional — **all 29 are known, none is new**.

H3′ is a partial mechanism, not a generator. Out-of-sample, sign-flip neighbours land in class M at **48.3% (14/29)**, against **2.1% (34/1583)** for other series: ~22× enrichment. But the pre-registered pre-1920 test failed (6/17, 61 candidates), and sign-flip itself is not original — it is in Ramanujan's last letter, Bringmann–Ono, and Gordon–McIntosh. The narrow claim here is only that it was turned into a runnable, statistically validated sieve.

## What was checked after the main run — all known / all failed

- **R1–R24:** all 24 residuals are known. R1 = Slater (38) + (39), termwise, verified to q^1500. No new identity. See `docs/116/REPORT_116.md` for the method, and the Tasks 1–3 report.
- **13 extra 1/π series:** all in Guillera arXiv:1908.05123, Tables 1–2. None is new.
- **Bivariate generator:** pre-registered test FAILED. Main: 78 parents, 133 candidates, 15/17 FAIL. Tightened (one pre-declared k=0 flatness rule): 133 → 99 candidates, still 15/17 FAIL.
- **116 NOT REDUCED series:** final check, 2026-12-07. **No new theorem, none survives.** 30 are published objects in disguise (19 named mock theta / Slater products, 2 infinite products, 4 theta × partial theta, 5 two-term combinations), verified to q^579. G61/G02 are the only pair passing the mock-modularity cusp test, and they are known (M₂-rank, Lovejoy–Osburn). 80 fail a necessary condition for (mock) modularity (36 irrational growth exponent, 44 fail the all-orders cusp expansion). 4 could not be tested (A24, A30, A31, A37). Bailey proof attempt failed at the first step: for A34, 19 weightings, no closed-form Bailey-inverse α_n. Correction: "116 NOT REDUCED" should read **86** — the two-term rule missed 30 reductions. Full report: `docs/116/REPORT_116.md`.

## Quickstart

```bash
# No dependencies. Python 3.11+.
python3 src/ramanujan_checks.py        # verification pipeline, ~17 s
python3 src/ramanujan_hypotheses.py    # main run: H1 / H2 / H3, ~8 min on this machine
python3 src/ramanujan_hecke_probe.py   # stage 4 + H3' test, same directory as above
python3 src/ramanujan_check_116.py     # 116-series check, 237 s
```

## What this is

- A **method paper in code**: a frozen search space, a hold-out test, countable false positives, and a positive control — plus honest negative results.
- The positive control is strict: the stage-4 probe re-finds **34/34** labelled mock-theta functions expressible in its grammar, none missed.
- The same probe leaves **24 residual identities, R1–R24**, exact to q^600 — all now shown to be known.

## What this is not

This does **not** prove Ramanujan used these procedures, and it does **not** claim a new identity or theorem.

What survives the designer-leakage caveat:

1. **Zero-free-parameter censuses** — e.g. in the quartic theory, the N ≤ 1000 with integral 1/X are exactly N = 5, 6, 9, 10, 13, 18, 22, 25, 37, 58, matching his (35)–(44) one-to-one.
2. **Reproduced errors** — the 1/θ₄ integer claim first fails at n = 20; the 24λ ≡ 1 conjecture first fails at λ = 243; the miner's false positive p(23n+12) ≡ 0 (mod 11) has 9 table instances, more than he gave for mod 49, 121, or 125 — yet he never published it.
3. **Frozen thresholds classify unknown objects** — 7 mock-theta series the author did not know were in the grammar all landed in class M.

Calibrated confidence that the program (or a close variant) was his actual mechanism: H2 65%, H1 25% as a general mechanism, H3 25%, H3′ main mechanism ~15% (sign-flip was one operation he used: >80%).

## Repo map

```
src/
  ramanujan_checks.py        # 60-digit verification, LLL, mock-theta sieve
  ramanujan_hypotheses.py    # H1 / H2 / H3 blind simulators (1,757 lines)
  ramanujan_hecke_probe.py   # stage 4 lookup + H3' test (590 lines)
  ramanujan_second_sieve.py  # second sieve for the 60 unnamed class-M members
  ramanujan_check_116.py     # 116-series check (1,290 lines)
  make_report_116.py         # builds REPORT_116.md from the 116 log
  ramanujan_r1_and_residuals.py  # R1 proof + R1-R24 resolution
  ramanujan_bivariate_generator.py  # bivariate generator (FAILED 15/17)
  ramanujan_bivariate_generator_tightened.py  # tightened, still FAILED
  ramanujan_candidate_composition.py  # two-term composition check
  ramanujan_h3prime_pre1920.py  # H3' pre-1920 re-run (FAILED 6/17)
  ramanujan_h2_weber.py      # H2 Weber completion
  ramanujan_pi_extras_check.py  # 13 extra 1/pi values
  ramanujan_reduce_candidates.py  # open-items two-term reduction
docs/
  REPORT.md                  # full report: evidence, hold-out table, confidence, open problems
  tasks-1-3/
    REPORT_tasks_1-3.md      # R1 = Slater (38)+(39); R1-R24 all known; bivariate FAILED 15/17
  pi-extras/
    REPORT_pi_extras.md      # 13 extra 1/pi series: all FOUND in Guillera, none new; 29/36 total
  open-items/
    REPORT_open_items.md     # 118 NOT REDUCED (corrected to 86 by the 116 check); H2 Weber; tightening FAILED
  116/
    REPORT_116.md            # 116-series check: 30 found, 80 fail modularity, 4 untestable
    ramanujan_116_list.txt   # the 116 series in full
    ramanujan_116_status.txt # one status line per series
  ramanujan_hypotheses.pdf / ramanujan_hecke_probe.pdf (+ logs)
logs/
  ramanujan_hypotheses_log.txt
  ramanujan_hecke_probe_log.txt
  ramanujan_r1_and_residuals_log.txt
  ramanujan_bivariate_generator_log.txt
  ramanujan_bivariate_generator_tightened_log.txt
  ramanujan_candidate_composition_log.txt
  ramanujan_h3prime_pre1920_log.txt
  ramanujan_h2_weber_log.txt
  ramanujan_pi_extras_check_log.txt
  ramanujan_reduce_candidates_log.txt
  ramanujan_check_116_log.txt
  verification_*.txt         # independent re-run, 2026-12-06 (see below)
```

## Reproducibility

Independently re-run on 2026-12-06, from the `.py` files in this repo:

- `ramanujan_hypotheses.py`: exit 0. Hold-out **H1 = 2 (+1), H2 = 4, H3 = 1** — identical to the original log. Only timings differ (494 s here vs 236 s claimed; slower machine).
- `ramanujan_hecke_probe.py`: exit 0. **192 series, 411 identities to q^600, 34/34 re-found, 24 residuals, H3′ 14/29 vs 34/1583** — identical.
- `ramanujan_checks.py`: exit 0, ~17 s.

Logs: `logs/verification_hypotheses_2026-12-06.txt`, `logs/verification_hecke_probe_2026-12-06.txt`.

The 116 check was verified from its own log on 2026-12-07: 237 s, 30 reduced, 86 not reduced, 36 ruled out by irrational κ, 44 fail the cusp test, 2 pass (G61/G02, known), 4 not testable.

## Next steps

- [x] Literature check for R1–R24 and the 13 extra 1/π series — all known.
- [x] Re-run H3′ using only identities Ramanujan demonstrably had before 1920 — FAILED 6/17.
- [x] Bivariate generator retest — FAILED 15/17.
- [x] 116-series check — no surviving candidate.
- [ ] Workshop paper (8 pages, AI for Math): H2 as protagonist, failures included, conclusion program-yes / epistemology-no, no new theorem.
- [ ] Blind-designer experiment: a fresh agent/model gets only Carr-level formulas and tables, and must choose its own variables and grids. Pass: ≥8/16 rational series, ≤2× the candidate count.
- [ ] Future work (not a claim): use the cusp test as the generator's filter in place of flatness triage — it was the only test that separated G61 from the rest.

## Citation

Cite the commit, not the PDFs alone. This repository is the timestamped record of the work.

## License

MIT. See `LICENSE`.
