# Ramanujan Reverse Engineering

**Can Ramanujan's formula discovery be written down as a runnable procedure?**

This repo turns that question into code. Three hypotheses are implemented as blind simulators — they never see their targets — and scored on 5 held-out Ramanujan formulas.

No mysticism. No black-box model. Pure standard-library Python, with every number reproducible from the scripts in `src/`.

## Results at a glance

| Simulator | Idea | Hold-out (5 formulas) |
|---|---|---|
| **H1** | Table patterns + analogy | 2/5 (+1 by brute force only) |
| **H2** | Structural constraints + exact integer relations | **4/5** |
| **H3** | Eulerian grammar + triage | 1/5 |
| **H3′** | Sign-flip neighbours of product identities | **14/29 out-of-sample, vs 2.1% baseline** |

The headline result is **H3′**. Take a known sum = product identity, flip the sign inside its Pochhammer symbols — `(1 − q^k)` → `(1 + q^k)` — and keep only the neighbours whose coefficients do not explode. On 10,556 unseen series, that simple rule finds deep indefinite-theta structure at **48.3% (14/29)**, against **2.1% (34/1583)** for other series: ~22× enrichment.

H2 is the strongest overall simulator: it generates **16/16** of Ramanujan's 1914 rational 1/π series, plus 13 additional valid series not in that paper.

## Quickstart

```bash
# No dependencies. Python 3.11+.
python3 src/ramanujan_checks.py        # verification pipeline, ~17 s
python3 src/ramanujan_hypotheses.py    # main run: H1 / H2 / H3, ~8 min on this machine
python3 src/ramanujan_hecke_probe.py   # stage 4 + H3' test, same directory as above
```

## What this is

- A **method paper in code**: a frozen search space, a hold-out test, countable false positives, and a positive control.
- The positive control is strict: the stage-4 probe re-finds **34/34** labelled mock-theta functions expressible in its grammar, none missed.
- The same probe leaves **24 residual identities, R1–R24**, exact to q^600, with no labelled match. Their novelty is **not established** — see `docs/REPORT.md`.

## What this is not

This does **not** prove Ramanujan used these procedures.

The 5 hold-out targets were known in advance, and the variables (P, Q, R), signature tables, and grid ranges were chosen with the answers in mind. That is designer leakage, stated up front in `docs/REPORT.md`.

What survives that caveat:

1. **Zero-free-parameter censuses** — e.g. in the quartic theory, the N ≤ 1000 with integral 1/X are exactly N = 5, 6, 9, 10, 13, 18, 22, 25, 37, 58, matching his (35)–(44) one-to-one.
2. **Reproduced errors** — the 1/θ₄ integer claim first fails at n = 20; the 24λ ≡ 1 conjecture first fails at λ = 243; the miner's false positive p(23n+12) ≡ 0 (mod 11) has 9 table instances, more than he gave for mod 49, 121, or 125 — yet he never published it.
3. **Frozen thresholds classify unknown objects** — 7 mock-theta series the author did not know were in the grammar all landed in class M.

Calibrated confidence that the program (or a close variant) was his actual mechanism: H2 65%, H1 25% as a general mechanism, H3 25%, H3′ 50%.

## Repo map

```
src/
  ramanujan_checks.py        # 60-digit verification, LLL, mock-theta sieve
  ramanujan_hypotheses.py    # H1 / H2 / H3 blind simulators (1,757 lines)
  ramanujan_hecke_probe.py   # stage 4 lookup + H3' test (590 lines)
  ramanujan_second_sieve.py  # second sieve for the 60 unnamed class-M members
docs/
  REPORT.md                  # full report: evidence, hold-out table, confidence, open problems
logs/
  ramanujan_hypotheses_log.txt
  ramanujan_hecke_probe_log.txt
  verification_*.txt         # independent re-run, 2026-12-06 (see below)
```

The 4 code/log PDFs from the original run are not in this snapshot (binary upload limit); they will be added to `docs/` separately.

## Reproducibility

Independently re-run on 2026-12-06, from the `.py` files in this repo:

- `ramanujan_hypotheses.py`: exit 0. Hold-out **H1 = 2 (+1), H2 = 4, H3 = 1** — identical to the original log. Only timings differ (494 s here vs 236 s claimed; slower machine).
- `ramanujan_hecke_probe.py`: exit 0. **192 series, 411 identities to q^600, 34/34 re-found, 24 residuals, H3′ 14/29 vs 34/1583** — identical.
- `ramanujan_checks.py`: exit 0, ~17 s.

Logs: `logs/verification_hypotheses_2026-12-06.txt`, `logs/verification_hecke_probe_2026-12-06.txt`.

## Next steps

- [ ] Literature check for R1–R24 and the 13 extra 1/π series.
- [ ] Blind-designer experiment: a fresh agent/model gets only Carr-level formulas and tables, and must choose its own variables and grids. Pass: ≥8/16 rational series, ≤2× the candidate count.
- [ ] Re-run H3′ using only identities Ramanujan demonstrably had before 1920. A single-pair sign-flip precedent already exists (Andrews 2012, (1.14) vs Slater (39)); the novelty claim here is the **systematised sieve**, not the flip itself.

## Citation

Cite the commit, not the PDFs alone. This repository is the timestamped record of the work.

## License

MIT. See `LICENSE`.
