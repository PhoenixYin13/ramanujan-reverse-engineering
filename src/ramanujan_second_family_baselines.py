#!/usr/bin/env python3
"""
ramanujan_second_family_baselines.py  --  Task 2 of the second-family validation: the two baselines declared in
Section 10 of PRE_REG_TASK2.md, on the same 480 expressions and the same 30-member hold-out as Task 1.

    B1  the frozen stage-1 triage of the first study: stage1() of ramanujan_hypotheses.py, called unchanged on the
        coefficients q^0..q^400 of the series; accepted classes: P and M
    B2  exact periodic-product recognition (Section 6 of the pre-registration): the series divided by its constant
        term is an infinite product with periodic exponents, period <= 150, checked to q^400

Equal budget: every method evaluates the same 480 expressions and has the wall-clock of the Task 1 run, 111 s, as
its time limit, series expansion included.  An expression not evaluated when the limit is reached is not accepted.
The cusp filter itself is not re-run here: its verdicts and its 111 s are those of the registered Task 1 run, read
from ramanujan_second_family_results.txt.

Readings fixed before this script was run for the first time (PRE_REG_TASK2.md itself is not touched):
  * B1 gets the raw series, with no normalisation; the symmetry flag that stage1 returns for class P is recorded and
    is NOT used for acceptance, because Section 10 says "accepting classes P and M".
  * B2 is the PRODUCT label of Section 6 as it stands.  Products that are not modular count as false positives.
  * Scored expressions are the same 476 as in Task 1 (the 4 constant series are excluded for every method).
  * Precision = R / (R + F), recall = R / 30, R = accepted hold-out members, F = accepted scored expressions outside
    the hold-out.

Pure Python standard library.   Usage:  python3 ramanujan_second_family_baselines.py
Needs, in the same directory: ramanujan_second_family.py, ramanujan_hypotheses.py, PRE_REG_TASK2.md and
ramanujan_second_family_results.txt (the registered Task 1 results).
"""
import hashlib, os, sys, time
import ramanujan_hypotheses as R
import ramanujan_second_family as SF

LOGFILE, RESFILE = "ramanujan_second_family_baselines_log.txt", "ramanujan_second_family_baselines_results.txt"
TASK1_RES, TIME_LIMIT = "ramanujan_second_family_results.txt", 111.0
LOG = None


def log(msg=""):
    line = "%s  %s" % (time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), msg)
    print(line, flush=True)
    LOG.write(line + "\n")
    LOG.flush()


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def compact(cands):
    """exact list of series in the notation (s; d): (a, b), ...   --   U = sum q^((a n^2 + b n)/2) / (s q^d; q^d)_n"""
    out = []
    for s in (1, -1):
        for d in (1, 2, 3, 4):
            sub = sorted((c[2], c[3]) for c in cands if c[0] == s and c[1] == d)
            if sub:
                out.append("(%s; q^%d): %s" % ("+" if s > 0 else "-", d, " ".join("(%d,%d)" % x for x in sub)))
    return out


def score(name, acc, scored, H, wall, extra=""):
    Rr = sum(1 for c in acc if c in H)
    F = len(acc) - Rr
    log("%s:  accepted %d;  R = %d of %d;  F = %d;  precision %s;  recall %.3f;  wall-clock %.1f s%s"
        % (name, len(acc), Rr, len(H), F, ("%.3f" % (Rr / len(acc))) if acc else "undefined", Rr / len(H), wall, extra))
    for s, arm in ((1, "P"), (-1, "M")):
        for d in (1, 2, 3, 4):
            sub = [c for c in scored if c[0] == s and c[1] == d]
            log("    arm %s, d = %d:  scored %d;  accepted %d;  hold-out %d, of which accepted %d;  outside the hold-out accepted %d"
                % (arm, d, len(sub), sum(1 for c in sub if c in acc), sum(1 for c in sub if c in H),
                   sum(1 for c in sub if c in H and c in acc), sum(1 for c in sub if c not in H and c in acc)))
    miss = [c for c in H if c not in acc]
    log("    hold-out members NOT accepted (%d): %s" % (len(miss), "; ".join(compact(miss)) or "none"))
    fp = [c for c in acc if c not in H]
    log("    accepted outside the hold-out (%d):" % len(fp))
    for x in compact(fp):
        log("        " + x)
    log("    accepted hold-out members (%d):" % Rr)
    for x in compact([c for c in acc if c in H]):
        log("        " + x)
    return Rr, F


def main():
    global LOG
    LOG = open(LOGFILE, "a")
    log("=" * 100)
    log("START  Task 2 baselines  python %s  pid %d" % (sys.version.split()[0], os.getpid()))
    for f in ("PRE_REG_TASK2.md", __file__, "ramanujan_second_family.py", "ramanujan_hypotheses.py", TASK1_RES):
        log("sha256 %s  %s" % (sha(f), os.path.basename(f)))
    log("parameters: 480 expressions of the Task 1 grammar; hold-out 30; time limit %.0f s per method; B1 = stage1 (N = %d), classes P and M; "
        "B2 = product_form (period <= 150, q^400) on U / U[0]" % (TIME_LIMIT, R.N))
    G, H = SF.grammar(), SF.holdout()
    cusp = {}
    for l in open(TASK1_RES):
        if not l.startswith("#"):
            p = [x.strip() for x in l.split(" | ")]
            cusp[tuple(int(x) for x in p[0].split())] = p[4]
    if len(G) != 480 or len(H) != 30 or set(cusp) != set(G):
        log("STOP: grammar, hold-out or Task 1 results do not match")
        return 2

    log("B1: stage-1 triage")
    t0 = time.time()
    b1, deg = {}, {}
    for c in G:
        if time.time() - t0 > TIME_LIMIT:
            b1[c] = ("NOT EVALUATED", None)
            continue
        U = SF.gseries(SF.expr_of(c), SF.NV)
        deg[c] = all(x == 0 for x in U[41:])
        try:
            b1[c] = R.stage1(U[:R.N + 1])
        except Exception as ex:
            b1[c] = ("ERROR", repr(ex))
    t_b1 = time.time() - t0
    log("B1 done: %d evaluated in %.1f s" % (sum(1 for v in b1.values() if v[0] != "NOT EVALUATED"), t_b1))

    log("B2: exact periodic-product recognition")
    t0 = time.time()
    b2 = {}
    for c in G:
        if time.time() - t0 > TIME_LIMIT:
            b2[c] = "NOT EVALUATED"
            continue
        U = SF.gseries(SF.expr_of(c), SF.NV)
        d_, prod = SF.exact_labels(U)
        deg[c] = d_
        b2[c] = ("product(period %d)" % prod[0]) if prod else "not a product"
    t_b2 = time.time() - t0
    log("B2 done: %d evaluated in %.1f s" % (sum(1 for v in b2.values() if v != "NOT EVALUATED"), t_b2))

    scored = [c for c in G if not deg[c]]
    log("-" * 100)
    log("FINAL COUNTS   (expressions %d; degenerate, excluded %d; scored %d; hold-out %d)" % (len(G), len(G) - len(scored), len(scored), len(H)))
    accC = [c for c in scored if cusp[c] == "PASS"]
    acc1 = [c for c in scored if b1[c][0] in ("P", "M")]
    acc2 = [c for c in scored if b2[c].startswith("product")]
    rC = score("CUSP FILTER (registered Task 1 run)", accC, scored, H, 111.0, "  [from the Task 1 log]")
    r1 = score("B1 (stage-1 triage, classes P and M)", acc1, scored, H, t_b1)
    r2 = score("B2 (exact periodic-product recognition)", acc2, scored, H, t_b2)
    log("B1 classes over the 476 scored expressions: %s" % ", ".join("%s %d" % (k, sum(1 for c in scored if b1[c][0] == k)) for k in ("P", "T0", "M", "J", "ERROR", "NOT EVALUATED")))
    log("B1 class P: symmetric exponents %d, asymmetric %d   (the flag is recorded, not used)" % (sum(1 for c in scored if b1[c][0] == "P" and b1[c][1]),
                                                                                                sum(1 for c in scored if b1[c][0] == "P" and not b1[c][1])))
    log("B1 class against the cusp verdict of Task 1 (scored expressions; hold-out members in brackets):")
    for k in ("P", "T0", "M", "J"):
        log("    class %-2s:  %s" % (k, ",  ".join("%s %d [%d]" % (v, sum(1 for c in scored if b1[c][0] == k and cusp[c] == v),
                                                                  sum(1 for c in scored if b1[c][0] == k and cusp[c] == v and c in H))
                                                  for v in ("PASS", "FAIL", "RULED OUT", "NOT TESTABLE"))))
    log("B2 against the cusp verdict of Task 1: products with PASS %d, FAIL %d, RULED OUT %d, NOT TESTABLE %d"
        % tuple(sum(1 for c in acc2 if cusp[c] == v) for v in ("PASS", "FAIL", "RULED OUT", "NOT TESTABLE")))
    log("accepted by a baseline, outside the hold-out, and NOT rejected by the cusp filter (verdict PASS or NOT TESTABLE):  B1 %d,  B2 %d"
        % (sum(1 for c in acc1 if c not in H and cusp[c] in ("PASS", "NOT TESTABLE")), sum(1 for c in acc2 if c not in H and cusp[c] in ("PASS", "NOT TESTABLE"))))
    log("SUMMARY  method | accepted | R | F | precision | recall | wall-clock")
    for nm, acc, (Rr, F), w in (("cusp filter", accC, rC, 111.0), ("B1 triage", acc1, r1, t_b1), ("B2 products", acc2, r2, t_b2)):
        log("SUMMARY  %-11s | %3d | %2d | %3d | %s | %.3f | %.1f s" % (nm, len(acc), Rr, F, ("%.3f" % (Rr / len(acc))) if acc else "undef", Rr / len(H), w))
    with open(RESFILE, "w") as f:
        f.write("# s d a b | series | hold-out | scored | cusp verdict (Task 1) | B1 class | B1 info | B1 accepts | B2 label | B2 accepts\n")
        for c in G:
            f.write("%d %d %d %d | %s | %s | %s | %s | %s | %s | %s | %s | %s\n" % (c + (SF.text_of(c), H.get(c, "-"), "no (degenerate)" if deg[c] else "yes", cusp[c],
                    b1[c][0], b1[c][1], "yes" if c in acc1 else "no", b2[c], "yes" if c in acc2 else "no")))
    log("results written to %s" % RESFILE)
    return 0


if __name__ == "__main__":
    sys.exit(main())
