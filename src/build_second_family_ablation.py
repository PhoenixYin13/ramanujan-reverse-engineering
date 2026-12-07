import ast, hashlib
src = open("ramanujan_check_116.py").read()
sha = hashlib.sha256(src.encode()).hexdigest()
tree = ast.parse(src)
funcs = ["mono", "pstr", "wrap", "rel_text", "nullity", "solve", "combine", "find_relation", "mulb", "divb", "split_text", "beta_parts", "alphas", "shape",
         "apply_variant", "variant_text", "bailey_scan", "alpha_text"]
consts = ["SPLITS", "CONST", "KINDS", "VARIANTS"]
seg = {}
for node in tree.body:
    if isinstance(node, ast.FunctionDef) and node.name in funcs:
        seg[node.name] = ast.get_source_segment(src, node)
    if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name) and node.targets[0].id in consts:
        seg[node.targets[0].id] = ast.get_source_segment(src, node)
assert set(seg) == set(funcs) | set(consts), (set(funcs) | set(consts)) - set(seg)
order = ["mono", "pstr", "wrap", "rel_text", "nullity", "solve", "combine", "find_relation", "mulb", "divb", "SPLITS", "split_text", "beta_parts", "alphas", "shape",
         "CONST", "KINDS", "VARIANTS", "apply_variant", "variant_text", "bailey_scan", "alpha_text"]
copied = "\n\n\n".join(seg[n] for n in order)
head = '''#!/usr/bin/env python3
"""
ramanujan_second_family_ablation.py  --  Task 3 of the second-family validation: the ablation declared in Section 10
of PRE_REG_TASK2.md.

    pipeline WITH the cusp test:     grammar -> B1 triage (stage1, classes P and M) -> cusp filter (verdict PASS)
    pipeline WITHOUT the cusp test:  grammar -> B1 triage (stage1, classes P and M)

ABLATION RESULT (Section 10, as written): the number of scored candidates outside the hold-out that the triage accepts
and the cusp filter rejects.  The trivial number with no filter at all (scored candidates minus 30) is reported beside it.

Readings fixed before this script was run for the first time (PRE_REG_TASK2.md itself is not touched):
  * "rejects" means verdict FAIL or RULED OUT.  NOT TESTABLE means the filter neither accepts nor rejects (the wording of
    the Task 1 report); candidates that the triage accepts and on which the filter abstains are counted separately and
    reported beside the ablation result.
  * The cusp filter is executed again, on every expression that the triage accepts, with the functions of
    ramanujan_second_family.py; each verdict is compared with the registered Task 1 verdict.
  * Survivors that are not rejected (triage accepts, outside the hold-out, verdict NOT TESTABLE) are listed with their
    exact series and examined in two exact steps:
      (1) reduction: p0(q) U = p1(q) K1 + p2(q) K2 (+ p3 K3) + r(q) with K_i among the known members of the same arm and
          base (the hold-out members and sigma(q^d)), degrees <= 12, verified on the coefficients q^45 .. q^579;
      (2) for those not reduced, the Bailey inverse alpha_n (19 splittings, 75 normalisations, n <= 8), because a proof
          by Bailey pairs needs alpha_n in closed form.
    Nothing is looked for among candidates that the filter rejected.

The block between the two marker lines is copied verbatim, by program, from ramanujan_check_116.py
(SHA-256 %s).

Pure Python standard library.   Usage:  python3 ramanujan_second_family_ablation.py
Needs, in the same directory: ramanujan_second_family.py, ramanujan_hypotheses.py, PRE_REG_TASK2.md and
ramanujan_second_family_results.txt (the registered Task 1 results).
"""
import hashlib, os, sys, time
from decimal import Decimal as Dm, getcontext
from fractions import Fraction
from itertools import combinations
from math import gcd
import ramanujan_hypotheses as R
import ramanujan_second_family as SF

NV = 600
HI = NV - 20
DMAX, R0 = 12, 45
PR = (1 << 61) - 1
NSB, NB = 420, 8

# ======================================================================= copied verbatim from ramanujan_check_116.py
''' % sha
tail = r'''
# =================================================================================================== end of copied block

LOGFILE, RESFILE, TASK1_RES = "ramanujan_second_family_ablation_log.txt", "ramanujan_second_family_ablation_results.txt", "ramanujan_second_family_results.txt"
LOG = None


def log(msg=""):
    line = "%s  %s" % (time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), msg)
    print(line, flush=True)
    LOG.write(line + "\n")
    LOG.flush()


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def known_members(c):
    """known members of the same arm and base: the hold-out members and, in arm M, sigma(q^d)"""
    s, d = c[0], c[1]
    H = SF.holdout()
    out = [(k, H[k]) for k in sorted(H) if k[0] == s and k[1] == d and k != c]
    if s < 0 and (s, d, d, d) != c:
        out.append(((s, d, d, d), "sigma(q^%d), Andrews-Dyson-Hickerson (known, not in the hold-out)" % d))
    return out


def main():
    global LOG
    LOG = open(LOGFILE, "a")
    log("=" * 100)
    log("START  Task 3 ablation  python %s  pid %d" % (sys.version.split()[0], os.getpid()))
    for f in ("PRE_REG_TASK2.md", __file__, "ramanujan_second_family.py", "ramanujan_hypotheses.py", TASK1_RES):
        log("sha256 %s  %s" % (sha(f), os.path.basename(f)))
    log("parameters: 480 expressions; hold-out 30; triage = stage1 (N = %d), classes P and M; cusp filter = cusp_filter of ramanujan_second_family.py; "
        "'rejects' = FAIL or RULED OUT; reduction degrees <= %d, checked on q^%d..q^%d; Bailey inverse n <= %d, %d splittings, %d normalisations"
        % (R.N, DMAX, R0, HI - 1, NB, len(SPLITS), len(VARIANTS)))
    G, H = SF.grammar(), SF.holdout()
    reg = {}
    for l in open(TASK1_RES):
        if not l.startswith("#"):
            p = [x.strip() for x in l.split(" | ")]
            reg[tuple(int(x) for x in p[0].split())] = p[4]
    if len(G) != 480 or len(H) != 30 or set(reg) != set(G):
        log("STOP: grammar, hold-out or Task 1 results do not match")
        return 2
    PI50, PI90 = SF.pis()

    t0 = time.time()
    rows = {}
    t_tri = t_cusp = 0.0
    for i, c in enumerate(G, 1):
        t1 = time.time()
        expr = SF.expr_of(c)
        U = SF.gseries(expr, NV)
        deg = all(x == 0 for x in U[41:])
        cls = R.stage1(U[:R.N + 1])[0]
        t_tri += time.time() - t1
        verdict = "-"
        if cls in ("P", "M") and not deg:
            t2 = time.time()
            verdict = SF.cusp_filter(expr, PI50, PI90)[0]
            t_cusp += time.time() - t2
        rows[c] = (deg, cls, verdict)
        log("%3d/480  %s  %-50s triage %-2s %-9s cusp %-12s registered %-12s %s" % (i, "P" if c[0] > 0 else "M", SF.text_of(c), cls,
            "accepts" if cls in ("P", "M") else "rejects", verdict, reg[c], H.get(c, "")))
    t_with = time.time() - t0
    scored = [c for c in G if not rows[c][0]]
    tri = [c for c in scored if rows[c][1] in ("P", "M")]
    mism = [c for c in tri if rows[c][2] != reg[c]]

    log("-" * 100)
    log("FINAL COUNTS   (expressions %d; degenerate, excluded %d; scored %d; hold-out %d)" % (len(G), len(G) - len(scored), len(scored), len(H)))
    log("cusp verdicts recomputed here for the %d triage-accepted expressions: %d differ from the registered Task 1 verdicts" % (len(tri), len(mism)))
    wo_R = sum(1 for c in tri if c in H)
    wo_F = len(tri) - wo_R
    wi = [c for c in tri if rows[c][2] == "PASS"]
    wi_R = sum(1 for c in wi if c in H)
    wi_F = len(wi) - wi_R
    log("pipeline WITHOUT the cusp test (grammar -> triage):               accepted %3d;  R = %d of 30;  F = %3d;  precision %.3f;  recall %.3f;  wall-clock %.1f s"
        % (len(tri), wo_R, wo_F, wo_R / len(tri) if tri else 0, wo_R / 30, t_tri))
    log("pipeline WITH the cusp test    (grammar -> triage -> cusp filter): accepted %3d;  R = %d of 30;  F = %3d;  precision %s;  recall %.3f;  wall-clock %.1f s  (triage %.1f s + cusp filter %.1f s)"
        % (len(wi), wi_R, wi_F, ("%.3f" % (wi_R / len(wi))) if wi else "undefined", wi_R / 30, t_with, t_tri, t_cusp))
    out = [c for c in tri if c not in H]
    rej = [c for c in out if rows[c][2] in ("FAIL", "RULED OUT")]
    absn = [c for c in out if rows[c][2] == "NOT TESTABLE"]
    pas = [c for c in out if rows[c][2] == "PASS"]
    log("ABLATION RESULT (Section 10): scored candidates outside the hold-out that the triage accepts and the cusp filter rejects: %d   (FAIL %d, RULED OUT %d)"
        % (len(rej), sum(1 for c in rej if rows[c][2] == "FAIL"), sum(1 for c in rej if rows[c][2] == "RULED OUT")))
    log("beside it:  triage accepts, outside the hold-out, cusp filter abstains (NOT TESTABLE): %d;   triage accepts, outside the hold-out, cusp filter PASS: %d" % (len(absn), len(pas)))
    log("beside it:  trivial number with no filter at all (scored candidates minus 30): %d" % (len(scored) - 30))
    log("hold-out members that the triage itself rejects: %d  %s" % (30 - wo_R, [c for c in H if c not in tri]))
    for s, arm in ((1, "P"), (-1, "M")):
        for d in (1, 2, 3, 4):
            sub = [c for c in scored if c[0] == s and c[1] == d]
            log("    arm %s, d = %d:  scored %d;  triage accepts %d (hold-out %d, others %d);  of the others: rejected by the cusp filter %d, NOT TESTABLE %d, PASS %d"
                % (arm, d, len(sub), sum(1 for c in sub if c in tri), sum(1 for c in sub if c in tri and c in H), sum(1 for c in sub if c in out),
                   sum(1 for c in sub if c in rej), sum(1 for c in sub if c in absn), sum(1 for c in sub if c in pas)))
    log("triage classes over the scored expressions: %s" % ", ".join("%s %d" % (k, sum(1 for c in scored if rows[c][1] == k)) for k in ("P", "T0", "M", "J")))

    log("-" * 100)
    log("SURVIVORS THAT THE FILTER DOES NOT REJECT: triage accepts, outside the hold-out, verdict NOT TESTABLE or PASS: %d" % (len(absn) + len(pas)))
    ser = {}
    def series(c):
        if c not in ser:
            ser[c] = SF.gseries(SF.expr_of(c), NV)
        return ser[c]
    nred = nshort = 0
    notes = {}
    for c in absn + pas:
        U = series(c)
        cands = [{"V": series(k), "kind": "known", "name": nm, "c": k} for k, nm in known_members(c)]
        res = find_relation(U, cands) if cands else None
        if res:
            used, polys, rem = res
            nred += 1
            notes[c] = "REDUCED: " + rel_text(polys, rem) + ";  " + ";  ".join("M%d = %s" % (j, x["name"]) for j, x in enumerate(used, 1))
        else:
            tested, hits = bailey_scan(SF.expr_of(c))
            if hits:
                nshort += 1
                sp, var, shapes, polys = hits[0]
                notes[c] = "not reduced;  SHORT alpha_n [%s] for %s; terms n = 1..%d: %s; alpha_1 = %s; alpha_2 = %s" % (
                    split_text(sp), variant_text(var), NB, [x[0] for x in shapes], alpha_text(*polys[0]), alpha_text(*polys[1]))
            else:
                notes[c] = "not reduced;  Bailey inverse: no short alpha_n in %d splittings -> no closed-form pair, no proof found" % tested
        log("  %s  %-48s class %-2s  %s" % (c, SF.text_of(c), rows[c][1], notes[c]))
    log("of these %d survivors: reduced exactly to known members %d;  not reduced %d, of which with a short Bailey inverse %d"
        % (len(absn) + len(pas), nred, len(absn) + len(pas) - nred, nshort))
    with open(RESFILE, "w") as f:
        f.write("# s d a b | series | hold-out | scored | triage class | triage accepts | cusp verdict (this run) | registered verdict (Task 1) | note\n")
        for c in G:
            f.write("%d %d %d %d | %s | %s | %s | %s | %s | %s | %s | %s\n" % (c + (SF.text_of(c), H.get(c, "-"), "no (degenerate)" if rows[c][0] else "yes", rows[c][1],
                    "yes" if c in tri else "no", rows[c][2], reg[c], notes.get(c, ""))))
    log("total wall-clock %.0f s;  results written to %s" % (time.time() - t0, RESFILE))
    return 0


if __name__ == "__main__":
    sys.exit(main())
'''
open("ramanujan_second_family_ablation.py", "w").write(head + copied + "\n\n" + tail)
ast.parse(open("ramanujan_second_family_ablation.py").read())
print("built ablation script; copied %d items; source sha %s" % (len(order), sha[:16]))
