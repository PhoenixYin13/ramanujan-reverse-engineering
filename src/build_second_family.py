import ast, hashlib
src_path = "ramanujan_check_116.py"
src = open(src_path).read()
sha = hashlib.sha256(src.encode()).hexdigest()
tree = ast.parse(src)
want = ["dpi", "li2", "mirror_expr", "pos_forms", "growth", "as_rational", "eval_members", "fit_cusp", "roots", "lnabs_at", "other_cusp", "product_form"]
seg = {}
for node in tree.body:
    if isinstance(node, ast.FunctionDef) and node.name in want:
        seg[node.name] = ast.get_source_segment(src, node)
assert set(seg) == set(want), set(want) - set(seg)
copied = "\n\n\n".join(["ROOTS = {}"] + [seg[n] for n in want])
head = '''#!/usr/bin/env python3
"""
ramanujan_second_family.py  --  Task 1 of the method validation: the cusp-expansion filter of the 116-series check,
applied unchanged to a second family (Rogers-Ramanujan-type sums in base q^d and their sign-flipped companions).

    U(s, d, a, b) = sum_{n>=0} q^((a n^2 + b n)/2) / (s q^d; q^d)_n,   s = +-1, d = 1..4, a = 1..8, -a <= b <= 2a, b = a mod 2

Everything about the experiment (grammar, budget, filter parameters, hold-out, pass mark) is fixed in PRE_REG_TASK2.md,
which must exist before this script runs; its SHA-256 is written into the log.

Pure Python standard library.   Usage:
    python3 ramanujan_second_family.py              the registered run (writes ramanujan_second_family_log.txt and
                                                    ramanujan_second_family_results.txt)
    python3 ramanujan_second_family.py --selftest   two series OUTSIDE the grammar, to compare with the 116 log
    python3 ramanujan_second_family.py --dry-run    enumerate the grammar and the hold-out only; nothing is evaluated

The block between the two marker lines is copied verbatim, by program, from ramanujan_check_116.py
(SHA-256 %s).  Nothing in it was edited.
"""
import hashlib, os, sys, time, traceback
from decimal import Decimal as Dm, getcontext
from math import gcd

# ======================================================================= copied verbatim from ramanujan_check_116.py
''' % sha
new = r'''
# =================================================================================================== end of copied block

PREREG, LOGFILE, RESFILE = "PRE_REG_TASK2.md", "ramanujan_second_family_log.txt", "ramanujan_second_family_results.txt"
SRC_SHA = "%s"
NV = 600
BUDGET, R_MIN, F_MAX = 33, 27, 3
KS = (2, 3, 4, 6, 8, 5, 10, 12, 16)
LOG = None


def log(msg=""):
    line = "%%s  %%s" %% (time.strftime("%%Y-%%m-%%dT%%H:%%M:%%SZ", time.gmtime()), msg)
    print(line, flush=True)
    if LOG:
        LOG.write(line + "\n")
        LOG.flush()


def gseries(expr, N):
    """coefficients 0..N of sum_{n>=0} sg^n q^((a n^2 + b n)/2) prod (s q^c; q^d)_{n+off}^e   (exact integers)"""
    sg, a, b, syms = expr
    out = [0] * (N + 1)
    P = [0] * (N + 1)
    P[0] = 1

    def factor(s, k, e):
        for _ in range(abs(e)):
            if e > 0:
                for i in range(N, k - 1, -1):
                    P[i] -= s * P[i - k]
            else:
                for i in range(k, N + 1):
                    P[i] += s * P[i - k]

    for (s, c, d, off, e) in syms:
        for i in range(off):
            factor(s, c + d * i, e)
    n = 0
    while True:
        ex = (a * n * n + b * n) // 2
        if ex > N:
            break
        sign = -1 if (sg < 0 and n & 1) else 1
        for i in range(N + 1 - ex):
            if P[i]:
                out[i + ex] += sign * P[i]
        for (s, c, d, off, e) in syms:
            factor(s, c + d * (n + off), e)
        n += 1
    return out


def grammar():
    return [(s, d, a, b) for s in (1, -1) for d in (1, 2, 3, 4) for a in range(1, 9) for b in range(-a, 2 * a + 1, 2)]


def expr_of(c):
    s, d, a, b = c
    return (1, a, b, ((s, d, d, 0, -1),))


def text_of(c):
    s, d, a, b = c
    Q = "q" if d == 1 else "q^%%d" %% d
    return "sum q^((%%d n^2 %%s %%d n)/2) / (%%s%%s;%%s)_n" %% (a, "+" if b >= 0 else "-", abs(b), "" if s > 0 else "-", Q, Q)


def holdout():
    H = {}
    for d, ab in {1: [(2, 0), (2, 2), (1, 1), (1, -1)], 2: [(4, 0), (4, 4), (2, 0), (2, 2), (2, -2)],
                  3: [(6, 0), (6, 6), (3, 3), (3, -3)], 4: [(8, 0), (8, 8), (4, 0), (4, 4), (4, -4), (2, 0), (2, 4)]}.items():
        for a, b in ab:
            g1 = gcd(a, d)
            g2 = gcd(abs(b), 2 * d) if b else 2 * d
            H[(1, d, a, b)] = "Nahm (A, B) = (%%s, %%s) in base q^%%d" %% (
                "%%d" %% (a // g1) if d // g1 == 1 else "%%d/%%d" %% (a // g1, d // g1),
                "0" if b == 0 else ("%%d" %% (b // g2) if (2 * d) // g2 == 1 else "%%d/%%d" %% (b // g2, (2 * d) // g2)), d)
    for d in (1, 2, 3, 4):
        H[(-1, d, 2 * d, 0)] = "f0(q^%%d), fifth order" %% d
        H[(-1, d, 2 * d, 2 * d)] = "f1(q^%%d), fifth order" %% d
    H[(-1, 2, 2, 0)] = "phi(q), third order"
    H[(-1, 4, 4, 0)] = "phi(q^2), third order"
    return H


CONTROLS_116 = {(1, 1, 2, 0), (-1, 1, 2, 0), (-1, 2, 2, 0)}          # G(q), f0(q), phi(q): controls of the 116 run


def exact_labels(U):
    """(degenerate, product): exact, independent of the filter"""
    deg = all(x == 0 for x in U[41:])
    prod = None
    c0 = U[0]
    if c0 and all(x %% c0 == 0 for x in U[:401]):
        prod = product_form([x // c0 for x in U[:401]])
    return deg, prod


def cusp_filter(expr, PI50, PI90):
    """the filter of PRE_REG_TASK2.md, Section 4  ->  (verdict, [detail lines])"""
    det = []
    getcontext().prec = 50
    ks = []
    for cusp, E in pos_forms(expr):
        k, z = growth(E, PI50)
        if z is None:
            det.append("%%s: kappa = 0" %% cusp)
            continue
        r = as_rational(k)
        if r is None:
            det.append("%%s: kappa = %%s NOT RATIONAL" %% (cusp, str(k)[:24]))
            return "RULED OUT", det
        det.append("%%s: kappa = %%d/%%d" %% (cusp, r[0], r[1]))
        ks.append((cusp, E, r))
    getcontext().prec = 90
    passed = 0
    for cusp, E, r in ks:
        kq = Dm(r[0]) / Dm(r[1])
        T0 = max(Dm(400), 400 / (kq * PI90 * PI90))
        Ts = [T0 * (1 + Dm(i) / 8) for i in range(9)]
        offs = tuple(o for (s, c, d, o, e) in E[3])
        vals = [eval_members(E, offs, [0], (-1 / T).exp())[0] for T in Ts]
        Ls = [vals[i].ln() - kq * PI90 * PI90 * Ts[i] for i in range(9)]
        cf = fit_cusp(Ts, Ls)
        ok = abs(cf[3]) < Dm("1e-12") and abs(cf[4]) < Dm("1e-8")
        det.append("%%s [kappa known]: w = %%.4f c1 = %%.6f c2 = %%.3e c3 = %%.3e %%s" %% (cusp, cf[0], cf[2], cf[3], cf[4], "pass" if ok else "fail"))
        if not ok:
            return "FAIL", det
        passed += 1
    for k in KS:
        r = other_cusp(expr, k, PI90)
        if r is None:
            continue
        kp, w, c1, c2, c3 = r
        if kp <= 0 or abs(w) > 3:
            det.append("k = %%d: fit not meaningful, cusp not counted" %% k)
            continue
        rat = as_rational(kp, 2000, Dm("1e-12"))
        ok = abs(c2) < Dm("1e-8") and abs(c3) < Dm("1e-5")
        det.append("k = %%d: kappa = %%s w = %%.4f c1 = %%.6f c2 = %%.3e c3 = %%.3e %%s"
                   %% (k, ("%%d/%%d" %% rat) if rat else ("%%.12f" %% kp), w, c1, c2, c3, "pass" if ok else "fail"))
        if not ok:
            return "FAIL", det
        passed += 1
    return ("PASS" if passed else "NOT TESTABLE"), det


def pis():
    getcontext().prec = 50
    p50 = dpi()
    getcontext().prec = 90
    return p50, dpi()


def main():
    global LOG
    mode = sys.argv[1] if len(sys.argv) > 1 else "run"
    if not os.path.exists(PREREG):
        print("STOP: %%s not found. The pre-registration must exist before anything is run." %% PREREG)
        return 2
    LOG = open(LOGFILE, "a")
    t0 = time.time()
    log("=" * 100)
    log("START  mode = %%s  python %%s  pid %%d" %% (mode, sys.version.split()[0], os.getpid()))
    log("pre-registration %%s: sha256 %%s, mtime %%s" %% (PREREG, hashlib.sha256(open(PREREG, "rb").read()).hexdigest(),
                                                      time.strftime("%%Y-%%m-%%dT%%H:%%M:%%SZ", time.gmtime(os.path.getmtime(PREREG)))))
    log("this script: sha256 %%s;  filter functions copied from ramanujan_check_116.py sha256 %%s" %% (hashlib.sha256(open(__file__, "rb").read()).hexdigest(), SRC_SHA))
    log("parameters: grammar s in {+1,-1}, d = 1..4, a = 1..8, -a <= b <= 2a (b = a mod 2);  series to q^%%d;  budget %%d;  pass mark R >= %%d and F <= %%d" %% (NV, BUDGET, R_MIN, F_MAX))
    log("filter: STEP 5 kappa rational (q <= 3000, 1e-30, 50 digits);  STEP 6 |c2| < 1e-12, |c3| < 1e-8 (90 digits, T0 = max(400, 400/(kappa pi^2)));  "
        "STEP 7 k in %%s, growth probe >= 0.006, T0 <= 40000, |c2| < 1e-8, |c3| < 1e-5;  stop at the first failing cusp" %% (KS,))
    G, H = grammar(), holdout()
    log("grammar: %%d expressions;  hold-out: %%d members, all in the grammar: %%s" %% (len(G), len(H), all(c in set(G) for c in H)))
    if len(G) != 480 or len(H) != 30 or not all(c in set(G) for c in H):
        log("STOP: the grammar or the hold-out does not match the pre-registration")
        return 2
    if mode == "--dry-run":
        for c in sorted(H):
            log("  hold-out  %%s  %%-48s %%s" %% (c, text_of(c), H[c]))
        log("dry run only: nothing was evaluated")
        return 0
    PI50, PI90 = pis()
    if mode == "--selftest":
        log("SELFTEST on two series OUTSIDE the grammar (allowed by Section 9 of the pre-registration)")
        f3 = (1, 2, 0, ((-1, 1, 1, 0, -2),))
        log("  f(q), 3rd order: first coefficients %%s   (known: 1, 1, -2, 3, -3, 3, -5, 7, -6, 6)" %% gseries(f3, 9))
        v, det = cusp_filter(f3, PI50, PI90)
        log("  f(q), 3rd order: verdict %%s" %% v)
        for x in det:
            log("      " + x)
        a12 = (1, 2, 2, ((-1, 1, 2, 0, 1),))
        v, det = cusp_filter(a12, PI50, PI90)
        log("  A12 = sum q^(n^2+n) (-q;q^2)_n: verdict %%s" %% v)
        for x in det:
            log("      " + x)
        log("selftest done in %%.0f s" %% (time.time() - t0))
        return 0

    log("REGISTERED RUN: %%d candidates" %% len(G))
    rows, seen = [], {}
    for i, c in enumerate(G, 1):
        t1 = time.time()
        expr = expr_of(c)
        U = gseries(expr, NV)
        deg, prod = exact_labels(U)
        dup = seen.setdefault(tuple(U[:300]), c)
        if deg:
            verdict, det = "DEGENERATE", ["polynomial: %%s" %% [x for x in U[:41] if x]]
        else:
            try:
                verdict, det = cusp_filter(expr, PI50, PI90)
            except Exception as ex:
                verdict, det = "ERROR", [repr(ex), traceback.format_exc().splitlines()[-2].strip()]
        lab = "product(period %%d)" %% prod[0] if prod else "not a product"
        rows.append((c, verdict, lab, det, dup))
        log("%%3d/%%d  %%s  %%-50s %%-11s %%-20s %%-28s %%5.1fs  %%s" %% (i, len(G), "P" if c[0] > 0 else "M", text_of(c), verdict, lab,
                                                                  H.get(c, ""), time.time() - t1, " | ".join(det)))
    with open(RESFILE, "w") as f:
        f.write("# s d a b | series | hold-out | exact label | verdict | details\n")
        for c, verdict, lab, det, dup in rows:
            f.write("%%d %%d %%d %%d | %%s | %%s | %%s | %%s | %%s\n" %% (c + (text_of(c), H.get(c, "-"), lab, verdict, " ; ".join(det))))

    log("-" * 100)
    log("FINAL COUNTS")
    scored = [r for r in rows if r[1] != "DEGENERATE"]
    log("expressions %%d;  degenerate (excluded) %%d;  scored %%d;  duplicate series among the expressions: %%d"
        %% (len(rows), len(rows) - len(scored), len(scored), sum(1 for r in rows if r[4] != r[0])))
    verds = ("PASS", "FAIL", "RULED OUT", "NOT TESTABLE", "ERROR", "DEGENERATE")
    for arm, sgn in (("P (s = +1)", 1), ("M (s = -1)", -1)):
        for d in (1, 2, 3, 4):
            sub = [r for r in rows if r[0][0] == sgn and r[0][1] == d]
            log("  arm %%s, d = %%d:  %%s;  hold-out %%d, of which PASS %%d;  non-hold-out PASS %%d"
                %% (arm, d, ", ".join("%%s %%d" %% (v, sum(1 for r in sub if r[1] == v)) for v in verds),
                   sum(1 for r in sub if r[0] in H), sum(1 for r in sub if r[0] in H and r[1] == "PASS"),
                   sum(1 for r in sub if r[0] not in H and r[1] == "PASS")))
    log("  all:  " + ", ".join("%%s %%d" %% (v, sum(1 for r in rows if r[1] == v)) for v in verds))
    R = sum(1 for r in scored if r[0] in H and r[1] == "PASS")
    F = sum(1 for r in scored if r[0] not in H and r[1] == "PASS")
    Rc = sum(1 for r in scored if r[0] in H and r[0] not in CONTROLS_116 and r[1] == "PASS")
    log("R (hold-out members with PASS) = %%d of %%d;   F (scored candidates outside the hold-out with PASS) = %%d;   accepted in total %%d (budget %%d)"
        %% (R, len(H), F, R + F, BUDGET))
    log("without the three controls of the 116 run: R = %%d of %%d" %% (Rc, len(H) - len(CONTROLS_116)))
    log("recall %%.3f;  precision %%s" %% (R / len(H), ("%%.3f" %% (R / (R + F))) if R + F else "undefined"))
    for r in scored:
        if r[0] in H and r[1] != "PASS":
            log("  MISS      %%s  %%s  [%%s]  %%s: %%s" %% (r[0], text_of(r[0]), H[r[0]], r[1], " | ".join(r[3])))
    for r in scored:
        if r[0] not in H and r[1] == "PASS":
            log("  FLAG (passes, not in the hold-out)  %%s  %%s  %%s: %%s" %% (r[0], text_of(r[0]), r[2], " | ".join(r[3])))
    armP = [r for r in scored if r[0][0] > 0]
    log("arm P, exact PRODUCT label against the hold-out: products %%d, of which in the hold-out %%d;  hold-out members that are not products %%d"
        %% (sum(1 for r in armP if r[2] != "not a product"), sum(1 for r in armP if r[2] != "not a product" and r[0] in H),
           sum(1 for r in armP if r[2] == "not a product" and r[0] in H)))
    log("arm P, PASS against the exact PRODUCT label: PASS and product %%d;  PASS and not a product %%d;  product and not PASS %%d"
        %% (sum(1 for r in armP if r[1] == "PASS" and r[2] != "not a product"), sum(1 for r in armP if r[1] == "PASS" and r[2] == "not a product"),
           sum(1 for r in armP if r[1] != "PASS" and r[2] != "not a product")))
    armM = [r for r in scored if r[0][0] < 0]
    log("arm M: products %%d  %%s" %% (sum(1 for r in armM if r[2] != "not a product"), [r[0] for r in armM if r[2] != "not a product"]))
    ok = R >= R_MIN and F <= F_MAX
    log("PRE-REGISTERED PASS MARK (R >= %%d and F <= %%d): %%s   [R >= %%d: %%s;  F <= %%d: %%s]"
        %% (R_MIN, F_MAX, "PASS" if ok else "FAIL", R_MIN, "met" if R >= R_MIN else "not met", F_MAX, "met" if F <= F_MAX else "not met"))
    log("wall-clock %%.0f s;  results written to %%s" %% (time.time() - t0, RESFILE))
    return 0


if __name__ == "__main__":
    sys.exit(main())
''' % sha
open("ramanujan_second_family.py", "w").write(head + copied + "\n\n" + new)
ast.parse(open("ramanujan_second_family.py").read())
print("built; copied block: %d functions, %d chars; source sha %s" % (len(want), len(copied), sha[:20]))
