#!/usr/bin/env python3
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
(SHA-256 a3091782dad24d139ba7120b27e23ed549dc9a6aa63bf06fa58f023bbba85c95).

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
def mono(i):
    return "" if i == 0 else "q" if i == 1 else "q^%d" % i


def pstr(p):
    """polynomial given as a list (index = degree) or a dict degree -> coefficient"""
    items = sorted(p.items()) if isinstance(p, dict) else [(i, c) for i, c in enumerate(p)]
    items = [(i, c) for i, c in items if c]
    if not items:
        return "0"
    out = []
    for i, c in items:
        mag = str(abs(c)) if (abs(c) != 1 or i == 0) else ""
        out.append(("- " if c < 0 else "+ ") + mag + mono(i))
    s = " ".join(out)
    return s[2:] if s.startswith("+ ") else "-" + s[2:]


def wrap(p):
    s = pstr(p)
    return s if (" " not in s.strip("-")) else "(" + s + ")"


def rel_text(polys, rem):
    parts = []
    for i, p in enumerate(polys[1:], 1):
        qk = [-c for c in p]
        neg = next(c for c in qk if c) < 0
        ct = wrap([-c for c in qk] if neg else qk)
        parts.append(("-" if neg else "+", ("" if ct == "1" else ct + " ") + "M%d" % i))
    if rem:
        t = pstr(rem)
        parts.append(("-", t[1:]) if t.startswith("-") else ("+", t))
    out = ""
    for j, (sg, txt) in enumerate(parts):
        out += (("- " if sg == "-" else "") if j == 0 else (" - " if sg == "-" else " + ")) + txt
    c0 = wrap(polys[0])
    return "%sU = %s" % ("" if c0 == "1" else c0 + " ", out)


def nullity(S, D):
    """dimension of {(p_k)} with deg p_k <= D and sum_k p_k S_k = 0 on the coefficients R0 .. R0 + ncol + 9  (mod PR)"""
    m = len(S)
    ncol = m * (D + 1)
    nrow = ncol + 10
    rows = [[S[k][i - d] % PR for k in range(m) for d in range(D + 1)] for i in range(R0, R0 + nrow)]
    rank = 0
    for col in range(ncol):
        piv = next((r for r in range(rank, nrow) if rows[r][col]), None)
        if piv is None:
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        inv = pow(rows[rank][col], PR - 2, PR)
        pr = [x * inv % PR for x in rows[rank]]
        rows[rank] = pr
        for r in range(rank + 1, nrow):
            f = rows[r][col]
            if f:
                rows[r] = [(x - f * y) % PR for x, y in zip(rows[r], pr)]
        rank += 1
    return ncol - rank


def solve(S, D):
    """the relation of degree <= D, if it is unique up to a scalar: integer polynomials p_k, primitive"""
    m = len(S)
    ncol = m * (D + 1)
    nrow = ncol + 10
    rows = [[Fraction(S[k][i - d]) for k in range(m) for d in range(D + 1)] for i in range(R0, R0 + nrow)]
    piv_cols = []
    r = 0
    for col in range(ncol):
        piv = next((x for x in range(r, nrow) if rows[x][col] != 0), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        pv = rows[r][col]
        rows[r] = [x / pv for x in rows[r]]
        for x in range(nrow):
            if x != r and rows[x][col] != 0:
                f = rows[x][col]
                rows[x] = [u - f * v for u, v in zip(rows[x], rows[r])]
        piv_cols.append(col)
        r += 1
    free = [c for c in range(ncol) if c not in piv_cols]
    if len(free) != 1:
        return None
    vec = [Fraction(0)] * ncol
    vec[free[0]] = Fraction(1)
    for i, pc in enumerate(piv_cols):
        vec[pc] = -rows[i][free[0]]
    den = 1
    for x in vec:
        den = den * x.denominator // gcd(den, x.denominator)
    iv = [int(x * den) for x in vec]
    g = 0
    for x in iv:
        g = gcd(g, abs(x))
    iv = [x // g for x in iv]
    polys = [iv[k * (D + 1):(k + 1) * (D + 1)] for k in range(m)]
    lead = next(c for c in polys[0] if c) if any(polys[0]) else 1
    if lead < 0:
        polys = [[-c for c in p] for p in polys]
    return polys


def combine(polys, S, i):
    return sum(c * S[k][i - d] for k, p in enumerate(polys) for d, c in enumerate(p) if c and i - d >= 0)


def find_relation(U, cands, need_open=False):
    """smallest relation p0 U + sum p_k M_k = r between U and 1, 2 or 3 of the candidates"""
    for m in (1, 2, 3):
        pool_c = cands[:8] if m < 3 else cands[:6]
        for combo in combinations(range(len(pool_c)), m):
            if need_open and not any(pool_c[i]["kind"] == "open target" for i in combo):
                continue
            S = [U] + [pool_c[i]["V"] for i in combo]
            if nullity(S, DMAX) == 0:
                continue
            if m > 1 and nullity(S[1:], DMAX) > 0:
                continue                                   # the candidates are dependent among themselves
            D = next(d for d in range(DMAX + 1) if nullity(S, d) >= 1)
            polys = solve(S, D)
            if polys is None or not any(polys[0]):
                continue
            if any(combine(polys, S, i) for i in range(R0, HI)):
                continue
            rem = {i: x for i in range(R0) for x in [combine(polys, S, i)] if x}
            return [pool_c[i] for i in combo], polys, rem
    return None


def mulb(c, s, k):
    for i in range(len(c) - 1, k - 1, -1):
        c[i] -= s * c[i - k]


def divb(c, s, k):
    for i in range(k, len(c)):
        c[i] += s * c[i - k]


SPLITS = [(1, 0, None), (1, 1, None), (1, 2, None), (1, 1, (-1, 1)), (1, 1, (1, 1)),
          (2, 0, None), (2, 1, None), (2, 2, None), (2, 3, None), (2, 0, (-1, 1)), (2, 0, (1, 1)), (2, 2, (-1, 2)), (2, 2, (1, 2)),
          (4, 0, None), (4, 4, None), (4, 0, (-1, 2)), (4, 0, (1, 2)), (4, 4, (-1, 4)), (4, 4, (1, 4))]


def split_text(sp):
    B, A, rho = sp
    Q = "q" if B == 1 else "q^%d" % B
    a = "1" if A == 0 else mono(A)
    if rho is None:
        return "base %s, a = %s, weight %s^(n^2) a^n" % (Q, a, Q)
    return "base %s, a = %s, weight (rho;%s)_n (-rho)^n %s^(n(n-1)/2), rho = %s%s" % (Q, a, Q, Q, "-" if rho[0] < 0 else "", mono(rho[1]))


def beta_parts(expr, sp, j):
    """beta_j = (summand at n = j) / (weight at n = j) = const * sign * q^ex * prod(num) / prod(den); binomials (s, k) = 1 - s q^k"""
    sg, a, b, syms = expr
    B, A, rho = sp
    sign = -1 if (sg < 0 and j & 1) else 1
    ex = (a * j * j + b * j) // 2
    num, den, const = [], [], Fraction(1)
    for (s, c, d, off, e) in syms:
        for i in range(j + off):
            k = c + d * i
            if k == 0:
                if s == 1:
                    return None
                const *= Fraction(1 - s) ** e
            else:
                (num if e > 0 else den).extend([(s, k)] * abs(e))
    if rho is None:
        ex -= B * j * j + A * j
    else:
        eps, rr = rho
        ex -= rr * j + B * j * (j - 1) // 2
        if eps > 0 and j & 1:
            sign = -sign
        den.extend((eps, rr + B * i) for i in range(j))
    return const, sign, ex, num, den


def alphas(expr, sp, scale):
    """alpha_n, n = 1..NB, as (valuation, coefficient list of length NSB); None if beta is not defined"""
    B, A, rho = sp
    bp = [beta_parts(expr, sp, j) for j in range(NB + 1)]
    if any(x is None for x in bp):
        return None
    out = []
    for n in range(1, NB + 1):
        terms = []
        for j in range(n + 1):
            const, sign, ex, num, den = bp[j]
            c = [0] * NSB
            c[0] = int(const * scale) * sign * (-1 if (n - j) & 1 else 1)
            for (s, k) in num:
                mulb(c, s, k)
            for i in range(1, n + j):
                mulb(c, 1, A + B * i)
            mulb(c, 1, A + 2 * B * n)
            for (s, k) in den:
                divb(c, s, k)
            for i in range(1, n - j + 1):
                divb(c, 1, B * i)
            terms.append((ex + B * (n - j) * (n - j - 1) // 2, c))
        v0 = min(v for v, _ in terms)
        tot = [0] * NSB
        for v, c in terms:
            sh = v - v0
            for i in range(NSB - sh):
                if c[i]:
                    tot[i + sh] += c[i]
        out.append((v0, tot))
    return out


def shape(tot):
    nz = [i for i, x in enumerate(tot) if x]
    if not nz:
        return (0, 0)
    if nz[-1] >= NSB - 60:
        return None
    g = 0
    for i in nz:
        g = gcd(g, abs(tot[i]))
    return (len(nz), max(abs(tot[i]) for i in nz) // g)


CONST = [("", None), ("(1 - q) ", (1, 1)), ("(1 + q) ", (-1, 1))]


KINDS = ("n", "2n", "2n+1", "4n", "4n+2", "norm")


VARIANTS = [(ci, None) for ci in range(3)] + [(ci, (kind, sg, mode)) for ci in range(3) for kind in KINDS for sg in (-1, 1) for mode in ("d", "m")]


def apply_variant(tot, var, n, B, A):
    ci, f = var
    t = list(tot)
    if CONST[ci][1]:
        mulb(t, *CONST[ci][1])
    if f:
        kind, sg, mode = f
        k = {"n": n, "2n": 2 * n, "2n+1": 2 * n + 1, "4n": 4 * n, "4n+2": 4 * n + 2, "norm": A + 2 * B * n}[kind]
        (mulb if mode == "m" else divb)(t, -sg, k)                     # the factor 1 + sg q^k
    return t


def variant_text(var):
    ci, f = var
    if not f:
        return CONST[ci][0] + "alpha_n"
    kind, sg, mode = f
    return "%salpha_n %s (1 %s q^(%s))" % (CONST[ci][0], "*" if mode == "m" else "/", "+" if sg > 0 else "-",
                                           "A+2Bn: the factor 1 - a Q^(2n)" if kind == "norm" else kind)


def bailey_scan(expr):
    """(number of splits tested, hits);  hit = (split, variant, shapes, polynomials): the normalised alpha_n is short for every n <= NB"""
    scale = 1
    for (s, c, d, off, e) in expr[3]:
        if c == 0 and s == -1 and e < 0:
            scale *= 2 ** (-e)
    hits, tested = [], 0
    for sp in SPLITS:
        al = alphas(expr, sp, scale)
        if al is None:
            continue
        tested += 1
        for var in VARIANTS:
            shapes, polys = [], []
            for n, (v0, tot) in enumerate(al, 1):
                t = apply_variant(tot, var, n, sp[0], sp[1])
                sh = shape(t)
                if sh is None or sh[0] > 4 * n + 6 or sh[1] > 4:
                    shapes = None
                    break
                shapes.append(sh)
                polys.append((v0, t))
            if shapes:
                hits.append((sp, var, shapes, polys))
                break
    return tested, hits


def alpha_text(v0, tot, lim=14):
    items = [(i + v0, x) for i, x in enumerate(tot) if x]
    s = pstr(dict(items[:lim]))
    return s + (" ..." if len(items) > lim else "")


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
