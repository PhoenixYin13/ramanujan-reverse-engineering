#!/usr/bin/env python3
"""
ramanujan_h2_weber.py  --  Task 2: H2 with one more variable.  Pure standard library, exact arithmetic.

DECLARED BEFORE THE RUN (nothing below was changed after looking at the output)
  Old variable set (ramanujan_hypotheses.py, H2(a)):
      P = (alpha beta)^(1/8),  Q = ((1-alpha)(1-beta))^(1/8),  R = (alpha beta (1-alpha)(1-beta) / 256)^(1/24),
      relations sought among monomials of weight <= 4.   On record: no relation for the degrees 13, 17, 19, 29;
      relations for 3, 5, 7, 11, 23, 31, 47, 71;  G_29 and G_79 not generated.
  Expanded set: ONE new variable, the quotient analogue of R,
      S = (beta (1-beta) / (alpha (1-alpha)))^(1/24),
      used through   u = (16/(alpha(1-alpha)))^(1/24),  v = (16/(beta(1-beta)))^(1/24),   so that  u v = 1/R  and  u/v = S.
      u and v are Weber's function at tau and n tau:  u = y^(-1/24) prod_{k>=1} (1 + y^(2k-1)),  v = u(y^n),  y = q^(1/2).
      P and Q are not used.
  Search space, the same for every degree n (a prime >= 5):  all integer relations
      sum_{0 <= i, j <= n+1} c_ij u^i v^j = 0 .
  Degrees run: 13, 17, 19, 29 (the open ones), 79 (for G_79), and as controls 5, 7, 11, 23, 31, 47, 71.
  Class invariant: G_n is generated if the fixed-point equation  sum c_ij x^(i+j) = 0  (u = v = x = 2^(1/4) G, i.e. beta = 1 - alpha)
      has a real root G > 1 equal to the product value of G_n to 40 digits.

  CAVEAT, also stated before the run: u and v are modular functions related by a classical modular correspondence, and the
  classical theory (Weber, Schlaefli) gives a relation of this shape for every such n.  So a relation here is expected for every
  degree; finding one says the computation is right, not that Ramanujan worked this way.  [CITATION NEEDED: Weber, Lehrbuch der
  Algebra III, for the degree bound n+1; not read.]

METHOD
  u^i v^j = y^(-(i + n j)/24) F(y)^i F(y^n)^j with F = prod (1 + y^(2k-1)); only monomials with the same (i + n j) mod 24 can cancel,
  so the linear algebra splits into 24 small systems.  Each system is solved modulo the prime 2^127 - 1 on L coefficients,
  the solution is normalised and lifted to integers, and the integer relation is re-checked exactly on L + 80 coefficients.

Usage:  python3 ramanujan_h2_weber.py [degrees ...]        (default: 5 7 11 13 17 19 23 29 31 47 71 79)
Needs ramanujan_hypotheses.py in the same directory (for the product value of G_n and the small-polynomial description).
"""
import sys, time
from decimal import Decimal as D
import ramanujan_hypotheses as R

T0 = time.time()
PR = (1 << 127) - 1
OLD_FOUND = {3, 5, 7, 11, 23, 31, 47, 71}
OPEN = (13, 17, 19, 29)


def say(s=""):
    print(s, flush=True)


def weber_F(N):
    f = [0] * (N + 1); f[0] = 1
    for m in range(1, N + 1, 2):
        for i in range(N, m - 1, -1):
            f[i] += f[i - m]
    return f


def mul_trunc(a, b, N):
    out = [0] * (N + 1)
    for i, x in enumerate(a):
        if x:
            for j in range(N + 1 - i):
                y = b[j]
                if y:
                    out[i + j] += x * y
    return out


def mono(i, j):
    return ("u^%d" % i if i > 1 else "u" if i == 1 else "") + ("v^%d" % j if j > 1 else "v" if j == 1 else "") or "1"


def rel_text(rel, limit=60):
    items = sorted(rel.items(), key=lambda kv: (-(kv[0][0] + kv[0][1]), -kv[0][1]))
    parts = []
    for (i, j), c in items[:limit]:
        m = mono(i, j)
        mag = "" if (abs(c) == 1 and m != "1") else str(abs(c))
        parts.append(("- " if c < 0 else "+ ") + mag + m)
    s = " ".join(parts)
    s = s[2:] if s.startswith("+ ") else s
    return s + (" ... (%d more terms)" % (len(items) - limit) if len(items) > limit else "") + " = 0"


def degree(n):
    t0 = time.time()
    dg = n + 1
    classes = {}
    for i in range(dg + 1):
        for j in range(dg + 1):
            classes.setdefault((i + n * j) % 24, []).append((i, j))
    mmax = max(len(v) for v in classes.values())
    L = mmax + 60
    N2 = L + 80
    F = weber_F(N2)
    pw = [[1] + [0] * N2]
    for i in range(1, dg + 1):
        pw.append(mul_trunc(pw[-1], F, N2))
    pwm = [[x % PR for x in s] for s in pw]
    dn = [[(k * n, pw[j][k]) for k in range(N2 // n + 1) if pw[j][k]] for j in range(dg + 1)]

    def vec(i, j, sh):
        out = [0] * L
        a = pwm[i]
        for e, c in dn[j]:
            s0 = sh + e
            if s0 >= L:
                break
            c %= PR
            out[s0:] = [x + c * y for x, y in zip(out[s0:], a)]
        return [x % PR for x in out]

    found = []
    for cl in sorted(classes):
        cols = sorted(classes[cl], key=lambda ij: -(ij[0] + n * ij[1]))
        E = cols[0][0] + n * cols[0][1]
        m = len(cols)
        basis = []                                   # (pivot, vector, combination)
        for k, (i, j) in enumerate(cols):
            v = vec(i, j, (E - i - n * j) // 24)
            cb = [0] * m; cb[k] = 1
            for piv, bv, bc in basis:
                f = v[piv]
                if f:
                    v = [(x - f * y) % PR for x, y in zip(v, bv)]
                    cb = [(x - f * y) % PR for x, y in zip(cb, bc)]
            piv = next((t for t, x in enumerate(v) if x), None)
            if piv is None:
                found.append((cl, E, cols, cb))
                continue
            inv = pow(v[piv], PR - 2, PR)
            basis.append((piv, [x * inv % PR for x in v], [x * inv % PR for x in cb]))
    out = []
    for cl, E, cols, cb in found:
        idx = {ij: k for k, ij in enumerate(cols)}
        k0 = idx.get((0, dg))
        if k0 is None or cb[k0] == 0:
            k0 = max((k for k in range(len(cols)) if cb[k]), key=lambda k: (cols[k][1], cols[k][0]))
        inv = pow(cb[k0], PR - 2, PR)
        rel = {}
        for k, c in enumerate(cb):
            c = c * inv % PR
            if c:
                rel[cols[k]] = c if c < PR // 2 else c - PR
        big = max(abs(c) for c in rel.values())
        tot = [0] * (N2 + 1)
        for (i, j), c in rel.items():
            sh = (E - i - n * j) // 24
            a = pw[i]
            for e, g in dn[j]:
                s0 = sh + e
                if s0 > N2:
                    break
                cg = c * g
                tot[s0:] = [x + cg * y for x, y in zip(tot[s0:], a)]
        out.append({"class": cl, "rel": rel, "max": big, "ok": not any(tot), "L": L, "N2": N2})
    return out, mmax, time.time() - t0


def class_invariant(n, rel):
    prec = 80 + 3 * (n + 1)
    Gd = R.direct_G(n, prec)                         # sets the precision
    poly = {}
    for (i, j), c in rel.items():
        poly[i + j] = poly.get(i + j, 0) + c
    top = max(poly)
    co = [D(poly.get(d, 0)) for d in range(top + 1)]
    r4 = D(2) ** (D(1) / 4)

    def h(G):
        x = r4 * G
        acc = D(0)
        for c in reversed(co):
            acc = acc * x + c
        return acc
    lo = D("1.0000001")
    xs = [lo + (D(3) - lo) * D(t) / 3000 for t in range(3001)]
    vals = [h(x) for x in xs]
    roots = []
    for a, b, fa, fb in zip(xs, xs[1:], vals, vals[1:]):
        if fa * fb < 0:
            for _ in range(4 * 60):
                mid = (a + b) / 2; fm = h(mid)
                if fa * fm <= 0:
                    b, fb = mid, fm
                else:
                    a, fa = mid, fm
            roots.append((a + b) / 2)
    match = [r for r in roots if abs(r - Gd) < D(10) ** -40]
    desc = None
    if match:
        R.setprec(60)
        desc = R.describe_algebraic(+match[0])
    return top, sum(1 for c in co if c), len(roots), bool(match), desc


def main():
    degs = [int(a) for a in sys.argv[1:]] or [5, 7, 11, 13, 17, 19, 23, 29, 31, 47, 71, 79]
    say("== Task 2: H2 with the Weber-Schlaefli pair  u = (16/(alpha(1-alpha)))^(1/24),  v = (16/(beta(1-beta)))^(1/24) ==")
    say("   old set: P, Q, R (weight <= 4);   expanded set: R and one new variable S = (beta(1-beta)/(alpha(1-alpha)))^(1/24),")
    say("   through u v = 1/R, u/v = S;   search space for degree n: monomials u^i v^j with 0 <= i, j <= n+1")
    summary = []
    for n in degs:
        res, mmax, dt = degree(n)
        tag = "OPEN   " if n in OPEN else "control" if n in OLD_FOUND else "extra  "
        if not res:
            say("  degree %2d [%s]: no relation in the box   (%d monomials, largest system %d unknowns, %.0fs)" % (n, tag, (n + 2) ** 2, mmax, dt))
            summary.append((n, tag, None, None))
            continue
        for r in res:
            say("  degree %2d [%s]: relation with %d monomials, largest |coefficient| %d, class (i + %d j) mod 24 = %d;"
                % (n, tag, len(r["rel"]), r["max"], n, r["class"]))
            say("      solved mod 2^127-1 on %d coefficients, integer relation re-checked exactly on %d: %s   (%d monomials in the box, %.0fs)"
                % (r["L"], r["N2"] + 1, r["ok"], (n + 2) ** 2, dt))
            say("      %s" % rel_text(r["rel"], 40 if n <= 19 else 12))
        good = [r for r in res if r["ok"]]
        ci = None
        if len(good) == 1:
            top, nz, nroots, match, desc = class_invariant(n, good[0]["rel"])
            poly = ("x = %s:  %s" % (desc[1], R.fmt_poly(desc[2]))) if desc else "(no small polynomial found by the LLL description)"
            say("      fixed point u = v: polynomial of degree %d in x = 2^(1/4) G with %d terms;  real roots G in (1, 3): %d;  one of them "
                "equals the product value of G_%d to 40 digits: %s;  %s" % (top, nz, nroots, n, match, poly if match else ""))
            ci = (match, desc)
        summary.append((n, tag, good, ci))
    say("\n  SUMMARY (old set = record of ramanujan_hypotheses_log.txt;  new set = this run)")
    say("    degree   old set P,Q,R (weight <= 4)   new set u,v (box n+1)        class invariant G_n from the new relation")
    for n, tag, good, ci in summary:
        old = "relation" if n in OLD_FOUND else "no relation" if n in OPEN else "not run"
        new = "no relation" if good is None else ("relation, %d monomials, verified" % len(good[0]["rel"]) if len(good) == 1 else "%d relations" % len(good))
        gi = "-" if ci is None else ("generated" + (":  x = %s, %s" % (ci[1][1], R.fmt_poly(ci[1][2])) if ci[1] else " (root matches; no small polynomial printed)") if ci[0] else "NOT generated")
        say("    %4d     %-27s %-32s %s" % (n, old, new, gi))
    say("\n  total %.0fs" % (time.time() - T0))


if __name__ == "__main__":
    main()
