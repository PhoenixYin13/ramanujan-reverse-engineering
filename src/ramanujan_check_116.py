#!/usr/bin/env python3
"""
ramanujan_check_116.py  --  the 116 series left NOT REDUCED by ramanujan_reduce_candidates.py (Task 1 of the open items).
Pure standard library, exact integer / rational arithmetic.  Nothing here is a literature search: the script decides, by
exact computation, which of the 116 are elementary variants or combinations of objects that are already in the project's
library, how many independent objects are left, and what the Bailey inversion says about those.

STEP 1  EXACT LIST.  Reads the Task 1 log, takes the ids on its line "left with no relation", rebuilds every series from
        the project's code and checks that the rebuilt text is the text printed in the log.  Stops unless there are 116.
STEP 2  ONE OR TWO LIBRARY OBJECTS.  Pool = the 455 known objects of Task 1, closed under q -> q^m, m = 2, 3, 4, 6, 8.
          SAME      U = c q^s K + L(q)                       L a Laurent polynomial (degrees < 13): covers q -> +-q^m and
                                                            a shift of the summation index
          RATIONAL  (1 +- q^j) U = c q^s K + L(q),  j = 1..4
          TWO-TERM  q^a U = c q^t K1 + c' q^s K2 + L(q)      c in {+-1, +-2, +-1/2}, |t| <= 3 (the old rule had a = 0, t >= 0)
STEP 3  CONTIGUITY FAMILIES.  For U = sum sg^n q^((a n^2 + b n)/2) prod (x;q^d)_{n+off}^e the family is the set of series
        with the same symbols, every offset in {0, 1} and b replaced by b + 2 g j, |j| <= 4, g = gcd of the bases d.
        Multiplying the summand by 1 - x q^(d(n+off)) or shifting n -> n + 1 gives linear relations with coefficients in
        Z[q] between members, so a family spans a module of finite rank over Q(q).  Every member is compared with the
        pool (test SAME) and with the other targets; then the script looks for
                p0(q) U = p1(q) M1 + p2(q) M2 (+ p3(q) M3) + r(q),      deg p_i <= 12,
        first with library members only (status FAMILY), then allowing targets that are still open (status DEPENDENT).
        Existence is decided by exact linear algebra and every relation is verified on the coefficients of q^45 .. q^579.
STEP 4  BAILEY INVERSION.  For every series still open and every way of writing its summand as (Bailey-lemma weight) x
        beta_n, with base Q in {q, q^2, q^4}, a in a short list, weight Q^(n^2) a^n or (rho;Q)_n (-rho)^n Q^(n(n-1)/2) with
        rho^2 = aQ, the unique alpha_n of the Bailey pair is computed for n <= 8 from
                alpha_n = (1 - a Q^(2n)) sum_j (aQ;Q)_(n+j-1) (-1)^(n-j) Q^C(n-j,2) beta_j / (Q;Q)_(n-j).
        A proof by Bailey pairs needs alpha_n in closed form.  The test: is alpha_n, after one of 75 normalisations
        (times 1 or 1 +- q, times or divided by 1 +- q^k, k in {n, 2n, 2n+1, 4n, 4n+2} or the factor 1 - a Q^(2n)),
        a Laurent polynomial with at most 4n + 6 terms and coefficients <= 4?  Known cases are run first as a control.
STEP 5  GROWTH EXPONENT (numerical).  For a series with positive terms, t log U(e^-t) -> kappa pi^2 with kappa given by
        dilogarithms at the saddle point of the summand.  A (mock) modular form needs kappa rational.  Done at q -> 1 and,
        when the terms of U(-q) are positive, at q -> -1.
STEP 6  EXPANSION AT THE CUSP (numerical, 90 digits).  Where kappa is rational and positive:
        ln U(e^-t) - kappa pi^2/t = w ln t + c0 + c1 t + c2 t^2 + ...;  q^delta x (mock) modular form  =>  c2 = c3 = ... = 0.
        Every member of the contiguity family is tested.
STEP 7  THE SAME AT OTHER ROOTS OF UNITY, q = exp(2 pi i/k) e^-t, k = 2, 3, 4, 5, 6, 8, 10, 12, 16, with kappa fitted.
STEP 2 also recognises infinite products after undilation q^m -> q and a shift of the summation index, and four
Lambert-type series that Euler's identities turn into (theta product) x (partial theta function).

A relation found here means: this series is an elementary combination of objects that are already in the library.
No relation means: not equivalent to a library object under these operations.  It does not mean new.
Steps 5-7 are necessary conditions for modularity, tested numerically; they prove nothing.

Usage:  python3 ramanujan_check_116.py [probe log] [Task 1 log]          (about 4 minutes)
Needs the earlier project scripts in the same directory (ramanujan_reduce_candidates.py and what it imports).
"""
import os, re, sys, time
from fractions import Fraction
from itertools import combinations, product
from math import gcd
from decimal import Decimal as Dm, getcontext
import ramanujan_hypotheses as R
import ramanujan_hecke_probe as P
import ramanujan_h3prime_pre1920 as H
import ramanujan_reduce_candidates as RC

T0 = time.time()
TASK1_LOG = sys.argv[2] if len(sys.argv) > 2 else "ramanujan_reduce_candidates_log.txt"
NV, NK, PD, KL = RC.NV, 130, 13, 48
HI = NV - 20
DIL = (2, 3, 4, 6, 8)
COEF = (1, -1, 2, -2, Fraction(1, 2), Fraction(-1, 2))
FAST = bool(os.environ.get("R116_FAST"))          # developer switch: skip the two-term pass of STEP 2 (STEP 3 covers it)
DMAX, R0, JWIN = 12, 45, 4
PR = (1 << 61) - 1
NSB, NB = 420, 8
REDUCED = ("SAME", "RATIONAL", "PRODUCT", "LAMBERT", "TWO-TERM", "FAMILY")
RANKX = dict(RC.RANK)
RANKX.update({"reduced target": 3, "open target": 6})


def say(s=""):
    print(s, flush=True)


# ------------------------------------------------------------------------------------------------------------- helpers
def dilm(v, m, N):
    out = [0] * (N + 1)
    for i in range(N // m + 1):
        out[m * i] = v[i]
    return out


def keys_of(v, drops):
    out = []
    for d in drops:
        w = list(v[d:])
        while w and w[0] == 0:
            w.pop(0)
        if len(w) >= KL:
            k = P.prim(w[:KL])[0]
            if k is not None:
                out.append(k)
    return out


def exact_laurent(V, Ks):
    """V = c2 q^s2 Ks + L(q) with L supported in degrees < PD, checked on degrees PD..HI-1  ->  (c2, s2, L) or None"""
    for s2 in range(-16, 17):
        sh = [(Ks[i - s2] if 0 <= i - s2 <= NV else 0) for i in range(HI)]
        i0 = next((i for i in range(PD, HI) if sh[i]), None)
        if i0 is None:
            continue
        c2 = Fraction(V[i0]) / sh[i0]
        if c2 == 0 or any(V[i] != c2 * sh[i] for i in range(PD, HI)):
            continue
        L = {}
        for i in range(min(s2, 0), PD):
            x = (V[i] if i >= 0 else 0) - c2 * (Ks[i - s2] if 0 <= i - s2 <= NV else 0)
            if x:
                L[i] = x
        return c2, s2, L
    return None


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


def obj_text(c, s, kind, name, L):
    cc = "" if c == 1 else "- " if c == -1 else "(%s) " % c
    out = "%s%s{%s} %s" % (cc, (mono(s) + " ") if s else "", kind, name)
    if L:
        t = pstr(L)
        out += (" - " + t[1:]) if t.startswith("-") else (" + " + t)
    return out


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


def read_task1(path):
    txt = open(path).read()
    m = re.search(r"left with no relation: (.*)", txt)
    ids = [x.strip() for x in m.group(1).split(",")] if m else []
    rows = {}
    for line in txt.splitlines():
        mm = re.match(r"\s+([GA]\d\d) NOT REDUCED\s+(sum .*?)\s+<- (.*)$", line)
        if mm:
            rows[mm.group(1)] = (" ".join(mm.group(2).split()), " ".join(mm.group(3).split()))
    return ids, rows


# ------------------------------------------------------------------------------------------ STEP 2: product recognition
def product_form(F, N=400, maxT=150):
    """F = prod_{n>=1} (1 - q^n)^(-a_n) with a_n periodic of period T <= maxT and |a_n| <= 24  ->  (T, [a_1..a_T]) or None"""
    if len(F) <= N or F[0] != 1:
        return None
    c = [0] * (N + 1)
    for n in range(1, N + 1):
        c[n] = n * F[n] - sum(c[k] * F[n - k] for k in range(1, n))
    a = [0] * (N + 1)
    for n in range(1, N + 1):
        x = c[n] - sum(d * a[d] for d in range(1, n // 2 + 1) if n % d == 0)
        if x % n or abs(x // n) > 24:
            return None
        a[n] = x // n
    for T in range(1, maxT + 1):
        if all(a[n] == a[n + T] for n in range(1, N - T + 1)):
            return T, a[1:T + 1]
    return None


def product_text(T, a):
    try:
        e = R.describe_product(a)
        return "prod_d f(-q^d)^(e_d), f(-q) = (q;q)_inf, {d: e_d} = %s" % e
    except AssertionError:
        return "prod (1 - q^n)^(-a_n), a_n of period %d: %s" % (T, a)


def inf_prod(sgn, c, d, N):
    """prod_{k>=0} (1 - sgn q^(c + d k))"""
    out = [0] * (N + 1)
    out[0] = 1
    k = c
    while k <= N:
        for i in range(N, k - 1, -1):
            out[i] -= sgn * out[i - k]
        k += d
    return out


def mul(A, B, N):
    out = [0] * (N + 1)
    for i, x in enumerate(A[:N + 1]):
        if x:
            for j in range(N + 1 - i):
                if B[j]:
                    out[i + j] += x * B[j]
    return out


# ------------------------------------------------------------------------------------- STEP 5: growth exponent at q -> 1
def dpi():
    def atn(x):                                    # arctan(1/x)
        t = Dm(1) / x
        x2, tot, k = x * x, Dm(0), 0
        while abs(t) > Dm(10) ** -(getcontext().prec + 2):
            tot += t / (2 * k + 1) * (-1 if k & 1 else 1)
            t /= x2
            k += 1
        return tot
    return 4 * (4 * atn(Dm(5)) - atn(Dm(239)))


def li2(x, PI):
    one = Dm(1)
    if x == 1:
        return PI * PI / 6
    if x == -1:
        return -PI * PI / 12
    if x > Dm("0.5"):
        return PI * PI / 6 - x.ln() * (one - x).ln() - li2(one - x, PI)
    if x < Dm("-0.5"):
        return -li2(x / (x - one), PI) - ((one - x).ln()) ** 2 / 2
    tot, t, k = Dm(0), x, 1
    eps = Dm(10) ** -(getcontext().prec + 2)
    while abs(t) > eps:
        tot += t / (k * k)
        t *= x
        k += 1
    return tot


def mirror_expr(expr):
    """U(-q) as a series of the same kind, when every base is even and the sign of (-q)^((a n^2 + b n)/2) is 1 or (-1)^n"""
    sg, a, b, syms = expr
    if any(d & 1 for (s, c, d, off, e) in syms):
        return None
    par = [((a * n * n + b * n) // 2) & 1 for n in range(8)]
    if not any(par):
        eps = 1
    elif all(x == (n & 1) for n, x in enumerate(par)):
        eps = -1
    else:
        return None
    return (sg * eps, a, b, tuple((s * (-1 if c & 1 else 1), c, d, off, e) for (s, c, d, off, e) in syms))


def pos_forms(expr):
    """the series at q -> 1 and at q -> -1, kept when all its terms are positive there"""
    out = []
    if expr[0] > 0:
        out.append(("q -> 1", (expr[0], expr[1], expr[2], tuple(expr[3]))))
    m = mirror_expr(expr)
    if m is not None and m[0] > 0:
        out.append(("q -> -1", m))
    return out


def growth(E, PI):
    """kappa = max_{0<z<=1} V(z) / pi^2, V(z) = -(a/2) ln^2 z + sum (e/d) (Li2(s z^d) - Li2(s));  log U(e^-t) ~ kappa pi^2 / t"""
    import math
    a = E[1]
    sy = [(s, d, e) for (s, c, d, off, e) in E[3]]

    def g(z):                                      # z V'(z), float
        return -a * math.log(z) - sum(e * math.log(1 - s * z ** d) for (s, d, e) in sy)

    def gD(z):
        return -a * z.ln() - sum(e * (1 - s * z ** d).ln() for (s, d, e) in sy)

    def V(z):
        return -Dm(a) / 2 * z.ln() ** 2 + sum(Dm(e) / d * (li2(s * z ** d, PI) - li2(Dm(s), PI)) for (s, d, e) in sy)

    best = (Dm(0), None)
    grid = [i / 4000.0 for i in range(1, 4000)]
    vals = [g(z) for z in grid]
    for i in range(len(grid) - 1):
        if vals[i] > 0 >= vals[i + 1]:             # V increasing then decreasing: a local maximum
            lo, hi = Dm(repr(grid[i])), Dm(repr(grid[i + 1]))
            for _ in range(110):
                mid = (lo + hi) / 2
                if gD(mid) > 0:
                    lo = mid
                else:
                    hi = mid
            v = V((lo + hi) / 2)
            if v > best[0]:
                best = (v, (lo + hi) / 2)
    return best[0] / (PI * PI), best[1]


def as_rational(x, qmax=3000, tol=Dm("1e-30")):
    """p/q with q <= qmax and |x - p/q| < tol, by continued fractions; None if there is none"""
    h0, h1, k0, k1, y = 0, 1, 1, 0, x
    for _ in range(40):
        a = int(y.to_integral_value(rounding="ROUND_FLOOR"))
        h0, h1 = h1, a * h1 + h0
        k0, k1 = k1, a * k1 + k0
        if k1 > qmax:
            return None
        if abs(x - Dm(h1) / Dm(k1)) < tol:
            return h1, k1
        if y == a:
            return None
        y = 1 / (y - a)
    return None


# ------------------------------------------------------------------------------ STEP 6: expansion at the cusp, to all orders
def eval_members(E, offs, js, q):
    """values at 0 < q < 1 of the members of the family of E with offsets offs and b + 2 g j, j in js (consecutive)"""
    sg, a, b, syms = E
    g = 0
    for (s, c, d, off, e) in syms:
        g = gcd(g, d)
    one = Dm(1)
    Pn = one
    qc = []
    for (s, c, d, _, e), off in zip(syms, offs):
        for i in range(off):
            f = one - s * q ** (c + d * i)
            if f == 0:
                return None
            Pn = Pn * f ** e
        qc.append(q ** (c + d * off))
    bmin = b + 2 * g * js[0]
    qh = q ** ((a + bmin) // 2)
    eps = Dm(10) ** -(getcontext().prec - 8)
    tot = [Dm(0)] * len(js)
    r, mono_, n = one, one, 0
    while True:
        x = mono_ * Pn
        rg = r ** g
        first = x
        for i in range(len(js)):
            tot[i] += x
            x *= rg
        if n > 30 and first < tot[0] * eps:
            break
        for (s, c, d, _, e), qq in zip(syms, qc):
            f = one - s * qq * r ** d
            if f == 0:
                return None
            Pn = Pn * f ** e
        mono_ = mono_ * r ** a * qh
        r = r * q
        n += 1
    return tot


def fit_cusp(Ts, Ls, M=7):
    """L(t) = w ln t + c0 + c1 t + ... + cM t^M through M + 2 points t = 1/T  ->  [w, c0, .., cM]"""
    n = M + 2
    A = [[(1 / T).ln()] + [(1 / T) ** k for k in range(M + 1)] + [L] for T, L in zip(Ts[:n], Ls[:n])]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(A[r][col]))
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [x / pv for x in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                A[r] = [u - f * v for u, v in zip(A[r], A[col])]
    return [A[i][n] for i in range(n)]


def cusp_test(E, kap, PI, cache):
    """for every member of the family of E (offsets in {0,1}, b + 2 g j, |j| <= JWIN):  ln U(e^-t) - kappa pi^2/t = w ln t + c0 + c1 t + c2 t^2 + ...
       returns {(offs, j): (w, c1, c2, c3)};  a (mock) modular form times a power of q has c2 = c3 = ... = 0"""
    sg, a, b, syms = E
    g = 0
    for (s, c, d, off, e) in syms:
        g = gcd(g, d)
    key = (a, b, tuple((s, c, d, e) for (s, c, d, off, e) in syms), kap)
    if key in cache:
        return cache[key]
    js = [j for j in range(-JWIN, JWIN + 1) if a + b + 2 * g * j >= 0]
    js = list(range(js[0], js[-1] + 1))
    kq = Dm(kap[0]) / Dm(kap[1])
    T0 = max(Dm(400), 400 / (kq * PI * PI))
    Ts = [T0 * (1 + Dm(i) / 8) for i in range(9)]
    out = {}
    for offs in product((0, 1), repeat=len(syms)):
        vals = []
        for T in Ts:
            v = eval_members(E, offs, js, (-1 / T).exp())
            if v is None:
                vals = None
                break
            vals.append(v)
        if vals is None:
            continue
        for i, j in enumerate(js):
            Ls = [vals[k][i].ln() - kq * PI * PI * Ts[k] for k in range(9)]
            cf = fit_cusp(Ts, Ls)
            out[(offs, j)] = (cf[0], cf[2], cf[3], cf[4])
    cache[key] = out
    return out


# ---------------------------------------------------------------------------- STEP 7: other cusps, q = zeta e^-t, zeta^k = 1
ROOTS = {}


def roots(k, PI):
    """zeta^j = (cos, sin)(2 pi j / k), j = 0..k-1, by the Taylor series"""
    if k not in ROOTS:
        eps = Dm(10) ** -(getcontext().prec + 3)
        out = []
        for j in range(k):
            x = 2 * PI * j / k
            tc, ts, c, sn, m = Dm(1), x, Dm(0), Dm(0), 0
            while abs(tc) > eps or abs(ts) > eps:
                c += tc
                sn += ts
                tc = -tc * x * x / ((2 * m + 1) * (2 * m + 2))
                ts = -ts * x * x / ((2 * m + 2) * (2 * m + 3))
                m += 1
            out.append((c, sn))
        ROOTS[k] = out
    return ROOTS[k]


def lnabs_at(expr, zt, T):
    """ln |U(zeta e^(-1/T))|, zeta = zt[1]"""
    sg, a, b, syms = expr
    k = len(zt)
    r = (-1 / Dm(T)).exp()
    one, zero = Dm(1), Dm(0)
    px, py = one, zero

    def times(px, py, s, expo, rp, e):
        zx, zy = zt[expo % k]
        fx, fy = one - s * zx * rp, -s * zy * rp
        if e < 0:
            n2 = fx * fx + fy * fy
            fx, fy = fx / n2, -fy / n2
        for _ in range(abs(e)):
            px, py = px * fx - py * fy, px * fy + py * fx
        return px, py

    rc = []
    for (s, c, d, off, e) in syms:
        for i in range(off):
            px, py = times(px, py, s, c + d * i, r ** (c + d * i), e)
        rc.append(r ** (c + d * off))
    rh = r ** ((a + b) // 2)
    eps = Dm(10) ** -(getcontext().prec - 6)
    tx, ty, big = zero, zero, zero
    rn, rm, n = one, one, 0
    while True:
        m = (a * n * n + b * n) // 2
        zx, zy = zt[m % k]
        sgn = -1 if (sg < 0 and n & 1) else 1
        ux, uy = sgn * rm * (zx * px - zy * py), sgn * rm * (zx * py + zy * px)
        tx += ux
        ty += uy
        mag = abs(ux) + abs(uy)
        if mag > big:
            big = mag
        elif n > 30 and mag < big * eps:
            break
        for (s, c, d, off, e), rr in zip(syms, rc):
            px, py = times(px, py, s, c + d * (n + off), rr * rn ** d, e)
        rm = rm * rn ** a * rh
        rn = rn * r
        n += 1
    return (tx * tx + ty * ty).ln() / 2


def other_cusp(expr, k, PI):
    """ln |U(zeta e^-t)| = A/t + w ln t + c0 + c1 t + ... + c7 t^7, fitted through 10 points  ->  None (no growth) or (A/pi^2, w, c1, c2, c3)"""
    zt = roots(k, PI)
    A0 = (lnabs_at(expr, zt, 600) - lnabs_at(expr, zt, 300)) / 300
    if A0 < Dm("0.006"):
        return None
    T0 = min(max(400 / A0, Dm(400)), Dm(40000))
    Ts = [T0 * (1 + Dm(i) / 9) for i in range(10)]
    A = [[T, (1 / T).ln()] + [(1 / T) ** j for j in range(8)] + [lnabs_at(expr, zt, T)] for T in Ts]
    n = 10
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(A[r][col]))
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [x / pv for x in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                A[r] = [u - f * v for u, v in zip(A[r], A[col])]
    cf = [A[i][n] for i in range(n)]
    return cf[0] / (PI * PI), cf[1], cf[3], cf[4], cf[5]


# ---------------------------------------------------------------------------------------------- STEP 3: linear algebra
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


def family(expr):
    sg, a, b, syms = expr
    g = 0
    for (s, c, d, off, e) in syms:
        g = gcd(g, d)
    out = []
    for offs in product((0, 1), repeat=len(syms)):
        new = tuple((s, c, d, o, e) for (s, c, d, _, e), o in zip(syms, offs))
        for j in range(-JWIN, JWIN + 1):
            b2 = b + 2 * g * j
            if a + b2 >= 0:
                out.append((sg, a, b2, new))
    return out


# ------------------------------------------------------------------------------------------- STEP 4: Bailey inversion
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


# ---------------------------------------------------------------------------------------------------------------- main
def main():
    say("== the 116 NOT REDUCED series of Task 1: exact list, reductions to library objects, independent objects, Bailey inversion ==")
    say("\n-- STEP 1: exact list --")
    ids, rows = read_task1(TASK1_LOG)
    say("  Task 1 log: %s;  ids on the line 'left with no relation': %d;  of these printed in full in the log: %d"
        % (TASK1_LOG, len(ids), sum(1 for i in ids if i in rows)))
    if len(ids) != 116 or any(i not in rows for i in ids):
        say("  STOP: the log does not list 116 series in full.")
        return
    names = H.build_names()
    parents, neighbours = RC.generator_objects(names)
    gen = [nb for nb in neighbours if nb["cls"] == "M" and not nb["label"]]
    ga = RC.grammar_a_targets(names)[0]
    built = {}
    for i, nb in enumerate(gen, 1):
        built["G%02d" % i] = (nb["expr"], H.show(*nb["expr"]))
    for i, t in enumerate(ga, 1):
        built["A%02d" % i] = (t["expr"], t["text"])
    bad = [i for i in ids if " ".join(built[i][1].split()) != rows[i][0]]
    say("  every one of the 116 rebuilt from the project's code with the same text as in the log: %s   (%.0fs)" % (not bad, time.time() - T0))
    if bad:
        say("  STOP: mismatch for %s" % bad)
        return
    targets = [{"id": i, "expr": built[i][0], "text": rows[i][0], "src": rows[i][1], "U": H.gseries(*built[i][0], NV)} for i in ids]
    targets.sort(key=lambda t: (len(t["expr"][3]), len(t["text"]), t["id"]))          # cleanest first: fewest symbols, shortest text
    with open("ramanujan_116_list.txt", "w") as f:
        f.write("# the 116 series left NOT REDUCED by Task 1, cleanest first (fewest q-Pochhammer symbols, then shortest text)\n")
        f.write("# id | series (sum over n >= 0) | source\n")
        for t in targets:
            f.write("%s | %s | %s\n" % (t["id"], t["text"], t["src"]))
    say("  list written to ramanujan_116_list.txt (cleanest first)")

    say("\n-- STEP 2: one or two library objects --")
    pool = RC.build_pool(parents, neighbours)
    base = list(pool.obj)
    for key in base:
        v = pool.obj[key]
        for m in DIL:
            pool.add(v["kind"], "[" + v["name"] + "](q^%d)" % m, lambda N, f=v["f"], m=m: dilm(f(N // m + 1), m, N))
    say("  pool: %d objects of Task 1, %d after closure under q -> q^m, m in %s   (%.0fs)" % (len(base), len(pool.obj), DIL, time.time() - T0))
    keydict = {}
    order = sorted(base, key=lambda k: RC.RANK[pool.obj[k]["kind"]]) + [k for k in pool.obj if k not in set(base)]
    for key in order:
        for k in keys_of(pool.obj[key]["f"](NK + 10), range(0, 7)):
            keydict.setdefault(k, []).append(key)
    k1ser = {key: pool.obj[key]["f"](NK + PD) for key in base}
    say("  hashing done: %d keys   (%.0fs)\n" % (len(keydict), time.time() - T0))

    def match_one(V, drops):
        """V = c2 q^s2 K + L ?  V a list of NV+1 integers"""
        seen = set()
        for k in keys_of(V[:NK + PD], drops):
            for key in keydict.get(k, ()):
                if key in seen:
                    continue
                seen.add(key)
                r = exact_laurent(V, pool.long(key))
                if r:
                    return key, r
        return None

    status = {}                                             # id -> (code, detail)
    for t in targets:
        U = t["U"]
        r = match_one(U, range(0, PD))
        if r:
            key, (c2, s2, L) = r
            o = pool.obj[key]
            status[t["id"]] = ("SAME", "U = " + obj_text(c2, s2, o["kind"], o["name"], L))
            say("  %s SAME      %s   <- %s\n        %s" % (t["id"], t["text"], t["src"], status[t["id"]][1]))
            continue
        hit = None
        for j in (1, 2, 3, 4):
            for e in (1, -1):
                V = [U[i] + (e * U[i - j] if i >= j else 0) for i in range(NV + 1)]
                r = match_one(V, range(0, PD))
                if r:
                    hit = (j, e, r)
                    break
            if hit:
                break
        if hit:
            j, e, (key, (c2, s2, L)) = hit
            o = pool.obj[key]
            status[t["id"]] = ("RATIONAL", "(1 %s %s) U = %s" % ("+" if e > 0 else "-", mono(j), obj_text(c2, s2, o["kind"], o["name"], L)))
            say("  %s RATIONAL  %s   <- %s\n        %s" % (t["id"], t["text"], t["src"], status[t["id"]][1]))
    say("  (single-object tests done, %.0fs)\n" % (time.time() - T0))

    for t in targets:                    # infinite products, after undilation q^m -> q and/or a shift of the summation index
        if t["id"] in status:
            continue
        m = 0
        for k, x in enumerate(t["U"]):
            if x:
                m = gcd(m, k)
        m = max(m, 1)
        W = H.gseries(*t["expr"], 400 * m + 8)[::m] if m > 1 else t["U"]
        hit = None
        for sft in (0, 1, 2, 3):
            for cs in (product((-2, -1, 0, 1, 2), repeat=sft - 1) if sft else [()]):
                pf = product_form(list(W[:401]) if sft == 0 else ([1] + list(cs) + list(W[:401 - sft])))
                if pf:
                    hit = (sft, cs, pf)
                    break
            if hit:
                break
        if hit:
            sft, cs, (T, a) = hit
            lhs = "W" if sft == 0 else "1%s + %s W" % ("".join(" %s %s%s" % ("+" if c > 0 else "-", "" if abs(c) == 1 else abs(c), mono(j + 1))
                                                              for j, c in enumerate(cs) if c), mono(sft))
            status[t["id"]] = ("PRODUCT", "U(q) = W(q^%d);  %s = %s   (exponents checked to q^400)" % (m, lhs, product_text(T, a)))
            say("  %s PRODUCT   %s   <- %s\n        %s" % (t["id"], t["text"], t["src"], status[t["id"]][1]))
    byid = {t["id"]: t for t in targets}
    # Lambert-type series: the summand contains 1/(1 -+ q^(2n+1)); expand it as a geometric series and sum over n by Euler's
    # identities  sum q^(n^2) z^n/(q^2;q^2)_n = (-zq;q^2)_inf,  sum q^(n(n-1)/2) z^n/(q;q)_n = (-z;q)_inf
    LAMBERT = {"G47": ((-1, 1, 2), (1, 0, 2, ((-1, 1, 2, 1, -1),)), "(-q;q^2)_inf", "sum_k q^k / (-q;q^2)_{k+1}"),
               "G75": ((1, 1, 2), (-1, 0, 2, ((1, 1, 2, 1, -1),)), "(q;q^2)_inf", "sum_k (-q)^k / (q;q^2)_{k+1}"),
               "G31": ((-1, 1, 1), (1, 0, 2, ((-1, 1, 2, 1, -1), (-1, 2, 2, 0, -1))), "(-q;q)_inf", "sum_k q^k / (-q;q)_{2k+1}"),
               "G34": ((-1, 1, 1), (1, 0, 2, ((-1, 1, 2, 0, -1), (-1, 2, 2, 0, -1))), "(-q;q)_inf", "sum_k q^k / (-q;q)_{2k}")}
    for i, (pr, inner, ptxt, itxt) in LAMBERT.items():
        t = byid.get(i)
        if t is None or i in status:
            continue
        S = H.gseries(*inner, NV)
        if mul(inf_prod(*pr, NV), S, NV)[:HI] == t["U"][:HI]:
            nzs = dict((k, x) for k, x in enumerate(S[:140]) if x)
            status[i] = ("LAMBERT", "U = %s * %s   (exact to q^%d);  the inner sum is of class %s, %d nonzero coefficients below q^140: %s ..."
                         % (ptxt, itxt, HI - 1, R.stage1(S[:R.N + 1])[0], len(nzs), pstr(dict(sorted(nzs.items())[:9]))))
            say("  %s LAMBERT   %s   <- %s\n        %s" % (i, t["text"], t["src"], status[i][1]))

    for t in ([] if FAST else targets):
        if t["id"] in status:
            continue
        U = t["U"]
        best = None
        for k1, s1 in k1ser.items():
            r1 = RC.RANK[pool.obj[k1]["kind"]]
            for tt in range(-3, 4):
                a, b = max(0, -tt), max(0, tt)
                for c in COEF:
                    c2i = int(2 * c)
                    D = [(2 * U[i - a] if i >= a else 0) - (c2i * s1[i - b] if i >= b else 0) for i in range(NK + PD)]
                    for k in keys_of(D, range(0, 5)):
                        cand = keydict.get(k)
                        if not cand:
                            continue
                        K1 = pool.long(k1)
                        V = [(Fraction(U[i - a]) if i >= a else 0) - (c * K1[i - b] if i >= b else 0) for i in range(NV + 1)]
                        for k2 in cand[:4]:
                            r = exact_laurent(V, pool.long(k2))
                            if r:
                                score = (r1 + RC.RANK[pool.obj[k2]["kind"]], abs(tt) + abs(r[1]) + len(r[2]), abs(c) + abs(r[0]))
                                if best is None or score < best[0]:
                                    best = (score, tt, c, k1, r, k2)
                                break
                        break
        if best:
            _, tt, c, k1, (c2, s2, L), k2 = best
            a = max(0, -tt)
            o1, o2 = pool.obj[k1], pool.obj[k2]
            status[t["id"]] = ("TWO-TERM", "%sU = %s\n          + %s" % ((mono(a) + " ") if a else "", obj_text(c, max(0, tt), o1["kind"], o1["name"], None),
                                                                      obj_text(c2, s2, o2["kind"], o2["name"], L)))
            say("  %s TWO-TERM  %s   <- %s\n        %s" % (t["id"], t["text"], t["src"], status[t["id"]][1]))
    say("  (two-term test %s, %.0fs)" % ("SKIPPED (R116_FAST)" if FAST else "done", time.time() - T0))
    say("  STEP 2: %s, left %d" % (", ".join("%s %d" % (k, sum(1 for v in status.values() if v[0] == k)) for k in REDUCED[:-1]), 116 - len(status)))

    say("\n-- STEP 3: contiguity families (relations with coefficients in Z[q], degree <= %d, verified to q^%d) --" % (DMAX, HI - 1))
    tkeys = {}
    for t in targets:
        for k in keys_of(t["U"][:NK + PD], range(0, 7)):
            tkeys.setdefault(k, []).append(t)
    open_ids = set()
    mirror = {}
    for t in targets:
        Um = [(-x if i & 1 else x) for i, x in enumerate(t["U"])]
        for u in targets:
            if u is not t and u["U"] == Um:
                mirror[t["id"]] = u["id"]
    nfam = {}
    for t in targets:
        if t["id"] in status:
            continue
        U = t["U"]
        cands, seen = [], set()
        for ex in family(t["expr"]):
            try:
                s = H.gseries(*ex, NK + PD + 6)
            except ZeroDivisionError:
                continue
            ks = keys_of(s[:NK + PD], range(0, PD))
            if not any((k in keydict or k in tkeys) for k in ks):
                if s[0] == 1 and product_form(s, N=140, maxT=48):
                    V = H.gseries(*ex, NV)
                    pf = product_form(V[:401])
                    if pf and ("product", tuple(V[:60])) not in seen:
                        seen.add(("product", tuple(V[:60])))
                        cands.append({"V": V, "obj": ("product", None), "kind": "product", "name": product_text(*pf),
                                      "rel": (Fraction(1), 0, {}), "ex": ex, "dist": abs(ex[2] - t["expr"][2])})
                continue
            V = H.gseries(*ex, NV)
            if exact_laurent(V, U):
                continue
            found = None
            for k in ks:
                for key in keydict.get(k, ()):
                    r = exact_laurent(V, pool.long(key))
                    if r:
                        o = pool.obj[key]
                        found = (("pool", key), o["kind"], o["name"], r)
                        break
                if found:
                    break
            if not found:
                for k in ks:
                    for u in tkeys.get(k, ()):
                        if u is t:
                            continue
                        r = exact_laurent(V, u["U"])
                        if r:
                            st = status.get(u["id"])
                            if st and st[0] in REDUCED:
                                kind = "reduced target"
                            elif u["id"] in open_ids:
                                kind = "open target"                 # only targets that were examined before this one and stayed open
                            else:
                                continue
                            found = (("target", u["id"]), kind, u["id"] + ": " + u["text"], r)
                            break
                    if found:
                        break
            if not found or found[0] in seen:
                continue
            seen.add(found[0])
            cands.append({"V": V, "obj": found[0], "kind": found[1], "name": found[2], "rel": found[3], "ex": ex,
                          "dist": abs(ex[2] - t["expr"][2])})
        cands.sort(key=lambda c: (RANKX[c["kind"]], c["dist"]))
        known = [c for c in cands if c["kind"] != "open target"]
        nfam[t["id"]] = (len(known), len(cands) - len(known))
        res = find_relation(U, known) if known else None
        code = "FAMILY"
        if res is None and len(cands) > len(known):
            res = find_relation(U, cands, need_open=True)
            code = "DEPENDENT"
        if res is None:
            open_ids.add(t["id"])
            continue
        used, polys, rem = res
        lines = [rel_text(polys, rem)]            # the relation is p0 U + sum p_k M_k = rem, printed as p0 U = sum (-p_k) M_k + rem
        for i, c in enumerate(used, 1):
            lines.append("  M%d = %s  = %s" % (i, H.show(*c["ex"]), obj_text(c["rel"][0], c["rel"][1], c["kind"], c["name"], c["rel"][2])))
        opens = [c["obj"][1] for c in used if c["kind"] == "open target"]
        status[t["id"]] = (code, "\n          ".join(lines), opens)
        say("  %s %-9s %s   <- %s\n        %s" % (t["id"], code, t["text"], t["src"], status[t["id"]][1]))
    for t in targets:                                        # mirror images inherit
        i = t["id"]
        if i in mirror and (i not in status or status[i][0] == "DEPENDENT"):
            j = mirror[i]
            if j in status and status[j][0] in REDUCED:
                status[i] = ("FAMILY", "mirror image (q -> -q) of %s, which is reduced" % j)
                say("  %s FAMILY    %s   <- %s\n        %s" % (i, t["text"], t["src"], status[i][1]))
    indep, seenm = [], set()
    for t in targets:
        i = t["id"]
        if i in status:
            continue
        if i in mirror and (mirror[i] in seenm or status.get(mirror[i], ("",))[0] == "DEPENDENT"):
            status[i] = ("MIRROR", "mirror image (q -> -q) of %s%s" % (mirror[i], "" if mirror[i] in seenm else ", which is DEPENDENT"), [mirror[i]])
            continue
        seenm.add(i)
        indep.append(t)
    cnt = {}
    for v in status.values():
        cnt[v[0]] = cnt.get(v[0], 0) + 1
    say("\n  STEP 3 done (%.0fs).  Of the 116:  %s  (= %d reduced to library objects);"
        % (time.time() - T0, ", ".join("%s %d" % (k, cnt.get(k, 0)) for k in REDUCED), sum(cnt.get(k, 0) for k in REDUCED)))
    say("  DEPENDENT on open targets %d, MIRROR of an open target %d, OPEN and independent under these tests %d"
        % (cnt.get("DEPENDENT", 0), cnt.get("MIRROR", 0), len(indep)))
    say("  open, independent (cleanest first; [k library members, m open targets found in its family]):")
    for t in indep:
        say("  %s  %-76s [%d, %d]  <- %s" % (t["id"], t["text"], nfam[t["id"]][0], nfam[t["id"]][1], t["src"]))

    say("\n-- STEP 4: Bailey inversion (alpha_n for n <= %d, %d splits, %d normalisations) --" % (NB, len(SPLITS), len(VARIANTS)))
    control = [("Rogers-Ramanujan G(q) = sum q^(n^2)/(q;q)_n", (1, 2, 0, ((1, 1, 1, 0, -1),))),
               ("f0(q), 5th order = sum q^(n^2)/(-q;q)_n", (1, 2, 0, ((-1, 1, 1, 0, -1),))),
               ("f(q), 3rd order = sum q^(n^2)/(-q;q)_n^2", (1, 2, 0, ((-1, 1, 1, 0, -2),))),
               ("psi1(q), 5th order = sum q^(n(n+1)/2) (-q;q)_n", (1, 1, 1, ((-1, 1, 1, 0, 1),))),
               ("F0(q), 7th order = sum q^(n^2) (q;q)_n/(q;q)_2n", (1, 2, 0, ((1, 1, 1, 0, 1), (1, 1, 2, 0, -1), (1, 2, 2, 0, -1))))]

    def report(tag, expr):
        tested, hits = bailey_scan(expr)
        if not hits:
            say("  %s: no short alpha_n in %d splits" % (tag, tested))
            return 0
        for sp, var, shapes, polys in hits[:2]:
            say("  %s: SHORT  [%s]  for  %s" % (tag, split_text(sp), variant_text(var)))
            say("        number of terms, n = 1..%d: %s;  largest coefficient: %d" % (NB, [x[0] for x in shapes], max(x[1] for x in shapes)))
            for n in (1, 2, 3):
                say("        n = %d: %s" % (n, alpha_text(*polys[n - 1])))
        return len(hits)

    say("  control (known cases):")
    for nm, ex in control:
        report(nm, ex)
    say("  the open series:")
    nhit, bailey = 0, {}
    for t in targets:
        st = status.get(t["id"])
        if st and st[0] != "DEPENDENT":
            continue
        h = report(t["id"] + "  " + t["text"], t["expr"])
        bailey[t["id"]] = h
        if h:
            nhit += 1
    say("  STEP 4 done (%.0fs): open series with a short alpha_n: %d" % (time.time() - T0, nhit))

    say("\n-- STEP 5: growth exponent at the cusps q -> 1 and q -> -1 --")
    say("  For a series with positive terms on 0 < q < 1,  t log U(e^-t) -> max_{0<z<=1} V(z)  as t -> 0+  (Laplace's method on the summand at n = -ln z / t),")
    say("  V(z) = -(a/2) ln^2 z + sum_i (e_i/d_i) (Li2(s_i z^d_i) - Li2(s_i)).   kappa = max V / pi^2.   The same for U(-q) when its terms are positive.")
    say("  The holomorphic part of a (mock) modular form grows like exp(4 pi^2 Delta / t) with Delta rational, so kappa must be rational at every cusp.")
    say("  kappa = 0 means no exponential growth: the test says nothing.  'NOT RATIONAL' = no p/q with q <= 3000 within 1e-30 (numerical, not a proof).")
    getcontext().prec = 50
    PI = dpi()

    def kappas(expr):
        out = []
        for cusp, E in pos_forms(expr):
            k, z = growth(E, PI)
            if z is None:
                out.append((cusp, E, 0, "kappa = 0"))
                continue
            r = as_rational(k)
            if r:
                out.append((cusp, E, r, "kappa = %d/%d" % r))
            else:
                out.append((cusp, E, "irrational", "kappa = %s NOT RATIONAL" % str(k)[:24]))
        return out

    def ktext(ks):
        return ";  ".join("%s: %s" % (c, txt) for c, E, v, txt in ks) if ks else "not tested (signs)"

    control5 = [("Rogers-Ramanujan G(q)", (1, 2, 0, ((1, 1, 1, 0, -1),))),
                ("psi1(q), 5th order", (1, 1, 1, ((-1, 1, 1, 0, 1),))),
                ("phi0(q), 5th order = sum q^(n^2) (-q;q^2)_n", (1, 2, 0, ((-1, 1, 2, 0, 1),))),
                ("rho(q), 6th order = sum q^(n(n+1)/2) (-q;q)_n/(q;q^2)_{n+1}", (1, 1, 1, ((-1, 1, 1, 0, 1), (1, 1, 2, 1, -1)))),
                ("omega(q), 3rd order = sum q^(2n^2+2n)/(q;q^2)_{n+1}^2", (1, 4, 4, ((1, 1, 2, 1, -2),))),
                ("Nahm sum, A = 3/2: sum q^((3n^2+n)/2)/(q;q)_n  (not modular)", (1, 3, 1, ((1, 1, 1, 0, -1),)))]
    say("  control:")
    for nm, ex in control5:
        say("  %-66s %s" % (nm, ktext(kappas(ex))))
    say("  the series not reduced:")
    kap = {}
    for t in targets:
        st = status.get(t["id"])
        if st and st[0] in REDUCED:
            continue
        kap[t["id"]] = kappas(t["expr"])
        say("  %s  %-76s %s" % (t["id"], t["text"], ktext(kap[t["id"]])))
    for i in list(kap):                                      # a mirror image is the same function at the other cusp
        j = mirror.get(i)
        if j in kap:
            seen_c = {c for c, E, v, txt in kap[i]}
            for c, E, v, txt in kap[j]:
                c2 = "q -> -1" if c == "q -> 1" else "q -> 1"
                if c2 not in seen_c:
                    kap[i] = kap[i] + [(c2, E, v, txt)]
    ruled = {i for i, ks in kap.items() if any(v == "irrational" for c, E, v, txt in ks)}
    posi = {i for i, ks in kap.items() if i not in ruled and any(isinstance(v, tuple) for c, E, v, txt in ks)}
    say("  STEP 5 done (%.0fs): of the %d series not reduced:  kappa not rational at some cusp %d;  kappa rational and positive at some cusp, never irrational %d;"
        % (time.time() - T0, len(kap), len(ruled), len(posi)))
    say("  no exponential growth at the cusps tested %d" % (len(kap) - len(ruled) - len(posi)))

    say("\n-- STEP 6: the expansion at the cusp to all orders (only where kappa is rational and positive) --")
    say("  If U = q^delta x (mock) modular form and kappa > 0, then  ln U(e^-t) - kappa pi^2/t = w ln t + c0 + c1 t + (exponentially small):  c2 = c3 = ... = 0.")
    say("  U is evaluated at t = 1/T, nine values T0 .. 2 T0 with kappa pi^2 T0 >= 400, to 90 digits; w, c0, .., c7 are fitted.  PASS: |c2| < 1e-12 and |c3| < 1e-8.")
    say("  Every member of the contiguity family (offsets in {0,1}, b + 2 g j, |j| <= %d) is tested, since a combination of two modular members with" % JWIN)
    say("  polynomial coefficients does not pass.")
    getcontext().prec = 90
    PI = dpi()
    cache = {}

    def cusp_report(tag, expr, ks):
        passed_any, own_pass = [], None
        for cusp, E, v, txt in ks:
            if not isinstance(v, tuple):
                continue
            res = cusp_test(E, v, PI, cache)
            own = res.get((tuple(o for (s, c, d, o, e) in E[3]), 0))
            g = 0
            for (s, c, d, off, e) in E[3]:
                g = gcd(g, d)
            good = [(offs, j) for (offs, j), (w, c1, c2, c3) in sorted(res.items()) if abs(c2) < Dm("1e-12") and abs(c3) < Dm("1e-8")]
            if own:
                own_pass = bool(own_pass) or ((tuple(o for (s, c, d, o, e) in E[3]), 0) in good)
                say("  %s  [%s, %s]  w = %.4f  c1 = %.6f  c2 = %.3e  c3 = %.3e   %s" % (tag, cusp, txt, own[0], own[1], own[2], own[3],
                    "PASS" if (tuple(o for (s, c, d, o, e) in E[3]), 0) in good else "fail"))
            for offs, j in good:
                mem = (1, E[1], E[2] + 2 * g * j, tuple((s, c, d, o, e) for (s, c, d, _, e), o in zip(E[3], offs)))
                w, c1, c2, c3 = res[(offs, j)]
                passed_any.append((cusp, mem))
                mm = match_one(H.gseries(*mem, NV), range(0, PD))
                lib = "not in the library" if mm is None else "= " + obj_text(mm[1][0], mm[1][1], pool.obj[mm[0]]["kind"], pool.obj[mm[0]]["name"][:70], mm[1][2])
                say("        member that passes%s: %s   (w = %.3f, c1 = %.6f)   %s" % (" [series in -q]" if cusp == "q -> -1" else "", H.show(*mem), w, c1, lib))
            if not good:
                say("        no member of the family passes (%d members tested)" % len(res))
        return own_pass, passed_any

    say("  control:")
    for nm, ex in control5[:5] + [("sum q^(n^2+n) (-q;q^2)_n  (= A12)", (1, 2, 2, ((-1, 1, 2, 0, 1),)))]:
        cusp_report(nm, ex, kappas(ex))
    say("  the series not reduced, not ruled out in STEP 5, with kappa > 0:")
    c6 = {}
    for t in targets:
        if t["id"] in posi:
            c6[t["id"]] = cusp_report(t["id"] + "  " + t["text"], t["expr"], kap[t["id"]])
    own_ok = [i for i, v in c6.items() if v[0]]
    fam_ok = [i for i, v in c6.items() if v[1] and not v[0]]
    say("  STEP 6 done (%.0fs): of %d series:  the series itself passes %d %s;  only other members of its family pass %d %s;  no member passes %d"
        % (time.time() - T0, len(c6), len(own_ok), own_ok, len(fam_ok), fam_ok, len(c6) - len(own_ok) - len(fam_ok)))

    say("\n-- STEP 7: the same test at q = zeta e^-t, zeta = exp(2 pi i/k), k = 2, 3, 4, 5, 6, 8, 10, 12, 16 --")
    say("  for the series that STEP 5 and STEP 6 could not test (no exponential growth at q -> 1, -1) and, as a confirmation, for those that passed.")
    say("  ln |U(zeta e^-t)| = A/t + w ln t + c0 + c1 t + ..., all ten coefficients fitted (A is not known in advance); kappa = A/pi^2.")
    say("  Growth is looked for with t = 1/300, 1/600; if A < 0.006 the cusp is skipped.  PASS at a cusp: |c2| < 1e-8 and |c3| < 1e-5.")
    say("  After a failure at some k <= 8 the cusps k = 5, 10, 12, 16 are not examined.")

    def cusp7(tag, expr, ks=(2, 3, 4, 6, 8, 5, 10, 12, 16)):
        res = {}
        for k in ks:
            if k in (5, 10, 12, 16) and res and not all(res.values()):
                break
            r = other_cusp(expr, k, PI)
            if r is None:
                continue
            kp, w, c1, c2, c3 = r
            if kp <= 0 or abs(w) > 3:                       # the ten-point fit is ill-conditioned when there is no clean exponential growth
                say("  %s  [k = %d]  no clean exponential growth (fit not meaningful); cusp not counted" % (tag, k))
                continue
            rat = as_rational(kp, 2000, Dm("1e-12"))
            ok = abs(c2) < Dm("1e-8") and abs(c3) < Dm("1e-5")
            res[k] = ok
            say("  %s  [k = %d]  kappa = %s  w = %.4f  c1 = %.6f  c2 = %.3e  c3 = %.3e   %s"
                % (tag, k, ("%d/%d" % rat) if rat else ("%.12f" % kp), w, c1, c2, c3, "PASS" if ok else "fail"))
        if not res:
            say("  %s  no exponential growth at k = %s" % (tag, ", ".join(map(str, sorted(ks)))))
        return res

    say("  control:")
    cusp7("f(q), 3rd order = sum q^(n^2)/(-q;q)_n^2", (1, 2, 0, ((-1, 1, 1, 0, -2),)))
    cusp7("f0(q), 5th order = sum q^(n^2)/(-q;q)_n", (1, 2, 0, ((-1, 1, 1, 0, -1),)))
    cusp7("phi(q), 3rd order = sum q^(n^2)/(-q^2;q^2)_n", (1, 2, 0, ((-1, 2, 2, 0, -1),)))
    cusp7("sum q^(n^2+n) (-q;q^2)_n  (= A12, not modular by STEP 6)", (1, 2, 2, ((-1, 1, 2, 0, 1),)))
    say("  the series:")
    c7 = {}
    for t in targets:
        i = t["id"]
        if i in kap and i not in ruled and (i not in c6 or c6[i][0]):
            c7[i] = cusp7(i + "  " + t["text"], t["expr"])
    say("  STEP 7 done (%.0fs): %d series examined;  fail at some cusp %d;  pass at every cusp with growth %d;  no growth at any cusp tested %d"
        % (time.time() - T0, len(c7), sum(1 for v in c7.values() if v and not all(v.values())), sum(1 for v in c7.values() if v and all(v.values())),
           sum(1 for v in c7.values() if not v)))

    say("\n-- SUMMARY --")
    cnt = {}
    for t in targets:
        c = status.get(t["id"], ("OPEN",))[0]
        cnt[c] = cnt.get(c, 0) + 1
    say("  " + ",  ".join("%s %d" % (k, cnt.get(k, 0)) for k in REDUCED + ("DEPENDENT", "MIRROR", "OPEN")))
    nred = sum(cnt.get(k, 0) for k in REDUCED)
    say("  reduced to objects of the library: %d;   not reduced: %d  (independent %d, dependent on those %d, mirror images %d)"
        % (nred, 116 - nred, cnt.get("OPEN", 0), cnt.get("DEPENDENT", 0), cnt.get("MIRROR", 0)))
    verdict = {}
    for t in targets:
        i = t["id"]
        if i not in kap:
            continue
        if i in ruled:
            verdict[i] = "RULED OUT (kappa not rational)"
        elif i in c6 and not c6[i][0]:
            verdict[i] = "FAILS the cusp test; modular members in its family" if c6[i][1] else "FAILS the cusp test; no modular member in its family"
        elif c7.get(i) and not all(c7[i].values()):
            verdict[i] = "FAILS the cusp test at k = %s" % ", ".join(str(k) for k, ok in sorted(c7[i].items()) if not ok)
        elif i in c6 or c7.get(i):
            verdict[i] = "PASSES the cusp test at every cusp with growth (%s)" % ", ".join([c for c, E, v, txt in kap[i] if isinstance(v, tuple)] * (i in c6)
                                                                                           + ["k = %d" % k for k in sorted(c7.get(i, {}))])
        else:
            verdict[i] = "NOT TESTABLE (no exponential growth at the cusps tested)"
    vc = {}
    for v in verdict.values():
        vc[v] = vc.get(v, 0) + 1
    for k in sorted(vc):
        say("  %-62s %d" % (k, vc[k]))
    with open("ramanujan_116_status.txt", "w") as f:
        f.write("# id | status | series | source | growth exponent | modularity test | detail\n")
        for t in targets:
            st = status.get(t["id"], ("OPEN", ""))
            f.write("%s | %s | %s | %s | %s | %s | %s\n" % (t["id"], st[0], t["text"], t["src"], ktext(kap[t["id"]]) if t["id"] in kap else "",
                                                          verdict.get(t["id"], ""), " ".join(st[1].split())))
    say("\n  status of all 116 written to ramanujan_116_status.txt")
    say("  total %.0fs" % (time.time() - T0))


if __name__ == "__main__":
    main()
