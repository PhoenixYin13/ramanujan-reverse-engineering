"""ramanujan_hypotheses.py - three explicit discovery procedures (H1, H2, H3) run as blind simulators.

Pure standard library (decimal, fractions, itertools). Run:  python3 ramanujan_hypotheses.py   (about 4 minutes)

Design rule: no simulator receives a target formula. Each one gets only objects Ramanujan demonstrably had
(a table of p(n), theta series, the duality formula, Eisenstein series, an Eulerian q-series grammar) plus a search
rule fixed on "training" cases. The five hold-out formulas are written down once, in main(), and are used only to
score what the simulators printed.
"""

# ============================================================================================================
# module: qlib.py
# ============================================================================================================
# qlib.py - shared primitives (pure standard library): exact q-series, Decimal analysis, lattice reduction.
import math
from decimal import Decimal as D, getcontext, localcontext
from fractions import Fraction as Fr

# ----------------------------------------------------------------------------- exact power series (lists of ints)
def s_mul(a, b, N):
    out = [0] * (N + 1)
    for i, x in enumerate(a):
        if x == 0: continue
        for j, y in enumerate(b[:N + 1 - i]):
            if y: out[i + j] += x * y
    return out

def s_inv(a, N):                  # 1/a for a[0] == 1 (integer coefficients)
    out = [0] * (N + 1); out[0] = 1
    for n in range(1, N + 1):
        out[n] = -sum(a[k] * out[n - k] for k in range(1, n + 1) if k < len(a) and a[k])
    return out

def s_pow(a, e, N):
    out = [0] * (N + 1); out[0] = 1
    base = a[:]
    while e:
        if e & 1: out = s_mul(out, base, N)
        base = s_mul(base, base, N); e >>= 1
    return out

def s_shift(a, k, N):             # q^k * a
    return ([0] * k + a)[:N + 1] + [0] * max(0, k - 0 - len(a) + 1 if False else 0)

def phi_series(m, sign, N):       # phi(sign * q^m) = sum_{k in Z} (sign q^m)^{k^2}
    out = [0] * (N + 1); out[0] = 1; k = 1
    while m * k * k <= N:
        out[m * k * k] += 2 * (sign ** k if sign == -1 else 1); k += 1
    return out

def psi_series(m, N):             # psi(q^m) = sum_{k>=0} q^{m k(k+1)/2}
    out = [0] * (N + 1); k = 0
    while m * k * (k + 1) // 2 <= N:
        out[m * k * (k + 1) // 2] += 1; k += 1
    return out

def euler_series(m, N):           # (q^m;q^m)_inf by the pentagonal number theorem
    out = [0] * (N + 1); k = 0
    while True:
        e1 = m * k * (3 * k - 1) // 2; e2 = m * k * (3 * k + 1) // 2
        if e1 > N: break
        s = -1 if k % 2 else 1
        out[e1] += s
        if k and e2 <= N: out[e2] += s
        k += 1
    return out

def chi_series(m, N):             # chi(q^m) = (-q^m; q^{2m})_inf
    out = [0] * (N + 1); out[0] = 1; k = 0
    while m * (2 * k + 1) <= N:
        e = m * (2 * k + 1)
        for i in range(N, e - 1, -1): out[i] += out[i - e]
        k += 1
    return out

def partitions(N):
    p = [0] * (N + 1); p[0] = 1
    for n in range(1, N + 1):
        s = 0; k = 1
        while True:
            g1 = k * (3 * k - 1) // 2; g2 = k * (3 * k + 1) // 2
            if g1 > n: break
            sg = 1 if k % 2 else -1
            s += sg * p[n - g1]
            if g2 <= n: s += sg * p[n - g2]
            k += 1
        p[n] = s
    return p

def prodmake(F, N, bound=40):     # exponents a_n in F = prod (1-q^n)^(-a_n); None if they blow up
    L = [0] * (N + 1); a = [0] * (N + 1)
    for n in range(1, N + 1):
        L[n] = n * F[n] - sum(L[k] * F[n - k] for k in range(1, n))
        s = L[n] - sum(d * a[d] for d in range(1, n) if n % d == 0)
        a[n] = s // n
        if abs(a[n]) > bound: return None
    return a

def period_of(a, N, maxT=60):
    for T in range(1, maxT + 1):
        if 4 * T <= N and all(a[n] == a[n + T] for n in range(1, N - T + 1)): return T
    return None

# ----------------------------------------------------------------------------- exact linear algebra
def left_nullspace(rows):
    """rows: list of integer vectors. Returns a basis (integer vectors c) of {c : sum_i c_i rows[i] = 0}."""
    m = len(rows); n = len(rows[0])
    A = [[Fr(x) for x in r] + [Fr(1 if i == j else 0) for j in range(m)] for i, r in enumerate(rows)]
    piv_row = 0
    for col in range(n):
        pr = next((r for r in range(piv_row, m) if A[r][col] != 0), None)
        if pr is None: continue
        A[piv_row], A[pr] = A[pr], A[piv_row]
        pv = A[piv_row][col]
        for r in range(piv_row + 1, m):
            if A[r][col] != 0:
                f = A[r][col] / pv
                A[r] = [x - f * y for x, y in zip(A[r], A[piv_row])]
        piv_row += 1
        if piv_row == m: break
    basis = []
    for r in range(piv_row, m):
        c = A[r][n:]
        den = 1
        for x in c: den = den * x.denominator // math.gcd(den, x.denominator)
        c = [int(x * den) for x in c]
        g = 0
        for x in c: g = math.gcd(g, x)
        basis.append([x // g for x in c])
    return basis

def lll(B, delta=Fr(3, 4)):
    n = len(B); m = len(B[0]); B = [list(r) for r in B]
    def gs():
        Bs = []; mu = [[Fr(0)] * n for _ in range(n)]
        for i in range(n):
            v = [Fr(x) for x in B[i]]
            for j in range(i):
                mu[i][j] = sum(B[i][k] * Bs[j][k] for k in range(m)) / sum(x * x for x in Bs[j])
                v = [v[k] - mu[i][j] * Bs[j][k] for k in range(m)]
            Bs.append(v)
        return Bs, mu
    Bs, mu = gs(); k = 1
    while k < n:
        for j in range(k - 1, -1, -1):
            r = round(mu[k][j])
            if r:
                B[k] = [B[k][t] - r * B[j][t] for t in range(m)]; Bs, mu = gs()
        if sum(x * x for x in Bs[k]) >= (delta - mu[k][k - 1] ** 2) * sum(x * x for x in Bs[k - 1]):
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]; Bs, mu = gs(); k = max(k - 1, 1)
    return B

def int_relation(xs, digits):
    """Shortest integer relation among Decimals xs, using `digits` decimal digits of each. Returns (coeffs, residual)."""
    Cs = 10 ** digits; n = len(xs); B = []
    for i, x in enumerate(xs):
        row = [0] * n + [int((x * Cs).to_integral_value())]; row[i] = 1; B.append(row)
    R = sorted(lll(B), key=lambda v: sum(t * t for t in v))
    return R[0][:n], R[0][n]

def minpoly(x, deg, digits):
    c, res = int_relation([x ** k for k in range(deg + 1)], digits)
    return c, res

# ----------------------------------------------------------------------------- Decimal analysis
def setprec(p): getcontext().prec = p
def eps(extra=3): return D(10) ** (-(getcontext().prec + extra))

def dpi():
    p0 = getcontext().prec
    with localcontext() as ctx:
        ctx.prec = p0 + 15
        a = D(1); b = D(1) / D(2).sqrt(); t = D(1) / D(4); p = D(1)
        for _ in range(int(math.log2(p0 + 15)) + 3):
            an = (a + b) / 2; b = (a * b).sqrt(); t -= p * (a - an) * (a - an); a = an; p *= 2
        r = (a + b) * (a + b) / (4 * t)
    return +r

def d_phi(q):
    s = D(1); n = 1; e = eps()
    while True:
        t = q ** (n * n)
        if abs(t) < e: break
        s += 2 * t; n += 1
    return s

def d_qpoch(a, q):                # (a;q)_inf
    p = D(1); t = D(a); e = eps()
    while abs(t) > e:
        p *= (1 - t); t *= q
    return p

def d_euler(q): return d_qpoch(q, q)

def d_lambert(q, power, deriv=False):
    """sum_{n>=1} n^power q^n/(1-q^n)   (deriv=False)   or   sum n^(power+1) q^n/(1-q^n)^2   (deriv=True, = q d/dq)."""
    s = D(0); qk = D(1); k = 0; e = eps()
    while True:
        k += 1; qk *= q
        if abs(qk) * D(k) ** (power + 2) < e: break
        s += (D(k) ** (power + 1) * qk / (1 - qk) ** 2) if deriv else (D(k) ** power * qk / (1 - qk))
    return s

def d_P(q): return 1 - 24 * d_lambert(q, 1)
def d_DP(q): return -24 * d_lambert(q, 1, True)        # q dP/dq
def d_E4(q): return 1 + 240 * d_lambert(q, 3)
def d_DE4(q): return 240 * d_lambert(q, 3, True)
def d_E6(q): return 1 - 504 * d_lambert(q, 5)

def as_fraction(x, max_den=10 ** 15, tol=None):
    """Continued-fraction recognition of a Decimal as p/q; returns Fraction or None."""
    if tol is None: tol = D(10) ** (-(getcontext().prec - 12))
    x = +x
    a0 = int(x.to_integral_value(rounding="ROUND_FLOOR"))
    h0, h1, k0, k1 = 1, a0, 0, 1
    frac = x - a0
    for _ in range(200):
        if abs(x - D(h1) / D(k1)) <= tol * max(D(1), abs(x)):
            return Fr(h1, k1)
        if frac == 0: break
        y = 1 / frac
        a = int(y.to_integral_value(rounding="ROUND_FLOOR"))
        frac = y - a
        h0, h1 = h1, a * h1 + h0
        k0, k1 = k1, a * k1 + k0
        if k1 > max_den: break
    return None

def squarefree_part(n):
    """n = s * m^2 with s squarefree; returns (s, m)."""
    s, m, p = 1, 1, 2
    while p * p <= n:
        e = 0
        while n % p == 0: n //= p; e += 1
        if e % 2: s *= p
        m *= p ** (e // 2)
        p += 1 if p == 2 else 2
    return s * n, m


# ============================================================================================================
# module: h2_modeq.py
# ============================================================================================================
# H2 module (a)+(b): modular equations as low-degree polynomial relations among three theta-quotients,
# then class invariants from the fixed point of the duality alpha <-> 1-beta.
#
#   P = (alpha beta)^(1/8)                 = 2 q^((n+1)/8)  psi(q) psi(q^n) / (phi(q) phi(q^n))
#   Q = ((1-alpha)(1-beta))^(1/8)          = phi(-q^2) phi(-q^(2n)) / (phi(q) phi(q^n))
#   R = (16 alpha beta (1-alpha)(1-beta))^(1/24) / sqrt2 = q^((n+1)/24) / (chi(q) chi(q^n))
#
# The simulator is never given a modular equation. It enumerates monomials whose q-exponent is integral, expands them
# as exact integer q-series (products of sparse theta series: hand-computable), and looks for exact linear relations
# by elimination - the pencil-and-paper analogue of an integer-relation algorithm.
# Because P Q = 2 R^3 identically, monomials containing both P and Q are redundant and are left out;
# the "weight" of P^i Q^j R^k is i + j + 2k/3.
import time
from decimal import Decimal as D
from fractions import Fraction as Fr

def pqr_series(n, N):
    den = s_inv(s_mul(phi_series(1, 1, N), phi_series(n, 1, N), N), N)
    P0 = s_mul(s_mul(psi_series(1, N), psi_series(n, N), N), den, N)
    Q = s_mul(s_mul(phi_series(2, -1, N), phi_series(2 * n, -1, N), N), den, N)
    R0 = s_inv(s_mul(chi_series(1, N), chi_series(n, N), N), N)
    return P0, Q, R0

def monomial_keys(n, W):
    keys = []
    for k in range(0, int(1.5 * W) + 1):
        for i in range(0, W + 1):
            if 3 * i + 2 * k > 3 * W or ((n + 1) * (3 * i + k)) % 24: continue
            keys.append((i, 0, k))
        for j in range(1, W + 1):
            if 3 * j + 2 * k > 3 * W or ((n + 1) * k) % 24: continue
            keys.append((0, j, k))
    return keys

def expand(n, keys, N):
    P0, Q, R0 = pqr_series(n, N)
    cache = {}
    def pw(name, base, e):
        if (name, e) not in cache: cache[(name, e)] = s_pow(base, e, N)
        return cache[(name, e)]
    out = []
    for (i, j, k) in keys:
        off = (n + 1) * (3 * i + k) // 24
        ser = s_mul(s_mul(pw("P", P0, i), pw("Q", Q, j), N), pw("R", R0, k), N)
        out.append(([0] * off + [2 ** i * c for c in ser])[:N + 1])
    return out

def fmt_rel(c, keys):
    terms = []
    for coef, (i, j, k) in zip(c, keys):
        if coef == 0: continue
        m = "".join(f"{v}^{e}" if e > 1 else v for v, e in (("P", i), ("Q", j), ("R", k)) if e)
        mag = str(abs(coef)) if (abs(coef) != 1 or not m) else ""
        terms.append(("+ " if coef > 0 else "- ") + mag + m)
    s = " ".join(terms)
    return (s[2:] if s.startswith("+ ") else s) + " = 0"

def search(n, Wmax=4):
    """Lowest-weight polynomial relations among P, Q, R for degree n. Returns (W, #monomials, #coeffs, relations, recheck)."""
    for W in range(1, Wmax + 1):
        keys = monomial_keys(n, W)
        if len(keys) < 2: continue
        maxoff = max((n + 1) * (3 * i + k) // 24 for i, j, k in keys)
        N1 = maxoff + len(keys) + 30
        rows = expand(n, keys, N1)
        null = left_nullspace(rows)
        if null:
            N2 = 2 * N1 + 40
            rows2 = expand(n, keys, N2)
            ok = all(all(sum(c[i] * rows2[i][t] for i in range(len(c)) if c[i]) == 0 for t in range(N2 + 1)) for c in null)
            const = keys.index((0, 0, 0))
            null = [[-x for x in c] if c[const] < 0 else c for c in null]
            return W, keys, N1, N2, null, ok
    return None

def fixed_point_roots(c, keys, prec=60):
    """Put beta = 1 - alpha:  P = Q = 2^(-1/4) G^-3,  R = 2^(-1/2) G^-2, and solve F = 0 for G > 1."""
    setprec(prec)
    def h(G):
        P = D(2) ** (-D(1) / 4) / G ** 3; R = D(2) ** (-D(1) / 2) / G ** 2
        return sum(coef * P ** (i + j) * R ** k for coef, (i, j, k) in zip(c, keys) if coef)
    lo = D("1.0000001"); roots = []
    xs = [lo + (D(3) - lo) * D(t) / 2000 for t in range(2001)]
    vals = [h(x) for x in xs]
    for a, b, fa, fb in zip(xs, xs[1:], vals, vals[1:]):
        if fa * fb < 0:
            for _ in range(prec * 4):
                m_ = (a + b) / 2; fm = h(m_)
                if fa * fm <= 0: b, fb = m_, fm
                else: a, fa = m_, fm
            roots.append((a + b) / 2)
    return roots

def direct_G(n, prec=60):
    setprec(prec); PI = dpi()
    q = (-PI * D(n).sqrt()).exp()
    return D(2) ** (-D(1) / 4) * q ** (-D(1) / 24) * d_qpoch(-q, q * q)

def describe_algebraic(G):
    """Lowest-degree, small-height minimal polynomial among a few normalisations of G."""
    best = None
    for label, x in (("G^12", G ** 12), ("G^4", G ** 4), ("2^(-1/4)G", G / D(2) ** (D(1) / 4)), ("2^(1/4)G", G * D(2) ** (D(1) / 4))):
        for deg in (1, 2, 3, 4, 5, 6, 7):
            c, res = minpoly(x, deg, 45)
            if abs(res) > 10 ** 4 or max(abs(v) for v in c) > 200: continue
            key = (deg, max(abs(v) for v in c))
            if best is None or key < best[0]: best = (key, label, c)
            break
    return best

def fmt_poly(c):
    terms = []
    for k in range(len(c) - 1, -1, -1):
        v = c[k]
        if not v: continue
        mon = "" if k == 0 else ("x" if k == 1 else f"x^{k}")
        mag = str(abs(v)) if (abs(v) != 1 or not mon) else ""
        terms.append(("+ " if v > 0 else "- ") + mag + mon)
    s = " ".join(terms)
    return (s[2:] if s.startswith("+ ") else s) + " = 0"

def run_modeq(train=(3, 5, 7), test=(11, 13, 17, 19, 23, 29, 31, 47, 71), Wmax=4):
    print("== H2(a) modular equations: lowest-weight polynomial relations among P, Q, R ==")
    print("   variables and search rule were fixed on degrees 3, 5, 7; every other degree is generated without a target")
    found = {}
    for n in list(train) + list(test):
        t0 = time.time()
        res = search(n, Wmax)
        tag = "train" if n in train else "TEST "
        if res is None:
            print(f"  degree {n:2d} [{tag}]: no relation up to weight {Wmax}   ({time.time() - t0:.0f}s)"); continue
        W, keys, N1, N2, null, ok = res
        for c in null:
            print(f"  degree {n:2d} [{tag}]: {fmt_rel(c, keys)}")
            print(f"      weight {W}, {len(keys)} monomials, solved on {N1 + 1} coefficients, re-checked on {N2 + 1}: {ok}   ({time.time() - t0:.0f}s)")
        found[n] = (keys, null)
    print("\n== H2(b) class invariants from the self-dual point (beta = 1 - alpha) ==")
    out = {}
    for n, (keys, null) in found.items():
        if len(null) != 1: continue
        roots = fixed_point_roots(null[0], keys)
        Gd = direct_G(n)
        match = [r for r in roots if abs(r - Gd) < D(10) ** -40]
        desc = describe_algebraic(match[0]) if match else None
        poly = f"x = {desc[1]}:  {fmt_poly(desc[2])}" if desc else "(no small polynomial found)"
        print(f"  n={n:2d}: real roots G>1 of the fixed-point equation: {len(roots)};  one of them equals the product value of G_n to 40 digits: {bool(match)};  {poly}")
        out[n] = desc
    return found, out


# ============================================================================================================
# module: h2_rr.py
# ============================================================================================================
# H2 module (c): Rogers-Ramanujan continued fraction.
# Inputs: the continued fraction itself (as a q-series in t = q^(1/5)), product recognition, and the duality formula
#     a^(1/4) e^(-a/12) f(-e^(-2a)) = b^(1/4) e^(-b/12) f(-e^(-2b)),   ab = pi^2          (Notebook 2, ch. 16).
# No value of R is supplied; the simulator must produce closed forms and is then compared with the numerical fraction.
from decimal import Decimal as D
from fractions import Fraction as Fr

def rr_ratio_series(Nq):          # rho(q) = H(q)/G(q), R(q) = q^(1/5) rho(q)
    def eul(shift):
        tot = [0] * (Nq + 1); tot[0] = 1; term = [0] * (Nq + 1); term[0] = 1; n = 0
        while True:
            n += 1
            e = n * n + (n if shift else 0)
            if e > Nq: break
            for i in range(n, Nq + 1): term[i] += term[i - n]          # divide by (1 - q^n)
            for i in range(Nq + 1 - e): tot[i + e] += term[i]
        return tot
    G, H = eul(0), eul(1)
    return s_mul(H, s_inv(G, Nq), Nq)

def discover_relations(Nt=150, cmax=20, kmax=6):
    """Find integers c, k for which t^k (R^-k - c - R^k) is an infinite product with periodic exponents."""
    Nq = Nt // 5
    rho = rr_ratio_series(Nq)
    def in_t(a):                  # q-series -> t-series (q = t^5)
        out = [0] * (Nt + 1)
        for i, v in enumerate(a):
            if 5 * i <= Nt: out[5 * i] = v
        return out
    hits = []; tested = 0
    for k in range(1, kmax + 1):
        rk = s_pow(rho, k, Nq); rinv = s_inv(rk, Nq)
        A = in_t(rinv); B = in_t(rk)
        for c in range(-cmax, cmax + 1):
            tested += 1
            F = A[:]
            if k <= Nt: F[k] -= c
            for i in range(Nt + 1 - 2 * k): F[i + 2 * k] -= B[i]
            a = prodmake(F, Nt, bound=30)
            if a is None: continue
            T = period_of(a, Nt, maxT=50)
            if T is None: continue
            hits.append((k, c, T, a[1:T + 1]))
    return hits, tested

def describe_product(a_period):
    """Exponent pattern -> eta quotient  prod_d f(-t^d)^(e_d)  (in the variable t)."""
    T = len(a_period); e = {}
    a = {n: a_period[n - 1] for n in range(1, T + 1)}
    # Moebius-style peeling: f(-t^d) contributes exponent -1 (in prodmake convention a_n = +1 ... sign flipped) to all multiples of d
    rem = dict(a)
    for d in sorted(x for x in range(1, T + 1) if T % x == 0):
        v = rem[d]
        if v:
            e[d] = -v
            for m in range(d, T + 1, d): rem[m] -= v
    assert all(v == 0 for v in rem.values())
    return e

def self_dual_value(e, s):
    """Value of t^-s * prod f(-t^d)^(e_d) at its self-dual point, for a two-term quotient f(-t^d1)^m / f(-t^d2)^m.
       Returns (alpha/pi as sqrt of a rational, exponent-of-e coefficient (must vanish), algebraic value as (base, power))."""
    (d1, m1), (d2, m2) = sorted(e.items())
    assert m1 == -m2
    m = m1
    # t = e^(-2 alpha), alpha^2 = pi^2/(d1 d2);  f(-t^d1) = (d2/d1)^(1/4) e^{alpha (d1 - d2)/12} f(-t^d2)
    expo = Fr(m * (d1 - d2), 12) + 2 * s          # coefficient of alpha in the exponent, including t^-s
    return Fr(1, d1 * d2), expo, (Fr(d2, d1), Fr(m, 4))

def rr_numeric(q, depth=400):
    v = D(1)
    for k in range(depth, 0, -1): v = 1 + q ** k / v
    return q ** (D(1) / 5) / v

def run_rr():
    print("== H2(c) Rogers-Ramanujan continued fraction ==")
    hits, tested = discover_relations()
    print(f"  product-recognition scan of t^k (R^-k - c - R^k), k=1..6, c=-20..20: {tested} candidates, {len(hits)} are infinite products")
    rels = {}
    for k, c, T, per in hits:
        e = describe_product(per)
        quot = " ".join(f"f(-t^{d})^{m}" for d, m in sorted(e.items()))
        print(f"    k={k}, c={c}:  R^-{k} - {c} - R^{k} = t^-{k} {quot}      (t = q^(1/5); exponent period {T})")
        rels[k] = (c, e)
    setprec(60); PI = dpi(); s5 = D(5).sqrt(); gold = (1 + s5) / 2
    out = {}
    for k, (c, e) in rels.items():
        a2, expo, (base, power) = self_dual_value(e, k)
        val = (D(base.numerator) / D(base.denominator)) ** (D(power.numerator) / D(power.denominator))
        alpha = PI * (D(a2.numerator) / D(a2.denominator)).sqrt()
        q = (-10 * alpha).exp()                       # q = t^5, t = e^(-2 alpha)
        print(f"    duality at t = exp(-2 pi/sqrt({1 / a2})):  exponent of e cancels: {expo == 0};  right-hand side = ({base})^({power}) = {val:.20f}")
        # solve y^-1 - c - y = val  for y = R^k in (0,1)
        y = (-(c + val) + ((c + val) ** 2 + 4).sqrt()) / 2
        Rk = y ** (D(1) / k)
        Rnum = rr_numeric(q)
        print(f"      => R = [(-(c+v) + sqrt((c+v)^2+4))/2]^(1/{k}) at q = exp(-2 pi/sqrt({Fr(1) / (25 * a2)})):  closed form {Rk:.30f}")
        print(f"         continued fraction evaluated numerically (never used as input):          {Rnum:.30f}   |diff| = {abs(Rk - Rnum):.1E}")
        out[k] = (q, Rk)
    # reciprocity: duality suggests a symmetric relation between u = R(e^-2a), v = R(e^-2b), ab = pi^2
    a1 = D(1); b1 = PI * PI / a1
    u = rr_numeric((-2 * a1).exp()); v = rr_numeric((-2 * b1).exp())
    basis = [D(1), s5, u + v, s5 * (u + v), u * v, s5 * u * v]
    c6, res = int_relation(basis, 30)
    print(f"  symmetric bilinear ansatz over Z[sqrt5] at a=1: relation on [1, s5, u+v, s5(u+v), uv, s5 uv] = {c6}")
    a2_ = D("0.7"); b2_ = PI * PI / a2_
    u2 = rr_numeric((-2 * a2_).exp()); v2 = rr_numeric((-2 * b2_).exp())
    chk = c6[0] + c6[1] * s5 + (c6[2] + c6[3] * s5) * (u2 + v2) + (c6[4] + c6[5] * s5) * u2 * v2
    print(f"      out-of-sample check at a=0.7: residual {abs(chk):.1E}")
    # use reciprocity to move R(e^{-2 pi/sqrt5}) to R(e^{-2 pi sqrt5})
    if 5 in out:
        q5, R5 = out[5]
        uu = R5
        num = -(c6[0] + c6[1] * s5) - (c6[2] + c6[3] * s5) * uu
        den = (c6[2] + c6[3] * s5) + (c6[4] + c6[5] * s5) * uu
        vv = num / den
        qd = (-2 * PI * s5).exp()
        print(f"  reciprocity applied to the k=5 value gives R(exp(-2 pi sqrt5)) = {vv:.30f}")
        print(f"      numerical continued fraction:                                {rr_numeric(qd):.30f}")
        letter = s5 / (1 + (D(5) ** (D(3) / 4) * (gold - 1) ** (D(5) / 2) - 1) ** (D(1) / 5)) - gold
        print(f"      first-letter form sqrt5/(1+(5^(3/4)((sqrt5-1)/2)^(5/2)-1)^(1/5)) - (1+sqrt5)/2 = {letter:.30f}")
    if 1 in out:
        closed = ((5 + s5) / 2).sqrt() - gold
        print(f"  k=1 value vs sqrt((5+sqrt5)/2) - (1+sqrt5)/2: |diff| = {abs(out[1][1] - closed):.1E}")
    return hits, out


# ============================================================================================================
# module: h2_pi.py
# ============================================================================================================
# H2 module (d): a blind sweep that GENERATES Ramanujan-type series  sum_k s_k (A + B k) X^k = C/pi.
# Inputs: the four hypergeometric bases ("signatures" r = 2, 3, 4, 6), their modular parametrisation, Eisenstein series
# P = E2 with its quasi-modular anomaly, and a range of N. No series is supplied.
#   q = sigma * exp(-pi sqrt N);  Z = sum s_k X^k (weight 2);  b = sqrt(N (1 - X));  a = (1/pi - sqrt(N) (q dZ/dq)/Z)/Z.
# Output: every (r, sigma, N) for which X is rational, with A/B = a/b recognised as a fraction.
import sys, math
from decimal import Decimal as D
from fractions import Fraction as Fr

RATIO = {2: lambda k: (D(2 * k + 1) / D(2 * k + 2)) ** 3,
         3: lambda k: D((2 * k + 1) * (3 * k + 1) * (3 * k + 2)) / D(18 * (k + 1) ** 3),
         4: lambda k: D((2 * k + 1) * (4 * k + 1) * (4 * k + 3)) / D(32 * (k + 1) ** 3),
         6: lambda k: D((2 * k + 1) * (6 * k + 1) * (6 * k + 5)) / D(72 * (k + 1) ** 3)}

def modular_data(r, q):
    """Returns X, sqrt(1-X) (with the sign for which q dX/dq = X sqrt(1-X) Z), Z, q dZ/dq."""
    if r == 2:
        x = 1 - (d_phi(-q) / d_phi(q)) ** 4
        return 4 * x * (1 - x), 1 - 2 * x, d_phi(q) ** 4, (16 * d_DP(q ** 4) - d_DP(q)) / 3
    if r == 4:
        t = (d_euler(q) / d_euler(q * q)) ** 24 / q
        return 256 * t / (t + 64) ** 2, (t - 64) / (t + 64), 2 * d_P(q * q) - d_P(q), 4 * d_DP(q * q) - d_DP(q)
    if r == 3:
        t = (d_euler(q) / d_euler(q ** 3)) ** 12 / q
        return 108 * t / (t + 27) ** 2, (t - 27) / (t + 27), (3 * d_P(q ** 3) - d_P(q)) / 2, (9 * d_DP(q ** 3) - d_DP(q)) / 2
    if r == 6:
        E4 = d_E4(q); E6 = d_E6(q); Delta = q * d_euler(q) ** 24
        if E4 <= 0: raise ZeroDivisionError
        return 1728 * Delta / E4 ** 3, E6 / E4 ** (D(3) / 2), E4.sqrt(), d_DE4(q) / (2 * E4.sqrt())

def hyp_sum(r, X, a, b, kmax=3000):
    s = D(0); c = D(1); xp = D(1); e = eps()
    for k in range(kmax):
        s += c * xp * (a + b * k)
        if abs(c * xp) * (k + 2) < e and k > 3: break
        c *= RATIO[r](k); xp *= X
    return s

def fmt_surd(C2):
    """sqrt of a positive rational, printed as (p/q) sqrt(d)."""
    num, den = C2.numerator, C2.denominator
    sn, mn = squarefree_part(num); sd, md = squarefree_part(den)
    # sqrt(num/den) = mn sqrt(sn) / (md sqrt(sd)) = mn sqrt(sn sd) / (md sd)
    coef = Fr(mn, md * sd); rad = sn * sd
    return (f"{coef}" if rad == 1 else (f"sqrt({rad})" if coef == 1 else f"({coef})sqrt({rad})"))

def sweep(r, Ns, PI, self_check=True):
    rows = []
    for N in Ns:
        for sg in (1, -1):
            Nd = D(N.numerator) / D(N.denominator)
            q = sg * (-PI * Nd.sqrt()).exp()
            try:
                X, s1, Z, DZ = modular_data(r, q)
            except (ZeroDivisionError, ArithmeticError):
                continue
            Xf = as_fraction(X, max_den=10 ** 18)
            if Xf is None or Xf == 0 or abs(Xf) > 10 ** 6: continue
            b = Nd.sqrt() * s1
            a = (1 / PI - Nd.sqrt() * DZ / Z) / Z
            status = "ok"
            if abs(Xf) >= 1 or b == 0:
                rows.append((r, sg, N, Xf, None, None, None, "divergent/degenerate")); continue
            ab = as_fraction(a / b, max_den=10 ** 12)
            if ab is None:
                rows.append((r, sg, N, Xf, None, None, None, "a/b not rational")); continue
            A, B = ab.numerator, ab.denominator
            if B < 0: A, B = -A, -B
            C2 = Fr(B * B) / (N * (1 - Xf))
            err = abs(hyp_sum(r, X, a, b) - 1 / PI)
            if err > D(10) ** -40:        # the point lies on the other sheet (dual of a larger N): not a valid series
                rows.append((r, sg, N, Xf, None, None, None, "wrong branch")); continue
            status = f"sums to 1/pi, |err|={err:.0E}"
            rows.append((r, sg, N, Xf, A, B, C2, status))
    return rows

# Ramanujan's 16 rational series, eqs. (28)-(44) of the 1914 paper, written as (signature, X) -> (A, B).
# USED ONLY FOR SCORING, after the sweep has produced its output.
TARGETS = {(2, Fr(1, 4)): (1, 6, "(28)"), (2, Fr(1, 64)): (5, 42, "(29)"),
           (3, Fr(2, 27)): (2, 15, "(31)"), (3, Fr(4, 125)): (4, 33, "(32)"),
           (6, Fr(4, 125)): (1, 11, "(33)"), (6, Fr(64, 85 ** 3)): (8, 133, "(34)"),
           (4, Fr(-1, 4)): (3, 20, "(35)"), (4, Fr(-1, 48)): (3, 28, "(36)"), (4, Fr(-1, 324)): (23, 260, "(37)"),
           (4, Fr(-1, 25920)): (41, 644, "(38)"), (4, Fr(-1, 882 ** 2)): (1123, 21460, "(39)"),
           (4, Fr(1, 9)): (1, 8, "(40)"), (4, Fr(1, 81)): (1, 10, "(41)"), (4, Fr(1, 49 ** 2)): (3, 40, "(42)"),
           (4, Fr(1, 99 ** 2)): (19, 280, "(43)"), (4, Fr(1, 99 ** 4)): (1103, 26390, "(44)")}

def run_pi(Nmax=100):
    setprec(70); PI = dpi()
    print("== H2(d) blind sweep for 1/pi series: signatures r=2,3,4,6; q = +-exp(-pi sqrt N) ==")
    allrows = []
    for r in (2, 3, 4, 6):
        Ns = [Fr(n) for n in range(1, Nmax + 1)]
        if r == 3: Ns = sorted(set(Ns) | {Fr(4 * n, 3) for n in range(1, 3 * Nmax // 4 + 1)})
        rows = sweep(r, Ns, PI)
        allrows += rows
    conv = [x for x in allrows if x[4] is not None]
    print(f"  grid points with rational X: {len(allrows)};  of these convergent with rational a/b: {len(conv)}")
    print("  generated series  sum_k s_k (A + B k) X^k = C/pi :")
    hit = set()
    for (r, sg, N, Xf, A, B, C2, status) in sorted(conv, key=lambda x: (x[0], -x[1], x[2])):
        tgt = TARGETS.get((r, Xf))
        mark = ""
        if tgt:
            mark = f"  <-- Ramanujan {tgt[2]}" + ("" if (A, B) == tgt[:2] else f"  (A,B) MISMATCH: paper has {tgt[:2]}")
            if (A, B) == tgt[:2]: hit.add((r, Xf))
        print(f"    r={r} q={'+' if sg > 0 else '-'}e^(-pi sqrt({N})):  X = {Xf};  A + Bk = {A} + {B}k;  C = {fmt_surd(C2)};  {status}{mark}")
    other = [x for x in allrows if x[4] is None]
    print("  rational X but no series (divergent, degenerate or wrong branch):", ", ".join(f"r={r},{'+' if sg > 0 else '-'}N={N},X={Xf}" for (r, sg, N, Xf, A, B, C2, st) in other))
    print(f"  SCORE against the 16 rational series of the 1914 paper: generated {len(hit)}/16;  additional valid series not in the paper: {len(conv) - len(hit)}")
    b58 = (D(58) * (1 - D(1) / D(99) ** 4)).sqrt()
    print(f"  hand check for N=58: b = sqrt(58(1-99^-4)) = 26390*(2 sqrt2/9801) (diff {abs(b58 - 26390 * 2 * D(2).sqrt() / 9801):.0E});  (1/pi)*9801/(2 sqrt2) = {9801 / (2 * D(2).sqrt() * PI):.10f}")
    missing = [v[2] for k, v in TARGETS.items() if k not in hit]
    if missing: print("  not generated:", missing)
    # the single irrational series (30): N = 15 in the classical base
    q = (-PI * D(15).sqrt()).exp(); X, s1, Z, DZ = modular_data(2, q)
    b = D(15).sqrt() * s1; a = (1 / PI - D(15).sqrt() * DZ / Z) / Z
    s5 = D(5).sqrt()
    print(f"  N=15, r=2 (series (30), irrational): X - ((sqrt5-1)/2)^8/64 = {abs(X - ((s5 - 1) / 2) ** 8 / 64):.0E};  32a - (5 sqrt5 - 1) = {abs(32 * a - (5 * s5 - 1)):.0E};  32b - (42 sqrt5 + 30) = {abs(32 * b - (42 * s5 + 30)):.0E}")
    return allrows, hit

def unit_fraction_census(Nmax=1000):
    """All N <= Nmax for which 1/X is an integer in the quartic (r=4) and classical (r=2) theories."""
    setprec(190); PI = dpi()
    print(f"\n== census: all N <= {Nmax} with 1/X an integer (|X|<1) ==")
    for r in (4, 2):
        found = []
        for N in range(1, Nmax + 1):
            for sg in (1, -1):
                q = sg * (-PI * D(N).sqrt()).exp()
                try: X, s1, Z, DZ = modular_data(r, q)
                except (ZeroDivisionError, ArithmeticError): continue
                if X == 0 or abs(X) >= 1: continue
                inv = 1 / X
                if abs(inv - inv.to_integral_value()) < D(10) ** -60:
                    found.append((sg, N, int(inv.to_integral_value())))
        print(f"  r={r}: " + ", ".join(f"{'+' if sg > 0 else '-'}N={N}: 1/X={v}" for sg, N, v in found))
    # link to the class invariants of the 1914 paper: 1/X = ((g^12 + g^-12)/2)^2 (q>0), -((G^12 - G^-12)/2)^2 (q<0)
    setprec(70); PI = dpi(); worst = D(0)
    for N in range(3, 101):
        q = (-PI * D(N).sqrt()).exp()
        g = D(2) ** (-D(1) / 4) * q ** (-D(1) / 24) * d_qpoch(q, q * q)
        G = D(2) ** (-D(1) / 4) * q ** (-D(1) / 24) * d_qpoch(-q, q * q)
        Xp = modular_data(4, q)[0]; Xm = modular_data(4, -q)[0]
        worst = max(worst, abs(1 / Xp - ((g ** 12 + g ** -12) / 2) ** 2) * abs(Xp), abs(1 / Xm + ((G ** 12 - G ** -12) / 2) ** 2) * abs(Xm))
    print(f"  identity 1/X_4(+q) = ((g_N^12+g_N^-12)/2)^2 and 1/X_4(-q) = -((G_N^12-G_N^-12)/2)^2 for N=3..100: worst relative error {worst:.0E}")


# ============================================================================================================
# module: h2_part_hcn.py
# ============================================================================================================
# H2 modules (e) and (f): partition generating identities by a one-variable ansatz, and highly composite numbers
# by Lagrangian relaxation + structural enumeration.
import math
from fractions import Fraction as Fr

def partition_identity(ell, N=70, max_terms=10):
    """Fit  q (q^ell;q^ell)_inf * sum_n p(ell n + delta) q^n  =  sum_i c_i t^i,   t = q ((q^ell;q^ell)/(q;q))^(24/(ell-1)).
       Returns (delta, coefficients, exact?) or None when 24/(ell-1) is not an integer (no such one-variable ansatz)."""
    if 24 % (ell - 1): return None
    m = 24 // (ell - 1)
    delta = next(d for d in range(ell) if (24 * d - 1) % ell == 0)
    p = partitions(ell * (N + 2) + delta)
    L = [0] + [p[ell * n + delta] for n in range(N)]                    # q * sum p(ell n + delta) q^n
    L = s_mul(L, euler_series(ell, N), N)
    base = s_mul(s_pow(euler_series(ell, N), m, N), s_inv(s_pow(euler_series(1, N), m, N), N), N)
    t = [0] + base[:N]                                                  # t = q * (...)
    coeffs = []; rem = L[:]; tp = t[:]
    for i in range(1, max_terms + 1):
        c = Fr(rem[i], tp[i])                                           # t^i starts at q^i with coefficient 1
        coeffs.append(c)
        rem = [Fr(x) - c * y for x, y in zip(rem, tp)]
        if all(x == 0 for x in rem): return delta, coeffs, True
        tp = s_mul(tp, t, N)
    return delta, coeffs, False

def run_partitions():
    print("== H2(e) partition identities: q (q^l;q^l)_inf sum p(l n + delta) q^n as a polynomial in t_l ==")
    out = {}
    for ell, tag in ((5, "train"), (7, "TEST "), (13, "TEST "), (11, "TEST ")):
        res = partition_identity(ell)
        if res is None:
            print(f"  l={ell:2d} [{tag}]: 24/(l-1) is not an integer -> the ansatz does not exist (the simulator abstains)"); continue
        delta, c, exact = res
        out[ell] = (delta, c, exact)
        poly = " + ".join(f"{v}*t^{i + 1}" if i else f"{v}*t" for i, v in enumerate(c))
        div = all(v % ell == 0 for v in c)
        print(f"  l={ell:2d} [{tag}]: delta={delta}; exact to 70 coefficients: {exact};  = {poly}")
        print(f"        all coefficients divisible by l: {div}  ->  predicts p({ell}n+{delta}) = 0 (mod {ell}): {div}")
    return out

# ---------------------------------------------------------------------------------------------------- HCN
PRIMES = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53]

def shcn(eps_values):
    out = []
    for e in eps_values:
        n = 1
        for p in PRIMES:
            n *= p ** int(math.floor(1 / (p ** e - 1) + 1e-12))
        if not out or out[-1] != n: out.append(n)
    return out

def hcn_structural(limit):
    """All n <= limit with non-increasing prime exponents; the record-setters of d(n) among them are the HCN."""
    cands = []
    def rec(idx, n, d, max_e):
        cands.append((n, d))
        p = PRIMES[idx]; e = 1; m = n * p
        while m <= limit and e <= max_e:
            rec(idx + 1, m, d * (e + 1), e)
            e += 1; m *= p
    rec(0, 1, 1, 64)
    cands.sort()
    out = []; best = 0
    for n, d in cands:
        if d > best: out.append((n, d)); best = d
    return out, len(cands)

def run_hcn():
    print("\n== H2(f) highly composite numbers ==")
    LIMIT = 6746328388800
    hc, ncand = hcn_structural(LIMIT)
    print(f"  structural enumeration (non-increasing exponents): {ncand} candidates <= {LIMIT}; record-setters: {len(hc)} (including 1)")
    nums = [n for n, d in hc]
    print(f"  largest: {nums[-1]};  contains 293318625600: {293318625600 in nums} (position {nums.index(293318625600) + 1} counting 1)")
    sh = shcn([x / 2000 for x in range(1990, 60, -1)])
    sh = [n for n in sh if n <= LIMIT]
    print(f"  Lagrangian rule a_p = floor(1/(p^eps - 1)): {len(sh)} superior HCN <= limit; all of them are record-setters: {all(n in nums for n in sh)}")
    # brute-force table a human could tabulate (H1): record-setters of d(n) for n <= 10^5
    Nb = 100000
    d = [0] * (Nb + 1)
    for i in range(1, Nb + 1):
        for j in range(i, Nb + 1, i): d[j] += 1
    rec = []; best = 0
    for n in range(1, Nb + 1):
        if d[n] > best: rec.append(n); best = d[n]
    print(f"  H1 brute-force table n <= {Nb}: {len(rec)} record-setters; identical to the structural list on that range: {rec == [n for n in nums if n <= Nb]}")
    def exps(n):
        out = []
        for p in PRIMES:
            e = 0
            while n % p == 0: n //= p; e += 1
            out.append(e)
        while out and out[-1] == 0: out.pop()
        return out
    pat1 = all(all(a >= b for a, b in zip(exps(n), exps(n)[1:])) for n in rec[1:])
    pat2 = [n for n in rec[1:] if exps(n)[-1] != 1]
    print(f"  patterns visible in the H1 table: exponents non-increasing for all entries: {pat1};  last exponent 1 except for n in {pat2}")
    return nums


# ============================================================================================================
# module: h1.py
# ============================================================================================================
# H1: pattern completion from hand-computable tables plus analogy/symmetry guessing. No modular structure is used.
#   (a) congruence miner on MacMahon's table p(n), n <= 200, with an explicit multiple-testing threshold
#   (b) extrapolation by analogy from the mined pattern 24*lambda = 1 (mod l^k)
#   (c) recognition of a numerically computed constant through symmetric combinations and a small table of surds
#   (d) template analogy for modular equations: only shapes already seen in the training degrees are tried
import math
from decimal import Decimal as D
from fractions import Fraction as Fr

def prime_powers(limit):
    out = []
    for p in range(2, limit + 1):
        if all(p % d for d in range(2, int(p ** 0.5) + 1)):
            m = p
            while m <= limit: out.append(m); m *= p
    return sorted(out)

def mine_congruences(table_max=200, Amax=125, mmax=125, truth_max=20000):
    p = partitions(truth_max)
    mods = prime_powers(mmax)
    tested = 0; found = []
    for A in range(2, Amax + 1):
        for B in range(A):
            vals = [p[A * n + B] for n in range((table_max - B) // A + 1)] if B <= table_max else []
            if not vals: continue
            for m in mods:
                tested += 1
                if all(v % m == 0 for v in vals):
                    found.append((A, B, m, len(vals)))
    logT = math.log2(tested)
    scored = []
    for A, B, m, s in found:
        bits = s * math.log2(m) - logT
        true = all(p[A * n + B] % m == 0 for n in range((truth_max - B) // A + 1))
        scored.append((bits, A, B, m, s, true))
    # keep primitive patterns: not implied by another found pattern with A'|A, B=B' (mod A'), m|m'
    prim = []
    for bits, A, B, m, s, true in scored:
        implied = any((A2, B2, m2) != (A, B, m) and A % A2 == 0 and B % A2 == B2 and m2 % m == 0 and (A2 < A or m2 > m)
                      for _, A2, B2, m2, _, _ in scored)
        if not implied: prim.append((bits, A, B, m, s, true))
    prim.sort(reverse=True)
    return tested, logT, prim, p

def run_congruences():
    print("== H1(a) congruence miner on the table p(1..200):  p(A n + B) = 0 (mod m),  A <= 125, m a prime power <= 125 ==")
    tested, logT, prim, p = mine_congruences()
    strong = [x for x in prim if x[0] >= 10]
    weak = [x for x in prim if 0 <= x[0] < 10]
    below = [x for x in prim if x[0] < 0]
    print(f"  patterns tested: {tested} (Bonferroni penalty {logT:.1f} bits);  primitive patterns consistent with the table: {len(prim)}")
    print("  accepted (>= 10 bits beyond the penalty):")
    for bits, A, B, m, s, true in strong:
        print(f"    p({A}n+{B}) = 0 (mod {m}):  {s} table entries, surplus {bits:5.1f} bits;  holds for all n <= 20000: {true}")
    print(f"  false positives among accepted: {sum(1 for x in strong if not x[5])}")
    print("  suggestive only (0-10 bits):", ", ".join(f"p({A}n+{B})=0 mod {m} [{s} entries, {bits:.1f} bits, true={t}]" for bits, A, B, m, s, t in weak) or "none")
    print(f"  consistent with the table but below the penalty: {len(below)} patterns, of which false beyond the table: {sum(1 for x in below if not x[5])}")
    one = [(A, B, m, t) for bits, A, B, m, s, t in below if A == m and s == 1 and m in (121, 125)]
    print("    among them, single-entry patterns of the shape p(m n + B) = 0 (mod m):", one)
    # (b) analogy: accepted patterns with A == m obey 24 B = 1 (mod m); extrapolate to higher powers of 5, 7, 11
    rule_ok = all((24 * B - 1) % m == 0 for bits, A, B, m, s, t in strong if A == m)
    print(f"\n== H1(b) analogy: every accepted pattern with A = m satisfies 24 B = 1 (mod m): {rule_ok} ==")
    for l in (5, 7, 11):
        for k in (1, 2, 3, 4):
            m = l ** k
            lam = next(x for x in range(m) if (24 * x - 1) % m == 0)
            in_table = len(range(lam, 201, m))
            truth = all(p[n] % m == 0 for n in range(lam, 20001, m))
            print(f"    predicted: p({m}n+{lam}) = 0 (mod {m});  entries available in the table n<=200: {in_table};  true for n <= 20000: {truth}")
    return strong, weak, p

def run_constant_recognition():
    print("\n== H1(c) recognising R(e^-2pi) from 12 digits by symmetric combinations and a table of surds ==")
    setprec(40); PI = dpi()
    q = (-2 * PI).exp(); v = D(1)
    for k in range(60, 0, -1): v = 1 + q ** k / v
    R = +(q ** (D(1) / 5) / v).quantize(D("1e-12"))
    table = {}
    for d in (2, 3, 5, 6, 7):
        sd = D(d).sqrt()
        for c in (1, 2):
            for a in range(-20, 21):
                for b in range(-10, 11):
                    if b == 0: continue
                    table[(a, b, d, c)] = (a + b * sd) / c
    def combos(R):
        return {"R": R, "1/R": 1 / R, "R+1/R": R + 1 / R, "1/R-R": 1 / R - R, "R^2": R * R, "1/R^2": 1 / (R * R),
                "R^2+1/R^2": R * R + 1 / (R * R), "R^5": R ** 5, "1/R^5": R ** -5, "1/R^5-R^5": R ** -5 - R ** 5, "1/R^5+R^5": R ** -5 + R ** 5}
    def matches(R):
        out = []
        for name, val in combos(R).items():
            for key, s in table.items():
                if abs(val - s) < D("2e-10") * max(D(1), abs(val)): out.append((name, key))
        return out
    m = matches(R)
    ctrl = matches(R * (1 + D("1e-6")))
    print(f"  {len(combos(R))} combinations x {len(table)} surds; matches at tolerance 2e-10: {[(n, f'({a}{b:+d}sqrt{d})/{c}') for n, (a, b, d, c) in m]}")
    print(f"  control (value perturbed by 1e-6): {len(ctrl)} matches")
    hit = None
    for name, (a, b, d, c) in m:
        if name == "1/R-R":
            w = (a + b * D(d).sqrt()) / c
            hit = (-w + (w * w + 4).sqrt()) / 2
            print(f"  from 1/R - R = ({a}{b:+d}sqrt{d})/{c}:  R = (-w + sqrt(w^2+4))/2 = {hit:.25f}")
            print(f"  40-digit continued fraction:                                  {(q ** (D(1) / 5) / v):.25f}")
    return hit

def run_template_modeq(degrees=(11, 13, 17, 19, 23, 29, 31, 47, 71), ncoef=14):
    """Shapes seen in training (3: P^2+Q^2=1, 5: P^4+Q^4+8R^4=1, 7: P+Q=1) -> template  P^e + Q^e (+ c R^e) = 1."""
    print(f"\n== H1(d) template analogy for modular equations: try P^e + Q^e (+ c R^e) = 1, e in (1,2,4), on {ncoef} hand-computed coefficients ==")
    out = {}
    for n in degrees:
        N = 120
        P0, Q, R0 = pqr_series(n, N)
        res = None
        for e in (1, 2, 4):
            if ((n + 1) * 3 * e) % 24: continue
            offP = (n + 1) * 3 * e // 24
            Pe = ([0] * offP + [2 ** e * c for c in s_pow(P0, e, N)])[:N + 1]
            Qe = s_pow(Q, e, N)
            delta = [(1 if i == 0 else 0) - Pe[i] - Qe[i] for i in range(N + 1)]
            if all(x == 0 for x in delta[:ncoef]):
                res = (e, 0, all(x == 0 for x in delta)); break
            if ((n + 1) * e) % 24 == 0:
                offR = (n + 1) * e // 24
                Re = ([0] * offR + s_pow(R0, e, N))[:N + 1]
                lead = next(i for i, x in enumerate(delta) if x)
                if lead == offR:
                    c = Fr(delta[lead], Re[lead])
                    if c.denominator == 1 and all(delta[i] == c * Re[i] for i in range(ncoef)):
                        res = (e, int(c), all(delta[i] == c * Re[i] for i in range(N + 1))); break
        out[n] = res
        if res: print(f"    degree {n:2d}: P^{res[0]} + Q^{res[0]}" + (f" + {res[1]} R^{res[0]}" if res[1] else "") + f" = 1    (true to 120 coefficients: {res[2]})")
        else: print(f"    degree {n:2d}: no relation of a previously seen shape")
    return out

def run_error_onset(Nmax=400):
    """First-letter claim: the coefficient of x^n in 1/(1 - 2x + 2x^4 - 2x^9 + ...) is the integer nearest to
       (1/(4n)) (cosh(pi sqrt n) - sinh(pi sqrt n)/(pi sqrt n)).  Where does it first fail?"""
    print("\n== error onset: nearest-integer claim for the coefficients of 1/theta_4 (first letter to Hardy) ==")
    c = s_inv(phi_series(1, -1, Nmax), Nmax)
    setprec(60); PI = dpi()
    fails = []
    for n in range(1, Nmax + 1):
        x = PI * D(n).sqrt()
        val = (((x.exp() + (-x).exp()) / 2) - ((x.exp() - (-x).exp()) / 2) / x) / (4 * n)
        if abs(val - c[n]) >= D("0.5"): fails.append(n)
    print(f"  claim holds for n = 1..{fails[0] - 1}; first failure at n = {fails[0]}; failures up to n = {Nmax}: {len(fails)}")
    return fails[0]

def run_bruteforce_pi_window(m_lo=9700, m_hi=9900):
    """What a structure-free search for series (44) looks like: for X = 1/m^2 in the quartic family, test whether
       (sqrt(d)/pi, S0, S1) has a small integer relation, d in a list of small square-free numbers."""
    print(f"\n== H1 without structure: integer-relation sweep for sum (4k)!/(k!^4 256^k) (A + Bk) m^(-2k) = C sqrt(d)/pi, m = {m_lo}..{m_hi} ==")
    setprec(40); PI = dpi()
    ds = [1, 2, 3, 5, 6, 7, 10, 11, 13, 14, 15]
    roots = {d: D(d).sqrt() / PI for d in ds}
    found = []; tested = 0
    for m in range(m_lo, m_hi + 1):
        X = D(1) / D(m * m)
        s0 = D(0); s1 = D(0); c = D(1); xp = D(1)
        for k in range(8):
            s0 += c * xp; s1 += k * c * xp
            c *= D((2 * k + 1) * (4 * k + 1) * (4 * k + 3)) / D(32 * (k + 1) ** 3); xp *= X
        for d in ds:
            tested += 1
            rel, res = int_relation([roots[d], s0, s1], 28)
            if all(rel) and max(abs(v) for v in rel) < 10 ** 7: found.append((m, d, rel))
    print(f"  integer-relation problems solved (28 digits each): {tested};  relations with all coefficients below 10^7: {found}")
    print(f"  a sweep starting from m = 1 would reach this hit after about {m_lo // 100 * 100 // 1 * 0 + 9801 * len(ds)} such problems")
    return found


# ============================================================================================================
# module: h3.py
# ============================================================================================================
# H3: Eulerian q-series grammar + cheap triage ("System 1" sieve), then two second-stage tests.
#   stage 1 (thresholds FROZEN from the earlier run, see ramanujan_checks.py part 4):
#       P  product-type (periodic product exponents)            -> modular
#       T0 not a product, coefficients grow at most ~linearly
#       M  exponential growth flattened by ONE multiplier (q^d;q^d)_inf, d in {1,2,4}
#       J  none of these
#   stage 2 (new):  for class M
#       sparse   : the flattened series has O(sqrt N) non-zero coefficients (partial/false theta x modular)
#       modular  : log|F| obeys a weight-k transformation law under tau -> tau/(M tau + 1) at four test points
#       mock-like: neither
#   stage 3: for a mock-like F, find the theta quotient that cancels its exponential singularity at a root of unity.
import itertools, math, time
from collections import Counter
from decimal import Decimal as D
from fractions import Fraction as Fr

N = 400
SYMS = {"(q;q)": (1, 1, 1), "(-q;q)": (-1, 1, 1), "(q;q^2)": (1, 1, 2), "(-q;q^2)": (-1, 1, 2),
        "(q^2;q^2)": (1, 2, 2), "(-q^2;q^2)": (-1, 2, 2)}
ATOMS = [(name, e) for name in SYMS for e in (-1, 1)]
EXPOS_A = {"n^2": lambda n: n * n, "n^2+n": lambda n: n * n + n, "n(n+1)/2": lambda n: n * (n + 1) // 2, "2n^2": lambda n: 2 * n * n}
EXPOS_B = {"n^2+2n": lambda n: n * n + 2 * n, "n(n+3)/2": lambda n: n * (n + 3) // 2, "2n^2+2n": lambda n: 2 * n * n + 2 * n,
           "2n^2+n": lambda n: 2 * n * n + n}

def eulerian(expo, atoms):
    """Coefficients (to q^N) of sum_n q^{e(n)-e(0)} prod (s q^c; q^d)_n^{eps}."""
    e0 = expo(0)
    total = [0] * (N + 1); total[0] = 1
    term = [0] * (N + 1); term[0] = 1
    n = 0
    while True:
        n += 1
        sh = expo(n) - e0
        if sh > N: break
        for (s, c, d, e) in atoms:
            m = c + d * (n - 1)
            if m > N: continue
            if e > 0:
                for i in range(N, m - 1, -1): term[i] -= s * term[i - m]
            else:
                for i in range(m, N + 1): term[i] += s * term[i - m]
        for i in range(N + 1 - sh): total[i + sh] += term[i]
    return total

PENT = sorted({(k * (3 * k - 1) // 2, 1 if k % 2 == 0 else -1) for k in range(-40, 41)})
def mul_euler(F, d):
    out = [0] * (N + 1)
    for e, s in PENT:
        e *= d
        if e > N: break
        for i in range(N + 1 - e): out[i + e] += s * F[i]
    return out

def flat(c, k=1.0):
    w = lambda a, b: max(abs(v) for v in c[a + 1:b + 1]) + 1
    r1 = w(N // 2, N) / w(N // 4, N // 2); r2 = w(N // 4, N // 2) / w(N // 8, N // 4)
    return (r1 <= 1.6 * 2 ** k and r2 <= 1.6 * 2 ** k), max(r1, r2)

def product_period(F):
    a = prodmake(F, N, bound=24)
    return None if a is None else period_of(a, N, maxT=60)

def product_symmetric(F):
    a = prodmake(F, N, bound=24); T = period_of(a, N, maxT=60)
    return all(a[n] == a[T - n] for n in range(1, T))

def stage1(F):
    if product_period(F) is not None: return "P", product_symmetric(F)
    ok, r = flat(F)
    if ok: return "T0", None
    best = None
    for d in (1, 2, 4):
        G = mul_euler(F, d)
        ok, r = flat(G)
        if ok and (best is None or r < best[1]): best = (d, r, sum(1 for v in G if v))
    return ("M", best) if best else ("J", None)

def enumerate_grammar(expos):
    seen = set(); out = []; n_expr = 0
    for ename, efun in expos.items():
        for size in (0, 1, 2):
            for combo in itertools.combinations_with_replacement(ATOMS, size):
                if size == 2 and combo[0][0] == combo[1][0] and combo[0][1] != combo[1][1]: continue
                n_expr += 1
                atoms = [SYMS[nm] + (e,) for nm, e in combo]
                F = eulerian(efun, atoms)
                key = tuple(F)
                if key in seen: continue
                seen.add(key)
                out.append((ename, combo, atoms, F))
    return n_expr, out

def fmt(ename, combo):
    num = "".join(f"{nm}_n" for nm, e in combo if e > 0) or "1"
    den = "".join(f"{nm}_n" for nm, e in combo if e < 0)
    return f"sum q^({ename}) {num}" + (f" / {den}" if den else "")

# Names are attached AFTER classification, for scoring only.
KNOWN_A = {("n^2", (("(-q;q)", -1), ("(-q;q)", -1))): "f (3rd order)", ("n^2", (("(-q^2;q^2)", -1),)): "phi (3rd)",
           ("n^2", (("(q;q^2)", -1),)): "1+psi (3rd)", ("n^2", (("(-q;q)", -1),)): "f0 (5th)", ("n^2+n", (("(-q;q)", -1),)): "f1 (5th)",
           ("n^2", (("(-q;q^2)", 1),)): "phi0 (5th)", ("n(n+1)/2", (("(-q;q)", 1),)): "psi1 (5th)", ("2n^2", (("(q;q^2)", -1),)): "F0 (5th)",
           ("n^2", (("(-q;q^2)", 1), ("(-q^2;q^2)", -1))): "S0 (8th)"}
KNOWN_B = {("n^2+2n", (("(-q;q^2)", 1), ("(-q^2;q^2)", -1))): "S1 (8th)", ("n^2+2n", (("(-q;q^2)", 1),)): "phi1/q (5th)",
           ("n(n+3)/2", (("(-q;q)", 1),)): "psi0/q (5th)"}

# ------------------------------------------------------------------------------------ complex Decimal numerics
class CD:
    __slots__ = ("re", "im")
    def __init__(s, re, im=0): s.re = D(re); s.im = D(im)
    def __add__(s, o): o = _c(o); return CD(s.re + o.re, s.im + o.im)
    __radd__ = __add__
    def __sub__(s, o): o = _c(o); return CD(s.re - o.re, s.im - o.im)
    def __rsub__(s, o): o = _c(o); return CD(o.re - s.re, o.im - s.im)
    def __mul__(s, o): o = _c(o); return CD(s.re * o.re - s.im * o.im, s.re * o.im + s.im * o.re)
    __rmul__ = __mul__
    def __truediv__(s, o):
        o = _c(o); d = o.re * o.re + o.im * o.im
        return CD((s.re * o.re + s.im * o.im) / d, (s.im * o.re - s.re * o.im) / d)
    def mag(s): return (s.re * s.re + s.im * s.im).sqrt()
def _c(o): return o if isinstance(o, CD) else CD(o)
def cpow(z, m):
    out = CD(1); b = z
    while m:
        if m & 1: out = out * b
        b = b * b; m >>= 1
    return out

def d_sincos(x, PI):
    x = x % (2 * PI)
    if x > PI: x -= 2 * PI
    e = eps(); s = D(0); c = D(0); term = D(1); n = 0
    while True:                                      # term = x^n/n!
        if n % 4 == 0: c += term
        elif n % 4 == 1: s += term
        elif n % 4 == 2: c -= term
        else: s -= term
        n += 1; term = term * x / n
        if abs(term) < e and n > 4: break
    return s, c

def q_of_tau(re, im, PI):
    s, c = d_sincos(2 * PI * re, PI)
    r = (-2 * PI * im).exp()
    return CD(r * c, r * s)

def eval_eulerian(q, expo, atoms, drop_constant=False):
    """Numerical value of the Eulerian series at complex q, with the magnitude of the largest term (for error control)."""
    e0 = expo(0)
    one = CD(1)
    total = CD(0) if drop_constant else one
    term = one
    pw = [cpow(q, c) for (s, c, d, e) in atoms]; step = [cpow(q, d) for (s, c, d, e) in atoms]
    qe = one; prev = 0; maxmag = D(1); n = 0
    lim = D(10) ** (-(getcontext().prec + 2))
    absq = q.mag()
    while True:
        n += 1
        for a, (s, c, d, e) in enumerate(atoms):
            fac = 1 - s * pw[a]
            term = term * fac if e > 0 else term / fac
            pw[a] = pw[a] * step[a]
        sh = expo(n) - e0
        qe = qe * cpow(q, sh - prev); prev = sh
        t = term * qe
        m = t.mag()
        if m > maxmag: maxmag = m
        total = total + t
        if m < lim * maxmag and absq ** sh < D("1e-8"): break
        if n > 4000: break
    return total, maxmag

from decimal import getcontext
def log_abs_ratio(expo, atoms, M, pts, PI, drop_constant):
    rows = []
    for (u, v) in pts:
        t_re = (D(-1) + D(u)) / M; t_im = D(v) / M
        w2 = D(u) * D(u) + D(v) * D(v)                # |M tau + 1|^2
        g_re = (t_re * D(u) + t_im * D(v)) / w2       # gamma tau = tau / (u + i v)
        g_im = (t_im * D(u) - t_re * D(v)) / w2
        F1, m1 = eval_eulerian(q_of_tau(t_re, t_im, PI), expo, atoms, drop_constant)
        F2, m2 = eval_eulerian(q_of_tau(g_re, g_im, PI), expo, atoms, drop_constant)
        loss = max(m1 / F1.mag(), m2 / F2.mag())
        rows.append((F2.mag().ln() - F1.mag().ln(), w2.ln() / 2, 2 * PI * (g_im - t_im), loss))
    return rows

PTS = [("0.30", "0.80"), ("-0.40", "1.10"), ("0.15", "0.60"), ("0.70", "0.90")]
LEVELS = [4, 8, 12, 16, 20, 24, 28, 32, 40, 48, 56, 64, 80, 96]

def modularity_test(expo, atoms, levels=LEVELS, tol_digits=18):
    """Is there M with  log|F(gamma tau)| - log|F(tau)| = k log|M tau+1| + 2 pi lam (Im gamma tau - Im tau)  at all 4 points?"""
    best = None
    for drop in (False, True):
        for M in levels:
            prec = 60
            for attempt in range(3):
                setprec(prec); PI = dpi()
                rows = log_abs_ratio(expo, atoms, M, PTS, PI, drop)
                loss = max(r[3] for r in rows)
                need = int(loss.log10()) + tol_digits + 15
                if need <= prec: break
                prec = need + 10
            (L1, a1, b1, _), (L2, a2, b2, _) = rows[0], rows[1]
            det = a1 * b2 - a2 * b1
            k = (L1 * b2 - L2 * b1) / det; lam = (a1 * L2 - a2 * L1) / det
            res = max(abs(L - k * a - lam * b) for (L, a, b, _) in rows[2:])
            if best is None or res < best[0]: best = (res, M, k, lam, drop)
            if res < D(10) ** -tol_digits:
                return True, M, k, lam, drop, res
    return False, best[1], best[2], best[3], best[4], best[0]

# ------------------------------------------------------------------------------------ stage 3: cusp matching
def cusp_match(expo, atoms, zeta_name):
    """Search +-(q;q)^a (q^2;q^2)^b (q^4;q^4)^c, |a|,|b|,|c|<=4, for a theta quotient with F - theta bounded as q -> zeta."""
    setprec(110)
    radii = [D("0.95"), D("0.975"), D("0.9875")]
    zeta = {"-1": CD(-1), "i": CD(0, 1)}[zeta_name]
    vals = []; libs = []
    for r in radii:
        q = zeta * r
        F, _ = eval_eulerian(q, expo, atoms)
        e1 = CD(1); e2 = CD(1); e4 = CD(1); qk = CD(1); k = 0
        lim = D(10) ** -115
        while True:
            k += 1; qk = qk * q
            if qk.mag() < lim: break
            e1 = e1 * (1 - qk)
            if k % 2 == 0: pass
        # (q^2;q^2) and (q^4;q^4) by the same loop on q^2, q^4
        def euler_c(z):
            p = CD(1); zk = CD(1)
            while True:
                zk = zk * z
                if zk.mag() < lim: break
                p = p * (1 - zk)
            return p
        libs.append((euler_c(q), euler_c(q * q), euler_c(cpow(q, 4))))
        vals.append(F)
    hits = []; tested = 0
    def ipow(z, m): return cpow(z, m) if m >= 0 else CD(1) / cpow(z, -m)
    for a in range(-4, 5):
        for b in range(-4, 5):
            for c in range(-4, 5):
                th = [ipow(l[0], a) * ipow(l[1], b) * ipow(l[2], c) for l in libs]
                for sg in (1, -1):
                    tested += 1
                    diffs = [vals[i] - sg * th[i] for i in range(3)]
                    if all(dv.mag() < 50 for dv in diffs) and (diffs[2] - diffs[1]).mag() < (diffs[1] - diffs[0]).mag():
                        # Richardson extrapolation in (1 - r), assuming an error linear in (1-r)
                        lim_re = 2 * diffs[2].re - diffs[1].re; lim_im = 2 * diffs[2].im - diffs[1].im
                        hits.append((sg, a, b, c, diffs, (lim_re, lim_im)))
    return tested, [v.mag() for v in vals], hits

def sparsity_ratio(F):
    """non-zero count of the flattened series divided by sqrt(effective length), minimised over the three multipliers."""
    best = None
    for d in (1, 2, 4):
        G = mul_euler(F, d)
        idx = [i for i, v in enumerate(G) if v]
        g = 0
        for i in idx: g = math.gcd(g, i)
        r = len(idx) / math.sqrt(N / max(g, 1))
        if best is None or r < best: best = r
    return best

def as_named_variant(F, named):
    """Is F(q) = K(sigma q^m) for a named series K, sigma = +-1, m = 1, 2 ?"""
    for name, K in named.items():
        for m in (1, 2):
            for sg in (1, -1):
                if m == 1 and sg == 1: continue
                G = [0] * (N + 1)
                for i, c in enumerate(K):
                    if i * m > N: break
                    G[i * m] = c * (sg ** i)
                if G == F: return f"{name} at {'-' if sg < 0 else ''}q{'^2' if m == 2 else ''}"
    return ""

def run_h3():
    t0 = time.time()
    print("== H3 stage 1: Eulerian grammar A (4 exponents x <=2 Pochhammer factors), frozen thresholds ==")
    nA, gA = enumerate_grammar(EXPOS_A)
    resA = [(ename, combo, atoms, F) + stage1(F) for ename, combo, atoms, F in gA]
    cntA = Counter(r[4] for r in resA)
    print(f"  {nA} expressions -> {len(gA)} distinct series; classes {dict(cntA)}")
    known_found = {KNOWN_A[(r[0], r[1])]: r[4] for r in resA if (r[0], r[1]) in KNOWN_A}
    print(f"  known mock theta functions inside grammar A and their class: {known_found}")
    print("== H3 out-of-sample: grammar B (shifted exponents never used when the thresholds were set) ==")
    nB, gB = enumerate_grammar(EXPOS_B)
    resB = [(ename, combo, atoms, F) + stage1(F) for ename, combo, atoms, F in gB]
    cntB = Counter(r[4] for r in resB)
    print(f"  {nB} expressions -> {len(gB)} distinct series; classes {dict(cntB)}")
    kb = {KNOWN_B[(r[0], r[1])]: r[4] for r in resB if (r[0], r[1]) in KNOWN_B}
    print(f"  known mock theta functions inside grammar B and their class: {kb}")
    print(f"  ({time.time() - t0:.0f}s)")

    named_series = {KNOWN_A[(r[0], r[1])]: r[3] for r in resA if (r[0], r[1]) in KNOWN_A}
    named_series.update({KNOWN_B[(r[0], r[1])]: r[3] for r in resB if (r[0], r[1]) in KNOWN_B})
    print("== H3 stage 2: second-stage tests on class M of grammar A ==")
    EX = dict(EXPOS_A)
    # control: every product-type series must pass the modularity test, every known mock theta must fail it
    ctrlP = [r for r in resA if r[4] == "P"]
    sym_pass = sym_tot = asym_pass = asym_tot = 0
    for ename, combo, atoms, F, cls, info in ctrlP:
        ok = modularity_test(EX[ename], atoms)[0]
        if info: sym_tot += 1; sym_pass += ok
        else: asym_tot += 1; asym_pass += ok
    print(f"  control 1: products with symmetric exponent pattern (eta/theta quotients) passing the modularity test: {sym_pass}/{sym_tot};")
    print(f"             periodic products with an asymmetric pattern (not modular) passing it: {asym_pass}/{asym_tot}   ({time.time() - t0:.0f}s)")
    labels = []
    for ename, combo, atoms, F, cls, info in resA:
        if cls != "M": continue
        nz = sparsity_ratio(F)
        sparse = nz <= 3
        mod = modularity_test(EX[ename], atoms)
        label = "sparse" if sparse else ("modular" if mod[0] else "mock-like")
        name = KNOWN_A.get((ename, combo), "") or as_named_variant(F, named_series)
        labels.append((label, ename, combo, nz, mod, name))
    cnt = Counter(l[0] for l in labels)
    print(f"  class M ({len(labels)} series) splits into: {dict(cnt)}   ({time.time() - t0:.0f}s)")
    km = {l[5]: l[0] for l in labels if l[5] and " at " not in l[5]}
    print(f"  control 2: labels of the 9 named mock theta functions: {sorted(set(km.values()))} ({sum(1 for v in km.values() if v == 'mock-like')}/9 mock-like)")
    variants = [(fmt(l[1], l[2]), l[5]) for l in labels if " at " in l[5]]
    print(f"  mock-like members that are a named mock theta function at -q or q^2: {variants}")
    unidentified = [l for l in labels if l[0] == "mock-like" and not l[5]]
    print(f"  mock-like and unidentified: {len(unidentified)}")
    print("  modular members (weight k and q-shift lambda read off from the fit):")
    for label, ename, combo, nz, mod, name in labels:
        if label == "modular":
            ok, M, k, lam, drop, res = mod
            print(f"    {fmt(ename, combo):52s} level|{M}, k={float(k):+.3f}, lambda={Fr(str(round(float(lam), 6))).limit_denominator(480)}, constant dropped: {drop}, residual {res:.0E}")
    print("  sparse members (flattened series has O(sqrt N) non-zero terms):")
    for label, ename, combo, nz, mod, name in labels:
        if label == "sparse": print(f"    {fmt(ename, combo):52s} non-zero count / sqrt(length) = {nz:.2f}")
    print("  mock-like members (smallest residual of the transformation law over all test levels; the law would give ~1E-58):")
    for label, ename, combo, nz, mod, name in labels:
        if label == "mock-like":
            ok, M, k, lam, drop, res = mod
            print(f"    {fmt(ename, combo):52s} residual {res:.1E}   {name}")

    print("== H3 stage 3: cusp matching for f(q) (the series sum q^(n^2)/(-q;q)_n^2 was generated above, class M, mock-like) ==")
    f_atoms = [SYMS["(-q;q)"] + (-1,), SYMS["(-q;q)"] + (-1,)]
    out3 = {}
    for z in ("-1", "i"):
        tested, mags, hits = cusp_match(EXPOS_A["n^2"], f_atoms, z)
        print(f"  q -> {z}: |f| at r=0.95, 0.975, 0.9875: {', '.join(f'{m:.2E}' for m in mags)};  library candidates tested: {tested};  bounded differences: {len(hits)}")
        for sg, a, b, c, diffs, lim in hits:
            print(f"    f - ({'+' if sg > 0 else '-'})(q;q)^{a}(q^2;q^2)^{b}(q^4;q^4)^{c}:  values {', '.join(f'{dv.re:.4f}{dv.im:+.4f}i' for dv in diffs)}  -> extrapolated limit {lim[0]:.3f}{lim[1]:+.3f}i")
        out3[z] = hits
    print(f"  ({time.time() - t0:.0f}s)")
    return {"cntA": cntA, "cntB": cntB, "known_A": known_found, "known_B": kb, "labels": labels, "cusp": out3,
            "nA": (nA, len(gA)), "nB": (nB, len(gB)), "ctrl": (sym_pass, sym_tot, asym_pass, asym_tot)}

# ------------------------------------------------------------------------------------ exact relation census
PR = (1 << 61) - 1

def eulerian_N(expo, atoms, NN):
    total = [0] * (NN + 1); total[0] = 1
    term = [0] * (NN + 1); term[0] = 1
    n = 0
    while True:
        n += 1
        sh = expo(n) - expo(0)
        if sh > NN: break
        for (s, c, d, e) in atoms:
            m = c + d * (n - 1)
            if m > NN: continue
            if e > 0:
                for i in range(NN, m - 1, -1): term[i] -= s * term[i - m]
            else:
                for i in range(m, NN + 1): term[i] += s * term[i - m]
        for i in range(NN + 1 - sh): total[i + sh] += term[i]
    return total

class Span:
    """Row space modulo the prime PR (used only to detect linear dependence; a dependence found this way is a
    necessary-condition filter, and any relation reported is afterwards checked exactly)."""
    def __init__(self, ncols): self.rows = {}; self.ncols = ncols; self.count = 0
    def reduce(self, v):
        v = [x % PR for x in v]
        for col in sorted(self.rows):
            if v[col]:
                f = v[col]; row = self.rows[col]
                for j in range(col, self.ncols):
                    if row[j]: v[j] = (v[j] - f * row[j]) % PR
        return v
    def add(self, v):
        self.count += 1
        v = self.reduce(v)
        piv = next((j for j, x in enumerate(v) if x), None)
        if piv is None: return False
        inv = pow(v[piv], PR - 2, PR)
        self.rows[piv] = [(x * inv) % PR for x in v]
        return True

def run_relations(NN=900):
    """Are the unidentified mock-like series linear combinations (q-shifts 0..2, q -> -q allowed) of named mock theta
    functions and product-type series, or of slowly growing series, drawn from grammars A and B?"""
    t0 = time.time()
    items = []
    for gname, expos, known in (("A", EXPOS_A, KNOWN_A), ("B", EXPOS_B, KNOWN_B)):
        _, g = enumerate_grammar(expos)
        for ename, combo, atoms, F in g:
            cls, info = stage1(F)
            if cls == "J": continue
            if cls == "M" and sparsity_ratio(F) <= 3: cls = "Msparse"
            items.append((cls, gname, ename, combo, atoms, expos[ename], known.get((ename, combo), "")))
    ser = {(it[1], it[2], it[3]): eulerian_N(it[5], it[4], NN) for it in items}
    named = [it for it in items if it[6]]
    prods = [it for it in items if it[0] == "P"]
    slow = [it for it in items if it[0] in ("T0", "Msparse")]
    targets = [it for it in items if it[0] == "M" and not it[6]]
    def variants(it, signs, shifts):
        F = ser[(it[1], it[2], it[3])]
        for sg in signs:
            G = [c * (sg ** i) for i, c in enumerate(F)]
            for sh in shifts: yield ([0] * sh + G)[:NN + 1]
    print("== H3 follow-up: exact linear relations (grammars A and B together) ==")
    print(f"  generators: {len(named)} named mock theta functions, {len(prods)} product-type, {len(slow)} slowly growing;  targets: {len(targets)} unnamed class-M series;  {NN + 1} coefficients")
    out = {}
    for label, gens, signs in (("named + products, q-shifts 0..2, q -> +-q", named + prods, (1, -1)),
                               ("named + products + slowly growing, q-shifts 0..2", named + prods + slow, (1,))):
        sp = Span(NN + 1)
        for it in gens:
            for v in variants(it, signs, (0, 1, 2)): sp.add(v)
        dep = [it for it in targets if not any(sp.reduce(ser[(it[1], it[2], it[3])]))]
        print(f"  [{label}]: {sp.count} generator vectors, rank {len(sp.rows)};  targets inside their span: {len(dep)}")
        for it in dep: print(f"      {fmt(it[2], it[3])}  (grammar {it[1]})")
        out[label] = len(dep)
    print(f"  ({time.time() - t0:.0f}s)")
    return out


# ============================================================================================================
# module: h3b.py
# ============================================================================================================
# H3 follow-up 2: "shadow matching". Two mock theta functions with proportional shadows differ by a (weakly holomorphic)
# modular form. For every mock-like series U of grammar A and every library function K (at q, -q, q^2, -q^2) we look for
#     h = U - c q^s K - c0        (c in a small set of rationals, s in {-1,0,1}, c0 in {0, +-1/2, +-1})
# that satisfies the weight-k transformation law under tau -> tau/(M tau+1). A hit means U = c q^s K + c0 + modular form.
# Library definitions are written from memory of the literature (Watson; Andrews-Hickerson; Gordon-McIntosh; Choi;
# McIntosh) and are flagged [CITATION NEEDED] in the report; the mathematical content of a hit does not depend on the
# name, only on the explicit series below.
import math, time
from decimal import Decimal as D, getcontext
from fractions import Fraction as Fr

E = {"n^2": lambda n: n * n, "n^2+n": lambda n: n * n + n, "n^2+2n": lambda n: n * n + 2 * n, "n^2+3n": lambda n: n * n + 3 * n,
     "2n^2+2n": lambda n: 2 * n * n + 2 * n, "T": lambda n: n * (n + 1) // 2, "T3": lambda n: n * (n + 3) // 2, "2n^2": lambda n: 2 * n * n}
# name: (prefactor (q-power, [(sigma, c, exponent)] meaning (1 - sigma q^c)^exponent), sign, exponent key, atoms (sigma, c, d, eps))
LIB = {
    "omega (3rd)": ((0, [(1, 1, -2)]), 1, "2n^2+2n", [(1, 3, 2, -1), (1, 3, 2, -1)]),
    "nu (3rd)": ((0, [(-1, 1, -1)]), 1, "n^2+n", [(-1, 3, 2, -1)]),
    "F1 (5th)": ((0, [(1, 1, -1)]), 1, "2n^2+2n", [(1, 3, 2, -1)]),
    "A (2nd)": ((1, [(1, 1, -2)]), 1, "n^2+2n", [(-1, 1, 2, 1), (1, 3, 2, -1), (1, 3, 2, -1)]),
    "B (2nd)": ((0, [(1, 1, -2)]), 1, "n^2+n", [(-1, 2, 2, 1), (1, 3, 2, -1), (1, 3, 2, -1)]),
    "mu (2nd)": ((0, []), -1, "n^2", [(1, 1, 2, 1), (-1, 2, 2, -1), (-1, 2, 2, -1)]),
    "phi (6th)": ((0, []), -1, "n^2", [(1, 1, 2, 1), (-1, 1, 2, -1), (-1, 2, 2, -1)]),
    "psi (6th)": ((1, [(-1, 1, -1)]), -1, "n^2+2n", [(1, 1, 2, 1), (-1, 2, 2, -1), (-1, 3, 2, -1)]),
    "rho (6th)": ((0, [(1, 1, -1)]), 1, "T", [(-1, 1, 1, 1), (1, 3, 2, -1)]),
    "sigma (6th)": ((1, [(1, 1, -1)]), 1, "T3", [(-1, 1, 1, 1), (1, 3, 2, -1)]),
    "T0 (8th)": ((2, [(-1, 1, -1)]), 1, "n^2+3n", [(-1, 2, 2, 1), (-1, 3, 2, -1)]),
    "T1 (8th)": ((0, [(-1, 1, -1)]), 1, "n^2+n", [(-1, 2, 2, 1), (-1, 3, 2, -1)]),
    "U0 (8th)": ((0, []), 1, "n^2", [(-1, 1, 2, 1), (-1, 4, 4, -1)]),
    "U1 (8th)": ((1, [(-1, 2, -1)]), 1, "n^2+2n", [(-1, 1, 2, 1), (-1, 6, 4, -1)]),
    "(1+V0)/2 (8th)": ((0, []), 1, "n^2", [(-1, 1, 2, 1), (1, 1, 2, -1)]),
    "V1 (8th)": ((1, [(1, 1, -1)]), 1, "n^2+2n", [(-1, 1, 2, 1), (1, 3, 2, -1)]),
    "phi (10th)": ((0, [(1, 1, -1)]), 1, "T", [(1, 3, 2, -1)]),
    "psi (10th)": ((1, [(1, 1, -1)]), 1, "T3", [(1, 3, 2, -1)]),
    "X (10th)": ((0, []), -1, "n^2", [(-1, 1, 2, -1), (-1, 2, 2, -1)]),
    "chi (10th)": ((1, [(-1, 1, -1)]), -1, "n^2+2n", [(-1, 2, 2, -1), (-1, 3, 2, -1)]),
    # the nine named functions of grammar A and three of grammar B
    "f (3rd)": ((0, []), 1, "n^2", [(-1, 1, 1, -1), (-1, 1, 1, -1)]),
    "phi (3rd)": ((0, []), 1, "n^2", [(-1, 2, 2, -1)]),
    "1+psi (3rd)": ((0, []), 1, "n^2", [(1, 1, 2, -1)]),
    "f0 (5th)": ((0, []), 1, "n^2", [(-1, 1, 1, -1)]),
    "f1 (5th)": ((0, []), 1, "n^2+n", [(-1, 1, 1, -1)]),
    "phi0 (5th)": ((0, []), 1, "n^2", [(-1, 1, 2, 1)]),
    "psi1 (5th)": ((0, []), 1, "T", [(-1, 1, 1, 1)]),
    "F0 (5th)": ((0, []), 1, "2n^2", [(1, 1, 2, -1)]),
    "S0 (8th)": ((0, []), 1, "n^2", [(-1, 1, 2, 1), (-1, 2, 2, -1)]),
    "S1 (8th)": ((0, []), 1, "n^2+2n", [(-1, 1, 2, 1), (-1, 2, 2, -1)]),
    "phi1/q (5th)": ((0, []), 1, "n^2+2n", [(-1, 1, 2, 1)]),
    "psi0/q (5th)": ((0, []), 1, "T3", [(-1, 1, 1, 1)]),
}

def lib_eval(name, q):
    (qp, facs), sgn, ekey, atoms = LIB[name]
    expo = E[ekey]
    one = CD(1); total = one; term = one
    pw = [cpow(q, c) for (s, c, d, e) in atoms]; step = [cpow(q, d) for (s, c, d, e) in atoms]
    qe = one; prev = 0; maxmag = D(1); n = 0
    lim = D(10) ** (-(getcontext().prec + 2)); absq = q.mag()
    while True:
        n += 1
        for a, (s, c, d, e) in enumerate(atoms):
            fac = 1 - s * pw[a]
            term = term * fac if e > 0 else term / fac
            pw[a] = pw[a] * step[a]
        sh = expo(n)
        qe = qe * cpow(q, sh - prev); prev = sh
        t = term * qe
        if sgn < 0 and n % 2: t = CD(0) - t
        m = t.mag()
        if m > maxmag: maxmag = m
        total = total + t
        if (m < lim * maxmag and absq ** sh < D("1e-8")) or n > 4000: break
    pref = cpow(q, qp)
    for (s, c, ex) in facs:
        f = 1 - s * cpow(q, c)
        for _ in range(abs(ex)): pref = pref * f if ex > 0 else pref / f
    return total * pref

def lib_series(name, NN):
    (qp, facs), sgn, ekey, atoms = LIB[name]
    expo = E[ekey]
    total = [0] * (NN + 1); total[0] = 1
    term = [0] * (NN + 1); term[0] = 1; n = 0
    while True:
        n += 1
        sh = expo(n)
        if sh > NN: break
        for (s, c, d, e) in atoms:
            m = c + d * (n - 1)
            if m > NN: continue
            if e > 0:
                for i in range(NN, m - 1, -1): term[i] -= s * term[i - m]
            else:
                for i in range(m, NN + 1): term[i] += s * term[i - m]
        sg = -1 if (sgn < 0 and n % 2) else 1
        for i in range(NN + 1 - sh): total[i + sh] += sg * term[i]
    for (s, c, ex) in facs:
        for _ in range(abs(ex)):
            if ex > 0:
                for i in range(NN, c - 1, -1): total[i] -= s * total[i - c]
            else:
                for i in range(c, NN + 1): total[i] += s * total[i - c]
    return ([0] * qp + total)[:NN + 1]

def transform_series(F, tr, NN):
    sg = -1 if tr.startswith("-") else 1; m = 2 if tr.endswith("^2") else 1
    G = [0] * (NN + 1)
    for i, c in enumerate(F):
        if i * m > NN: break
        G[i * m] = c * (sg ** i)
    return G

def test_points(M, PI):
    pts = []
    for (u, v) in PTS:
        t_re = (D(-1) + D(u)) / M; t_im = D(v) / M
        w2 = D(u) * D(u) + D(v) * D(v)
        g_re = (t_re * D(u) + t_im * D(v)) / w2; g_im = (t_im * D(u) - t_re * D(v)) / w2
        pts.append((q_of_tau(t_re, t_im, PI), q_of_tau(g_re, g_im, PI), float(w2.ln() / 2), float(2 * PI * (g_im - t_im))))
    return pts

def run_shadow2(levels=(96, 80)):
    t0 = time.time()
    _, g = enumerate_grammar(EXPOS_A)
    named_series = {}
    for ename, combo, atoms, F in g:
        if (ename, combo) in KNOWN_A: named_series[KNOWN_A[(ename, combo)]] = F
    targets = []
    for ename, combo, atoms, F in g:
        cls, info = stage1(F)
        if cls != "M" or sparsity_ratio(F) <= 3: continue
        nm = KNOWN_A.get((ename, combo), "") or as_named_variant(F, named_series)
        targets.append((fmt(ename, combo), EXPOS_A[ename], atoms, F, nm))
    print(f"== H3 follow-up 2: shadow matching of the {len(targets)} mock-like series of grammar A against {len(LIB)} library functions (at q, -q, q^2, -q^2) ==")
    CS = [Fr(a, b) * sg for a, b in ((1, 1), (2, 1), (4, 1), (1, 2), (1, 4), (3, 1), (3, 2), (1, 3), (2, 3), (3, 4), (4, 3)) for sg in (1, -1)]
    C0 = [Fr(0), Fr(1, 2), Fr(-1, 2), Fr(1), Fr(-1)]
    SH = [0, 1, -1]
    TR = ("q", "-q", "q^2", "-q^2")
    setprec(50); PI = dpi()
    hits = {}
    for M in levels:
        pts = test_points(M, PI)
        pa = [(p[2], p[3]) for p in pts]
        (a1, b1), (a2, b2) = pa[0], pa[1]; det = a1 * b2 - a2 * b1
        def z_of(q, tr): return {"q": q, "-q": CD(0) - q, "q^2": q * q, "-q^2": CD(0) - q * q}[tr]
        Uv = []
        for (tname, expo, atoms, F, nm) in targets:
            Uv.append([(eval_eulerian(q1, expo, atoms)[0], eval_eulerian(q2, expo, atoms)[0]) for (q1, q2, a, b) in pts])
        Kv = {}
        for name in LIB:
            for tr in TR:
                Kv[(name, tr)] = [(lib_eval(name, z_of(q1, tr)), lib_eval(name, z_of(q2, tr))) for (q1, q2, a, b) in pts]
        qs = {s: [((q1 if s == 1 else CD(1) / q1) if s else CD(1), (q2 if s == 1 else CD(1) / q2) if s else CD(1)) for (q1, q2, a, b) in pts] for s in SH}
        print(f"  level M={M}: {len(Uv) + len(Kv)} functions evaluated at 8 points ({time.time() - t0:.0f}s)")
        cds = [(c, D(c.numerator) / D(c.denominator)) for c in CS]
        c0s = [(c, D(c.numerator) / D(c.denominator)) for c in C0]
        log = math.log
        for ti, (tname, expo, atoms, F, nm) in enumerate(targets):
            U = Uv[ti]
            for (kname, tr), kv in Kv.items():
                for s in SH:
                    kq = [(kv[j][0] * qs[s][j][0], kv[j][1] * qs[s][j][1]) for j in range(4)] if s else kv
                    for c, cd in cds:
                        base = [(U[j][0].re - cd * kq[j][0].re, U[j][0].im - cd * kq[j][0].im,
                                 U[j][1].re - cd * kq[j][1].re, U[j][1].im - cd * kq[j][1].im) for j in range(4)]
                        for c0, c0d in c0s:
                            L = []
                            ok = True
                            for (r1, i1, r2, i2) in base:
                                x1 = r1 - c0d; x2 = r2 - c0d
                                m1 = float(x1 * x1 + i1 * i1); m2 = float(x2 * x2 + i2 * i2)
                                if m1 <= 0.0 or m2 <= 0.0: ok = False; break
                                L.append(0.5 * (log(m2) - log(m1)))
                            if not ok: continue
                            k = (L[0] * b2 - L[1] * b1) / det; lam = (a1 * L[1] - a2 * L[0]) / det
                            res = max(abs(L[2] - k * pa[2][0] - lam * pa[2][1]), abs(L[3] - k * pa[3][0] - lam * pa[3][1]))
                            if res < 1e-11:
                                hits.setdefault(tname, []).append((M, kname, tr, s, c, c0, k, lam, res))
        print(f"  level M={M}: search finished; series with a match so far: {len(hits)} ({time.time() - t0:.0f}s)")
    return targets, hits

def best_hit(hs):
    order = {"q": 0, "-q": 1, "q^2": 2, "-q^2": 3}
    return min(hs, key=lambda h: (abs(h[3]), h[5] != 0, order[h[2]], max(abs(h[4].numerator), h[4].denominator), h[0]))

def best_hit(hs):
    order = {"q": 0, "-q": 1, "q^2": 2, "-q^2": 3}
    return min(hs, key=lambda h: (abs(h[3]), h[5] != 0, order[h[2]], max(abs(h[4].numerator), h[4].denominator), h[0]))

def report_shadow(targets, hits, NN=300):
    """Print the simplest match per series and identify the modular remainder when it is a single product."""
    print("  matches (simplest per series; remainder = U - c q^s K - c0):")
    summary = {"trivial": 0, "named_relation": 0, "new_definitional": 0, "new_relation": 0}
    matched_unnamed = set()
    for (tname, expo, atoms, F, nm) in targets:
        if tname not in hits: continue
        M, kname, tr, s, c, c0, k, lam, res = best_hit(hits[tname])
        Fs = eulerian(expo, atoms)[:NN + 1]
        Ks = transform_series(lib_series(kname, NN), tr, NN)
        diff = [Fr(Fs[i]) - c * (Ks[i - s] if 0 <= i - s <= NN else 0) - (c0 if i == 0 else 0) for i in range(NN + 1)]
        nz = [i for i, v in enumerate(diff) if v]
        if not nz or nz == [0]:
            desc = "remainder is a constant: the two series coincide up to a constant"
            kind = "trivial" if nm else "new_definitional"
        else:
            lead = nz[0]; lc = diff[lead]
            norm = [v / lc for v in diff[lead:]]
            desc = f"remainder starts {lc} q^{lead}"
            if all(v.denominator == 1 for v in norm):
                a = prodmake([int(v) for v in norm], NN - lead, bound=40)
                T = period_of(a, NN - lead, 48) if a else None
                desc += f", a single product with exponent period {T}: {a[1:T + 1]}" if T else ", modular but not a single product"
            kind = "named_relation" if nm else "new_relation"
        summary[kind] += 1
        if not nm: matched_unnamed.add(tname)
        tag = f"[{nm}]" if nm else "[unidentified]"
        print(f"    {tname:48s} {tag:24s} = {c} q^{s} [{kname}]({tr}) + {c0} + modular(k={k:+.2f}, lambda={Fr(lam).limit_denominator(240)});  {desc}")
    unmatched = [t for t in targets if t[0] not in hits]
    print(f"  summary: {len(targets)} mock-like series; matched {len(hits)}: {summary};  unmatched: {len(unmatched)}")
    return unmatched, summary

def run_cluster(unmatched, M=96):
    """Do any two unmatched series share a shadow (U_i - c q^s U_j(+-q, +-q^2) - c0 modular)? Is any U/K modular?"""
    t0 = time.time()
    T = unmatched
    setprec(50); PI = dpi()
    pts = test_points(M, PI)
    pa = [(p[2], p[3]) for p in pts]; (a1, b1), (a2, b2) = pa[0], pa[1]; det = a1 * b2 - a2 * b1
    TR = ("q", "-q", "q^2", "-q^2")
    def z_of(q, tr): return {"q": q, "-q": CD(0) - q, "q^2": q * q, "-q^2": CD(0) - q * q}[tr]
    V = {}
    for i, (name, expo, atoms, F, nm) in enumerate(T):
        for tr in TR:
            V[(i, tr)] = [(eval_eulerian(z_of(q1, tr), expo, atoms)[0], eval_eulerian(z_of(q2, tr), expo, atoms)[0]) for (q1, q2, a, b) in pts]
    CS = [Fr(a, b) * sg for a, b in ((1, 1), (2, 1), (4, 1), (1, 2), (1, 4), (3, 1), (3, 2), (1, 3), (2, 3), (3, 4), (4, 3)) for sg in (1, -1)]
    C0 = [Fr(0), Fr(1, 2), Fr(-1, 2), Fr(1), Fr(-1)]
    qs = {1: [(q1, q2) for (q1, q2, a, b) in pts], -1: [(CD(1) / q1, CD(1) / q2) for (q1, q2, a, b) in pts]}
    log = math.log
    def fit(base, c0d):
        L = []
        for (r1, i1, r2, i2) in base:
            x1 = r1 - c0d; x2 = r2 - c0d
            m1 = float(x1 * x1 + i1 * i1); m2 = float(x2 * x2 + i2 * i2)
            if m1 <= 0.0 or m2 <= 0.0: return 1.0
            L.append(0.5 * (log(m2) - log(m1)))
        k = (L[0] * b2 - L[1] * b1) / det; lam = (a1 * L[1] - a2 * L[0]) / det
        return max(abs(L[2] - k * pa[2][0] - lam * pa[2][1]), abs(L[3] - k * pa[3][0] - lam * pa[3][1]))
    edges = []
    for i in range(len(T)):
        U = V[(i, "q")]
        for j in range(len(T)):
            for tr in TR:
                if tr == "q" and j <= i: continue
                kv = V[(j, tr)]
                for s in (0, 1, -1):
                    kq = kv if s == 0 else [(kv[m][0] * qs[s][m][0], kv[m][1] * qs[s][m][1]) for m in range(4)]
                    for c in CS:
                        cd = D(c.numerator) / D(c.denominator)
                        base = [(U[m][0].re - cd * kq[m][0].re, U[m][0].im - cd * kq[m][0].im, U[m][1].re - cd * kq[m][1].re, U[m][1].im - cd * kq[m][1].im) for m in range(4)]
                        for c0 in C0:
                            if fit(base, D(c0.numerator) / D(c0.denominator)) < 1e-11:
                                edges.append((i, j, tr, s, c, c0))
    par = list(range(len(T)))
    def find(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    exact_pairs = set()
    for (i, j, tr, s, c, c0) in edges:
        par[find(i)] = find(j)
        if i != j and tr == "-q" and s == 0 and c == 1:
            Fi = T[i][3]; Fj = [v * ((-1) ** n) for n, v in enumerate(T[j][3])]
            if Fi == Fj: exact_pairs.add((min(i, j), max(i, j)))
    classes = len({find(i) for i in range(len(T))})
    ratio_hits = 0
    for i in range(len(T)):
        U = V[(i, "q")]
        for name in LIB:
            for tr in TR:
                kv = [(lib_eval(name, z_of(q1, tr)), lib_eval(name, z_of(q2, tr))) for (q1, q2, a, b) in pts]
                base = []
                for m in range(4):
                    h1 = U[m][0] / kv[m][0]; h2 = U[m][1] / kv[m][1]
                    base.append((h1.re, h1.im, h2.re, h2.im))
                if fit(base, D(0)) < 1e-11: ratio_hits += 1
        if i == 0: pass
    pairs = len({(min(i, j), max(i, j)) for (i, j, tr, s, c, c0) in edges if i != j})
    print(f"  among the {len(T)} unmatched series: {pairs} pairs share a shadow; {len(exact_pairs)} of these pairs are just the exact identity U_i(q) = U_j(-q);")
    print(f"  distinct shadow classes: {classes};  series U with U/K modular for some library K: {ratio_hits}   ({time.time() - t0:.0f}s)")
    return classes, pairs


# ============================================================================================================
# module: main.py
# ============================================================================================================
# main: run the three simulators, then score five pre-registered hold-out formulas.
# The hold-out targets appear ONLY in this block; no simulator above reads them.
import time
from decimal import Decimal as D
from fractions import Fraction as Fr

def main():
    T0 = time.time()
    print("#" * 110); print("# H1  table patterns + analogy"); print("#" * 110)
    strong, weak, ptab = run_congruences()
    h1_R = run_constant_recognition()
    h1_tmpl = run_template_modeq()
    onset = run_error_onset()
    brute = run_bruteforce_pi_window()
    print("\n" + "#" * 110); print("# H2  structural constraint + exact relation detection"); print("#" * 110)
    found, invariants = run_modeq()
    rr_hits, rr_out = run_rr()
    pi_rows, pi_hit = run_pi()
    unit_fraction_census()
    part = run_partitions()
    hcn = run_hcn()
    print("\n" + "#" * 110); print("# H3  Eulerian grammar + triage"); print("#" * 110)
    h3res = run_h3()
    rel = run_relations()
    sh_targets, sh_hits = run_shadow2()
    unmatched, sh_summary = report_shadow(sh_targets, sh_hits)
    n_classes, n_pairs = run_cluster(unmatched)

    print("\n" + "#" * 110); print("# HOLD-OUT SCORING (targets defined here, after all generation)"); print("#" * 110)
    setprec(50); s5 = D(5).sqrt()
    R_target = ((5 + s5) / 2).sqrt() - (1 + s5) / 2
    rows = []
    # HO1: modular equation of degree 23:  P + Q + 2R = 1
    want = {(0, 0, 0): 1, (1, 0, 0): -1, (0, 1, 0): -1, (0, 0, 1): -2}
    h2_ok = False
    if 23 in found and len(found[23][1]) == 1:
        keys, null = found[23]
        got = {k: c for k, c in zip(keys, null[0]) if c}
        h2_ok = got == want
    rows.append(("HO1 modular equation of degree 23", h1_tmpl.get(23) == (1, 2, True), h2_ok, None))
    # HO2: R(e^-2pi)
    rows.append(("HO2 R(exp(-2 pi)) in closed form", h1_R is not None and abs(h1_R - R_target) < D(10) ** -30,
                 1 in rr_out and abs(rr_out[1][1] - R_target) < D(10) ** -40, None))
    # HO3: 1/pi series (44)
    rows.append(("HO3 1/pi series with 1103 + 26390k, X = 99^-4", "brute force only" if brute else None, (4, Fr(1, 99 ** 4)) in pi_hit, None))
    # HO4: radial limit of the mock theta function f
    c = h3res["cusp"].get("-1", [])
    ho4 = len(c) == 1 and c[0][:4] == (-1, 3, -2, 0) and abs(c[0][5][0] - 4) < D("0.05")
    rows.append(("HO4 f(q) + (q;q)^3/(q^2;q^2)^2 -> 4 as q -> -1", None, None, ho4))
    # HO5: generating identity for p(7n+5)
    ho5_h2 = 7 in part and part[7][1] == [7, 49] and part[7][2]
    ho5_h1 = any(A == 7 and B == 5 and m == 7 for bits, A, B, m, s, t in strong)
    rows.append(("HO5 sum p(7n+5) q^n = 7 (q^7)^3/(q)^4 + 49 q (q^7)^7/(q)^8", "congruence only" if ho5_h1 else False, ho5_h2, None))
    def cell(v): return {True: "GENERATED", False: "missed", None: "no procedure"}.get(v, str(v))
    print(f"  {'hold-out formula':62s} {'H1':16s} {'H2':16s} {'H3':16s}")
    for name, a, b, c_ in rows: print(f"  {name:62s} {cell(a):16s} {cell(b):16s} {cell(c_):16s}")
    score = lambda i: sum(1 for r in rows if r[i] is True)
    print(f"  hits out of 5:  H1 = {score(1)} (+1 partial),  H2 = {score(2)},  H3 = {score(3)}")
    print("\n  false positives / over-generation on the same runs:")
    print(f"    H1 congruence miner: {len(strong)} accepted, {sum(1 for x in strong if not x[5])} false;  template analogy: degrees 31, 47, 71 not reachable")
    print(f"    H2 modular equations: every reported relation re-checked on a longer expansion;  RR scan: {len(rr_hits)} products out of 246 candidates;")
    n_valid = sum(1 for x in pi_rows if x[4] is not None)
    print(f"       1/pi sweep: {n_valid} valid series generated, {len(pi_hit)} of Ramanujan's 16 rational ones among them, {n_valid - len(pi_hit)} valid but absent from the 1914 paper")
    lab = h3res["labels"]
    named = sum(1 for l in lab if l[5])
    print(f"    H3 grammar A: class M = {len(lab)} series; named mock theta functions (incl. -q, q^2 variants): {named}; sparse (false-theta type): {sum(1 for l in lab if l[0] == 'sparse')};")
    print(f"       after shadow matching against {len(LIB)} classical functions: still unmatched {len(unmatched)}, forming {n_classes} shadow classes")
    print(f"\n  total run time {time.time() - T0:.0f}s")

if __name__ == "__main__":
    main()
