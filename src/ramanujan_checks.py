"""Numerical and exact checks for the formulas used in the Ramanujan reverse-engineering analysis.

Requirements: Python 3.10+, numpy, scipy (parts 1-2 use only the standard library: decimal / fractions).
Run:  python3 ramanujan_checks.py      (about ten seconds)
Every "|diff|" line compares two independently computed sides of an identity; values near 1E-58 mean agreement
to the working precision. Lines ending in True are exact integer / power-series identities.
"""


# ====================================================================================================
# PART 1 - modular encodings, singular moduli, Rogers-Ramanujan CF, E2 anomaly, 1/pi
# ====================================================================================================
print("\n\n##### PART 1 - modular encodings, singular moduli, Rogers-Ramanujan CF, E2 anomaly, 1/pi #####")
# Pure-Python high-precision verification (mpmath is not installed here).
# Part 1: modular symmetry encodings, singular moduli, Rogers-Ramanujan CF, E2 anomaly, 1/pi series.
import math
from decimal import Decimal as D, getcontext, localcontext
from fractions import Fraction as Fr

def setprec(p): getcontext().prec = p
def eps(): return D(10) ** (-(getcontext().prec + 3))

def dpi():
    p0 = getcontext().prec
    with localcontext() as ctx:
        ctx.prec = p0 + 15
        a = D(1); b = D(1) / D(2).sqrt(); t = D(1) / D(4); p = D(1)
        for _ in range(int(math.log2(p0 + 15)) + 3):
            an = (a + b) / 2
            b = (a * b).sqrt()
            t -= p * (a - an) * (a - an)
            a = an; p *= 2
        r = (a + b) * (a + b) / (4 * t)
    return +r

def phi(q):                      # sum_{n in Z} q^{n^2}
    s = D(1); n = 1; e = eps()
    while True:
        t = q ** (n * n)
        if abs(t) < e: break
        s += 2 * t; n += 1
    return s

def qpoch(a, q):                 # (a;q)_infinity
    p = D(1); t = D(a); e = eps()
    while abs(t) > e:
        p *= (1 - t); t *= q
    return p

def euler(q): return qpoch(q, q)  # (q;q)_infinity

def P(q):                        # Eisenstein E2 = 1 - 24 sum k q^k/(1-q^k)
    s = D(0); qk = D(1); k = 0; e = eps()
    while True:
        k += 1; qk *= q
        if abs(qk) * k < e: break
        s += k * qk / (1 - qk)
    return 1 - 24 * s

def E4(q):
    s = D(0); qk = D(1); k = 0; e = eps()
    while True:
        k += 1; qk *= q
        if abs(qk) * k ** 3 < e: break
        s += k ** 3 * qk / (1 - qk)
    return 1 + 240 * s

def F21half(x):                  # z = 2F1(1/2,1/2;1;x), and dz/dx
    s = D(0); ds = D(0); c = D(1); xp = D(1); n = 0; e = eps()
    while True:
        term = c * xp
        s += term
        if n > 0: ds += c * n * xp / x
        if abs(term) * (n + 1) < e and n > 5: break
        c = c * (D(2 * n + 1) / D(2 * n + 2)) ** 2
        xp *= x; n += 1
    return s, ds

def F32half(X):                  # 3F2(1/2,1/2,1/2;1,1;X)
    s = D(0); c = D(1); xp = D(1); n = 0; e = eps()
    while True:
        term = c * xp; s += term
        if abs(term) < e and n > 5: break
        c = c * (D(2 * n + 1) / D(2 * n + 2)) ** 3
        xp *= X; n += 1
    return s

def show(label, val, ref=None):
    if ref is None:
        print(f"{label}: {val}")
    else:
        d = abs(D(val) - D(ref))
        print(f"{label}: |diff| = {d:.3E}")

setprec(60)
PI = dpi()
print("pi =", PI)

print("\n== 1. S-duality in Ramanujan's symmetric form ==")
a = D("0.9"); b = PI / a
show("sqrt(a) phi(e^-a^2) vs sqrt(b) phi(e^-b^2), ab=pi", a.sqrt() * phi((-a * a).exp()), b.sqrt() * phi((-b * b).exp()))
a = D("1.3"); b = PI * PI / a
lhs = a ** (D(1) / 4) * (-a / 12).exp() * euler((-2 * a).exp())
rhs = b ** (D(1) / 4) * (-b / 12).exp() * euler((-2 * b).exp())
show("a^(1/4) e^(-a/12) f(-e^-2a) vs b-version, ab=pi^2", lhs, rhs)

print("\n== 2. (x,z,q) chart: z = phi^2, x = 1 - phi(-q)^4/phi(q)^4 ==")
x0 = D("0.3")
z, dz = F21half(x0)
z1, _ = F21half(1 - x0)
q = (-PI * z1 / z).exp()
show("phi(q)^2 vs 2F1(1/2,1/2;1;x)", phi(q) ** 2, z)
show("x vs 1 - phi(-q)^4/phi(q)^4", 1 - (phi(-q) / phi(q)) ** 4, x0)
show("P(q^2) vs (1-2x)z^2 + 6x(1-x) z z'", P(q * q), (1 - 2 * x0) * z * z + 6 * x0 * (1 - x0) * z * dz)
show("Clausen: z^2 vs 3F2(4x(1-x))", z * z, F32half(4 * x0 * (1 - x0)))
# catalogue entry: f(-q^2) = sqrt(z) 2^(-1/3) (x(1-x)/q)^(1/12)
show("f(-q^2) vs sqrt(z) 2^(-1/3) (x(1-x)/q)^(1/12)", euler(q * q), z.sqrt() * D(2) ** (-D(1) / 3) * (x0 * (1 - x0) / q) ** (D(1) / 12))
# duplication: q -> q^2
xd = ((1 - (1 - x0).sqrt()) / (1 + (1 - x0).sqrt())) ** 2
show("duplication x(q^2)", 1 - (phi(-q * q) / phi(q * q)) ** 4, xd)
show("duplication z(q^2)", phi(q * q) ** 2, z * (1 + (1 - x0).sqrt()) / 2)
# change of sign: q -> -q
show("change of sign x(-q)", 1 - (phi(q) / phi(-q)) ** 4, x0 / (x0 - 1))
show("change of sign z(-q)", phi(-q) ** 2, z * (1 - x0).sqrt())

print("\n== 3. Modular equations of degree 3, 5, 7 (theta-function check at q=0.07) ==")
q = D("0.07")
def xof(q): return 1 - (phi(-q) / phi(q)) ** 4
al = xof(q)
be = xof(q ** 3)
show("deg 3: (ab)^(1/4)+((1-a)(1-b))^(1/4) - 1", (al * be) ** (D(1) / 4) + ((1 - al) * (1 - be)) ** (D(1) / 4), 1)
be = xof(q ** 5)
show("deg 5: (ab)^(1/2)+((1-a)(1-b))^(1/2)+2(16ab(1-a)(1-b))^(1/6) - 1",
     (al * be).sqrt() + ((1 - al) * (1 - be)).sqrt() + 2 * (16 * al * be * (1 - al) * (1 - be)) ** (D(1) / 6), 1)
be = xof(q ** 7)
show("deg 7: (ab)^(1/8)+((1-a)(1-b))^(1/8) - 1", (al * be) ** (D(1) / 8) + ((1 - al) * (1 - be)) ** (D(1) / 8), 1)

print("\n== 4. Fixed point of S on the modular curve -> singular moduli ==")
show("k_3^2 = (2-sqrt3)/4", xof((-PI * D(3).sqrt()).exp()), (2 - D(3).sqrt()) / 4)
show("k_7^2 = (8-3sqrt7)/16", xof((-PI * D(7).sqrt()).exp()), (8 - 3 * D(7).sqrt()) / 16)

print("\n== 5. Rogers-Ramanujan continued fraction ==")
def RR_cf(q, depth=400):
    v = D(1)
    for k in range(depth, 0, -1):
        v = 1 + q ** k / v
    return q ** (D(1) / 5) / v
def RR_prod(q):
    return q ** (D(1) / 5) * qpoch(q, q ** 5) * qpoch(q ** 4, q ** 5) / (qpoch(q ** 2, q ** 5) * qpoch(q ** 3, q ** 5))
qq = D("0.4")
show("CF vs product at q=0.4", RR_cf(qq), RR_prod(qq))
q = (-2 * PI).exp()
R = RR_cf(q)
gold = (1 + D(5).sqrt()) / 2
print("R(e^-2pi) =", R)
show("R(e^-2pi) vs sqrt((5+sqrt5)/2) - phi", R, ((5 + D(5).sqrt()) / 2).sqrt() - gold)
q15 = q ** (D(1) / 5)
show("1/R - 1 - R vs eta(tau/5)/eta(5tau)", 1 / R - 1 - R, euler(q15) / (q15 * euler(q ** 5)))
show("... = sqrt5 at tau=i", 1 / R - 1 - R, D(5).sqrt())
show("1/R^5 - 11 - R^5 vs (eta(tau)/eta(5tau))^6", 1 / R ** 5 - 11 - R ** 5, (euler(q) / euler(q ** 5)) ** 6 / q)
show("minimal polynomial R^4+2R^3-6R^2-2R+1", R ** 4 + 2 * R ** 3 - 6 * R ** 2 - 2 * R + 1, 0)

print("\n== 6. E2 anomaly: n P(e^-2pi sqrt n) + P(e^-2pi/sqrt n) = 6 sqrt(n)/pi ==")
for n in (3, 7, 58):
    sn = D(n).sqrt()
    show(f"n={n}", n * P((-2 * PI * sn).exp()) + P((-2 * PI / sn).exp()), 6 * sn / PI)

print("\n== 7. 1/pi: structural derivation of (a_n, b_n) in the classical base ==")
for n, a_ref, b_ref in ((3, Fr(1, 4), Fr(3, 2)), (7, Fr(5, 16), Fr(21, 8))):
    sn = D(n).sqrt()
    q = (-PI * sn).exp()
    x = xof(q); z = phi(q) ** 2
    X = 4 * x * (1 - x)
    bn = sn * (1 - 2 * x)
    Rn = 2 * sn * (P(q * q) - 3 / (PI * sn)) / (z * z)
    an = bn / 3 - Rn / 6
    print(f"n={n}: X = {X:.30f}  b = {bn:.30f}  a = {an:.30f}")
    show("   b vs sqrt(n(1-X))", bn, (n * (1 - X)).sqrt())
    show(f"   a vs {a_ref}", an, D(a_ref.numerator) / D(a_ref.denominator))
    show(f"   b vs {b_ref}", bn, D(b_ref.numerator) / D(b_ref.denominator))

def series_sum(term_ratio, lin, X, kmax=4000):
    # sum_k c_k (lin[0] + lin[1] k) X^k with c_{k+1}/c_k = term_ratio(k)
    s = D(0); c = D(1); xp = D(1); e = eps()
    for k in range(kmax):
        t = c * xp * (lin[0] + lin[1] * k)
        s += t
        if abs(c * xp) * (k + 1) < e and k > 3: break
        c *= term_ratio(k); xp *= X
    return s

r2 = lambda k: (D(2 * k + 1) / D(2 * k + 2)) ** 3
show("sum (6k+1) c_k/4^k vs 4/pi", series_sum(r2, (D(1), D(6)), D(1) / 4), 4 / PI)
show("sum (42k+5) c_k/64^k vs 16/pi", series_sum(r2, (D(5), D(42)), D(1) / 64), 16 / PI)

# signature 4: (4k)!/(k!^4) ; ratio = (4k+1)(4k+2)(4k+3)(4k+4)/(k+1)^4
r4 = lambda k: D((4 * k + 1) * (4 * k + 2) * (4 * k + 3) * (4 * k + 4)) / D((k + 1) ** 4)
S = series_sum(r4, (D(1103), D(26390)), D(1) / D(396) ** 4)
show("Ramanujan 1103 series vs 1/pi", 2 * D(2).sqrt() / 9801 * S, 1 / PI)
# signature 6: (6k)!/((3k)! k!^3)
r6 = lambda k: D((6 * k + 1) * (6 * k + 2) * (6 * k + 3) * (6 * k + 4) * (6 * k + 5) * (6 * k + 6)) / D((3 * k + 1) * (3 * k + 2) * (3 * k + 3) * (k + 1) ** 3)
S = series_sum(r6, (D(13591409), D(545140134)), -D(1) / D(640320) ** 3)
show("Chudnovsky series vs 1/pi", 12 * S / (D(640320) ** 3).sqrt(), 1 / PI)

print("\n== 8. Where 396^4 and 640320^3 come from ==")
q = (-PI * D(58).sqrt()).exp()
t = (euler(q) / euler(q * q)) ** 24 / q
j2 = t + 128 + 4096 / t
print("j_2(sqrt(-58)/2) =", j2, "  396^4 =", 396 ** 4)
q = -(-PI * D(163).sqrt()).exp()
j = E4(q) ** 3 / (q * euler(q) ** 24)
print("j((1+sqrt(-163))/2) =", j, "  -640320^3 =", -640320 ** 3)
print("exact: 8*26390^2 == 58*(99^4-1):", 8 * 26390 ** 2 == 58 * (99 ** 4 - 1))
print("exact: 144*545140134^2 == 163*(640320^3+1728):", 144 * 545140134 ** 2 == 163 * (640320 ** 3 + 1728))
print("g_58: u=(5+sqrt29)/2, u^6+u^-6 =", ((5 + D(29).sqrt()) / 2) ** 6 + ((5 + D(29).sqrt()) / 2) ** -6, " 2*99^2 =", 2 * 99 ** 2)


# ====================================================================================================
# PART 2 - mock theta radial limits, exact q-series relations, partitions, lattice-reduction locks
# ====================================================================================================
print("\n\n##### PART 2 - mock theta radial limits, exact q-series relations, partitions, lattice-reduction locks #####")
# Part 2: mock theta functions, partitions, highly composite numbers, lattice-reduction "locks",
# Watson's S-transformation with Mordell-integral defect, Nahm/dilogarithm central-charge filter.
import math, time
from decimal import Decimal as D, getcontext, localcontext
from fractions import Fraction as Fr

def setprec(p): getcontext().prec = p
def eps(): return D(10) ** (-(getcontext().prec + 3))

def dpi():
    p0 = getcontext().prec
    with localcontext() as ctx:
        ctx.prec = p0 + 15
        a = D(1); b = D(1) / D(2).sqrt(); t = D(1) / D(4); p = D(1)
        for _ in range(int(math.log2(p0 + 15)) + 3):
            an = (a + b) / 2
            b = (a * b).sqrt()
            t -= p * (a - an) * (a - an)
            a = an; p *= 2
        r = (a + b) * (a + b) / (4 * t)
    return +r

# ---------- complex Decimal ----------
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
def mag(v): return v.mag() if isinstance(v, CD) else abs(v)

def mock_f(q):                    # f(q) = sum q^{n^2} / ((-q;q)_n)^2
    e = eps(); one = q * 0 + 1
    s = one; term = one; qn = one; n = 0
    q2nm1 = one / q               # q^{2n-1}
    while True:
        n += 1
        qn = qn * q
        q2nm1 = q2nm1 * q * q
        term = term * q2nm1 / ((1 + qn) * (1 + qn))
        s = s + term
        if n > 40 and mag(term) < e: break
    return s

def b_fun(q):                     # b(q) = (q;q)_inf / (-q;q)_inf^2
    e = eps(); one = q * 0 + 1
    num = one; den = one; qk = one
    while True:
        qk = qk * q
        if mag(qk) < e: break
        num = num * (1 - qk); den = den * (1 + qk)
    return num / (den * den)

print("== 9. Ramanujan's radial-limit claim for the third-order mock theta f(q) ==")
setprec(170)
t0 = time.time()
for qs in ("-0.994", "-0.996", "-0.998"):
    q = D(qs)
    fv = mock_f(q); bv = b_fun(q)
    print(f"q={qs}:  f(q) = {fv:.6E}   f(q)+b(q) = {(fv + bv):.12f}")
print("   (claimed limit as q -> -1:  4)   elapsed %.1fs" % (time.time() - t0))
setprec(90)
t0 = time.time()
for rs in ("0.98", "0.99", "0.995"):
    q = CD(0, D(rs))
    fv = mock_f(q); bv = b_fun(q)
    dv = fv - bv
    print(f"q={rs}i:  |f(q)| = {fv.mag():.4E}   f(q)-b(q) = {dv.re:.10f} + {dv.im:.10f} i")
print("   (claimed limit as q -> i:  4i)   elapsed %.1fs" % (time.time() - t0))

# ---------- exact integer q-series ----------
def div1p(c, m, N):               # c /= (1+q^m)
    for i in range(m, N + 1): c[i] -= c[i - m]
def div1m(c, m, N):               # c /= (1-q^m)
    for i in range(m, N + 1): c[i] += c[i - m]
def mul1m(c, m, N):               # c *= (1-q^m)
    for i in range(N, m - 1, -1): c[i] -= c[i - m]
def mul1p(c, m, N):               # c *= (1+q^m)
    for i in range(N, m - 1, -1): c[i] += c[i - m]

def eulerian(N, step):            # sum_n q^{n^2} * prod of per-n factors; step(term, n, N) updates the product
    total = [0] * (N + 1); total[0] = 1
    term = [0] * (N + 1); term[0] = 1
    n = 0
    while (n + 1) ** 2 <= N:
        n += 1
        step(term, n, N)
        for i in range(N + 1 - n * n): total[i + n * n] += term[i]
    return total

N = 600
f_ser = eulerian(N, lambda t, n, N: (div1p(t, n, N), div1p(t, n, N)))            # 1/(-q;q)_n^2
phi_ser = eulerian(N, lambda t, n, N: div1p(t, 2 * n, N))                        # 1/(-q^2;q^2)_n
psi_ser = eulerian(N, lambda t, n, N: div1m(t, 2 * n - 1, N)); psi_ser[0] = 0    # sum_{n>=1} q^{n^2}/(q;q^2)_n
b_ser = [0] * (N + 1); b_ser[0] = 1
for k in range(1, N + 1):
    mul1m(b_ser, k, N); div1p(b_ser, k, N); div1p(b_ser, k, N)
sgn = lambda c: [(-1) ** i * v for i, v in enumerate(c)]
print("\n== 10. Linear relations among mock thetas modulo theta functions (exact, to q^600) ==")
print("2 phi(-q) - f(q) == b(q):", [2 * a - b for a, b in zip(sgn(phi_ser), f_ser)] == b_ser)
print("f(q) + 4 psi(-q) == b(q):", [a + 4 * b for a, b in zip(f_ser, sgn(psi_ser))] == b_ser)
print("f(q) first coefficients:", f_ser[:14])

# partitions
p = [0] * (N + 1); p[0] = 1
for k in range(1, N + 1): div1m(p, k, N)
print("\n== 11. One-bit mutations of modular Eulerian series ==")
print("sum q^{n^2}/(q;q)_n^2 == 1/(q;q)_inf:", eulerian(N, lambda t, n, N: (div1m(t, n, N), div1m(t, n, N))) == p)
odd = [0] * (N + 1); odd[0] = 1
for k in range(1, N + 1, 2): mul1p(odd, k, N)
print("sum q^{n^2}/(q^2;q^2)_n == (-q;q^2)_inf:", eulerian(N, lambda t, n, N: div1m(t, 2 * n, N)) == odd)

print("\n== 12. Ramanujan's asymptotic for coefficients of f(q) (last letter) ==")
setprec(40); PI = dpi()
for n in (50, 100, 200, 400, 600):
    lead = (-1) ** (n - 1) * (PI * (D(n) / 6 - D(1) / 144).sqrt()).exp() / (2 * (D(n) - D(1) / 24).sqrt())
    err_scale = (PI / 2 * (D(n) / 6 - D(1) / 144).sqrt()).exp() / (D(n) - D(1) / 24).sqrt()
    print(f"n={n}: alpha(n) = {f_ser[n]}   main term = {lead:.3f}   (alpha-main)/claimed error scale = {(D(f_ser[n]) - lead) / err_scale:.4f}")

print("\n== 13. Partitions: Hardy-Ramanujan, congruences and the 7^3 failure ==")
print("p(200) =", p[200])
C = PI * (D(2) / 3).sqrt(); lam = (D(200) - D(1) / 24).sqrt()
first = (C * lam).exp() * (C * lam - 1) / (2 * lam ** 3) / (2 * PI * D(2).sqrt())
print(f"first term of Hardy-Ramanujan series at n=200: {first:.3f}")
print("p(5n+4) mod 5 all zero (n<=100):", all(p[5 * n + 4] % 5 == 0 for n in range(100)))
print("p(243) =", p[243], " mod 49 =", p[243] % 49, " mod 343 =", p[243] % 343)
print("smallest n with 24n = 1 mod 343:", next(n for n in range(1, 400) if (24 * n) % 343 == 1))
print("smallest n with 24n = 1 mod 125:", next(n for n in range(1, 400) if (24 * n) % 125 == 1), " p mod 125 =", p[next(n for n in range(1, 400) if (24 * n) % 125 == 1)] % 125)

# "most beautiful identity" found by ansatz lock
print("\n== 14. LOCK demo: eta-quotient ansatz for sum p(5n+4) q^n ==")
M = 100
target = [p[5 * n + 4] for n in range(M)]
def eta_pow(a, step, M):          # series of prod (1-q^{step k})^a, |a| small integer
    c = [0] * M; c[0] = 1
    for k in range(1, (M - 1) // step + 1):
        for _ in range(abs(a)):
            (mul1m if a > 0 else div1m)(c, step * k, M - 1)
    return c
hits = []
for a in range(-10, 11):
    A = eta_pow(a, 1, M)
    for b in range(-10, 11):
        B = eta_pow(b, 5, M)
        c0 = target[0]
        ok = 0
        for n in range(M):
            v = c0 * sum(A[i] * B[n - i] for i in range(0, n + 1) if (n - i) % 5 == 0)
            if v != target[n]: break
            ok += 1
        if ok >= 3: hits.append((a, b, c0, ok))
print("ansatz c*(q;q)^a*(q^5;q^5)^b, |a|,|b|<=10 (441 candidates); candidates matching >=3 coefficients:", hits)

# ---------- LLL integer relations ----------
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
                B[k] = [B[k][t] - r * B[j][t] for t in range(m)]
                Bs, mu = gs()
        if sum(x * x for x in Bs[k]) >= (delta - mu[k][k - 1] ** 2) * sum(x * x for x in Bs[k - 1]):
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]; Bs, mu = gs(); k = max(k - 1, 1)
    return B

def relation(xs, digits):
    Cs = 10 ** digits; n = len(xs); B = []
    for i, x in enumerate(xs):
        row = [0] * n + [int((x * Cs).to_integral_value())]; row[i] = 1; B.append(row)
    R = sorted(lll(B), key=lambda v: sum(t * t for t in v))
    return R[0][:n], R[0][n]

print("\n== 15. LOCK demo: lattice reduction recovers the algebraic/integer data ==")
setprec(80); PI = dpi()
def RR_cf(q, depth=300):
    v = D(1)
    for k in range(depth, 0, -1): v = 1 + q ** k / v
    return q ** (D(1) / 5) / v
R = RR_cf((-2 * PI).exp())
for dg in (8, 12, 20, 40):
    print(f"  min poly of R(e^-2pi), {dg} digits ->", relation([R ** k for k in range(5)], dg))
def sums58():
    s0 = D(0); s1 = D(0); c = D(1); X = D(1) / D(396) ** 4; xp = D(1)
    for k in range(60):
        s0 += c * xp; s1 += k * c * xp
        c *= D((4 * k + 1) * (4 * k + 2) * (4 * k + 3) * (4 * k + 4)) / D((k + 1) ** 4); xp *= X
    return s0, s1
S0, S1 = sums58()
for dg in (12, 16, 20, 24, 40):
    print(f"  relation among (sqrt2/pi, S0, S1), {dg} digits ->", relation([D(2).sqrt() / PI, S0, S1], dg))
bN = (58 * (1 - D(1) / D(99) ** 4)).sqrt()
aN = (1 / PI - bN * S1) / S0
print("  structural route: b = sqrt(58(1-99^-4)); a = (1/pi - b S1)/S0;  a*9801/(2 sqrt2) =", aN * 9801 / (2 * D(2).sqrt()))
print("                    b*9801/(2 sqrt2) =", bN * 9801 / (2 * D(2).sqrt()))


# ====================================================================================================
# PART 3 - Watson's S-transformation with Mordell defect, Nahm filter, highly composite numbers
# ====================================================================================================
print("\n\n##### PART 3 - Watson's S-transformation with Mordell defect, Nahm filter, highly composite numbers #####")
# Part 3 (double precision is enough here): Watson's S-transformation of the mock theta f with its
# Mordell-integral defect; Nahm/dilogarithm effective-central-charge filter; saddle-point asymptotics of
# the Rogers-Ramanujan sum; superior highly composite numbers as a Lagrangian relaxation.
import math
import numpy as np
from fractions import Fraction as Fr
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import spence

def mock_f(q):
    s = 1.0; term = 1.0
    for n in range(1, 400):
        term *= q ** (2 * n - 1) / (1 + q ** n) ** 2
        s += term
        if abs(term) < 1e-18: break
    return s

def omega(q):                     # omega(q) = sum_{n>=0} q^{2n(n+1)} / ((q;q^2)_{n+1})^2
    s = 0.0; den = 1.0
    for n in range(0, 200):
        den *= (1 - q ** (2 * n + 1))
        t = q ** (2 * n * (n + 1)) / den ** 2
        s += t
        if abs(t) < 1e-18: break
    return s

print("== 16. Watson (1936): S-transformation of f(q) with Mordell-integral defect ==")
for alpha in (0.7, 1.0, 2.0, 3.0, 5.0):
    beta = math.pi ** 2 / alpha
    q = math.exp(-alpha); q1 = math.exp(-beta)
    lhs = q ** (-1 / 24) * mock_f(q)
    dual = 2 * math.sqrt(2 * math.pi / alpha) * q1 ** (4 / 3) * omega(q1 ** 2)
    def integrand(t, alpha=alpha):
        if t < 1e-9: return 2 / 3
        a = alpha * t; b = 1.5 * alpha * t     # sinh(a)/sinh(b) written without overflow
        ratio = math.exp(a - b) * (-math.expm1(-2 * a)) / (-math.expm1(-2 * b))
        return ratio * math.exp(-1.5 * alpha * t * t)
    I, err = quad(integrand, 0, 60 / math.sqrt(alpha), epsabs=1e-14, epsrel=1e-14, limit=400)
    defect = 4 * math.sqrt(3 * alpha / (2 * math.pi)) * I
    print(f"alpha={alpha}: LHS={lhs:.12f}  modular image={dual:.12f}  Mordell defect={defect:.12f}  LHS-(sum)={lhs - dual - defect:+.2e}")

print("\n== 17. Nahm filter: effective central charge of sum q^{A n^2/2}/(q;q)_n ==")
def Li2(x): return spence(1 - x)
def Lrog(x): return Li2(x) + 0.5 * math.log(x) * math.log(1 - x)
for A in (Fr(1, 2), Fr(1), Fr(3, 2), Fr(2), Fr(3), Fr(4)):
    Q = brentq(lambda Q: 1 - Q - Q ** float(A), 1e-12, 1 - 1e-12, xtol=1e-15)
    c = 6 / math.pi ** 2 * Lrog(1 - Q)
    best = Fr(c).limit_denominator(60)
    print(f"A={str(A):>4}: Q={Q:.12f}  c_eff={c:.12f}  nearest p/q (q<=60) = {best}  miss = {abs(c - best):.1e}")

print("\n== 18. Saddle-point exponent of the Rogers-Ramanujan sum G(q) ==")
def G(q):
    s = 1.0; t = 1.0
    for n in range(1, 4000):
        t *= q ** (2 * n - 1) / (1 - q ** n)
        s += t
        if t < 1e-17 * s and n > 10: break
    return s
for t in (0.2, 0.1, 0.05, 0.02):
    print(f"t={t}: t*log G(e^-t) = {t * math.log(G(math.exp(-t))):.6f}   (pi^2/15 = {math.pi ** 2 / 15:.6f})")
gold = (1 + 5 ** 0.5) / 2
print("Rogers L(1/phi^2) =", Lrog(1 / gold ** 2), " pi^2/15 =", math.pi ** 2 / 15, "; L(1/phi) =", Lrog(1 / gold), " pi^2/10 =", math.pi ** 2 / 10)

print("\n== 19. Superior highly composite numbers: exponent rule floor(1/(p^eps - 1)) vs brute force ==")
Nmax = 1_500_000
d = np.zeros(Nmax + 1, dtype=np.int32)
for i in range(1, Nmax + 1):
    d[i::i] += 1
logn = np.log(np.arange(1, Nmax + 1)); logd = np.log(d[1:])
primes = [2, 3, 5, 7, 11, 13, 17, 19, 23]
formula, brute = [], []
for e in np.arange(0.95, 0.19, -0.0005):
    n = 1
    for p in primes:
        n *= p ** int(math.floor(1 / (p ** e - 1) + 1e-12))
    if n <= Nmax and (not formula or formula[-1] != n): formula.append(n)
    m = int(np.argmax(logd - e * logn)) + 1
    if not brute or brute[-1] != m: brute.append(m)
print("formula :", formula)
print("brute   :", brute)
print("identical:", formula == brute)


# ====================================================================================================
# PART 4 - toy System-1 enumeration and triage
# ====================================================================================================
print("\n\n##### PART 4 - toy System-1 enumeration and triage #####")
# Part 4: a toy "System 1" experiment.
# Enumerate a small grammar of Eulerian q-series  sum_n q^{e(n)} * prod (s q^c; q^d)_n^{+-1}  (at most two factors),
# then triage every candidate with cheap, purely computational tests:
#   P  : product-type -> the exponents a_n in F = prod (1-q^n)^(-a_n) are periodic (eta/theta quotient: modular)
#   T0 : not a product, coefficients grow at most ~linearly (partial/false-theta-like, sigma(q)-like)
#   M  : exponential growth that ONE weight-1/2 multiplier (q^d;q^d)_inf, d in {1,2,4}, flattens to ~linear growth:
#        every exponential singularity cancels against a single modular multiplier
#        (mock theta functions, modular sums of products, modular x false-theta objects all land here)
#   J  : none of the above within this (deliberately tiny) multiplier library
import itertools
from collections import Counter
import numpy as np

N = 400

def binom_mul(c, s, m):           # c *= (1 - s q^m)
    if m > N: return
    for i in range(N, m - 1, -1): c[i] -= s * c[i - m]
def binom_div(c, s, m):           # c /= (1 - s q^m)
    if m > N: return
    for i in range(m, N + 1): c[i] += s * c[i - m]

def eulerian(expo, atoms):
    total = [0] * (N + 1); total[0] = 1
    term = [0] * (N + 1); term[0] = 1
    n = 0
    while True:
        n += 1
        if expo(n) > N: break
        for (s, c, d, e) in atoms:
            (binom_mul if e > 0 else binom_div)(term, s, c + d * (n - 1))
        sh = expo(n)
        for i in range(N + 1 - sh): total[i + sh] += term[i]
    return total

DIVS = [[d for d in range(1, n) if n % d == 0] for n in range(N + 1)]
def product_period(F, bound=24, maxT=60):
    L = [0] * (N + 1); a = [0] * (N + 1)
    for n in range(1, N + 1):
        L[n] = n * F[n] - sum(L[k] * F[n - k] for k in range(1, n))
        s = L[n] - sum(d * a[d] for d in DIVS[n])
        a[n] = s // n
        if abs(a[n]) > bound: return None
    for T in range(1, maxT + 1):
        if all(a[n] == a[n + T] for n in range(1, N - T + 1)): return T
    return None

PENT = sorted({(k * (3 * k - 1) // 2, 1 if k % 2 == 0 else -1) for k in range(-40, 41)})
def mul_euler(F, d):              # F * (q^d;q^d)_inf via the pentagonal number theorem
    out = np.zeros(N + 1, dtype=object)
    for e, s in PENT:
        e *= d
        if e > N: break
        out[e:] += s * F[:N + 1 - e]
    return out

def flat(c, k=1.0):               # growth at most ~n^k in two consecutive dyadic windows
    w = lambda a, b: max(abs(int(v)) for v in c[a + 1:b + 1]) + 1
    r1 = w(N // 2, N) / w(N // 4, N // 2); r2 = w(N // 4, N // 2) / w(N // 8, N // 4)
    return (r1 <= 1.6 * 2 ** k and r2 <= 1.6 * 2 ** k), max(r1, r2)

SYMS = {"(q;q)": (1, 1, 1), "(-q;q)": (-1, 1, 1), "(q;q^2)": (1, 1, 2), "(-q;q^2)": (-1, 1, 2),
        "(q^2;q^2)": (1, 2, 2), "(-q^2;q^2)": (-1, 2, 2)}
EXPOS = {"n^2": lambda n: n * n, "n^2+n": lambda n: n * n + n, "n(n+1)/2": lambda n: n * (n + 1) // 2, "2n^2": lambda n: 2 * n * n}
ATOMS = [(name, e) for name in SYMS for e in (-1, 1)]
KNOWN = {
    ("n^2", (("(-q;q)", -1), ("(-q;q)", -1))): "f(q)     3rd-order mock theta",
    ("n^2", (("(-q^2;q^2)", -1),)): "phi(q)   3rd-order mock theta",
    ("n^2", (("(q;q^2)", -1),)): "1+psi(q) 3rd-order mock theta",
    ("n^2", (("(-q;q)", -1),)): "f0(q)    5th-order mock theta",
    ("n^2+n", (("(-q;q)", -1),)): "f1(q)    5th-order mock theta",
    ("n^2", (("(-q;q^2)", 1),)): "phi0(q)  5th-order mock theta",
    ("n(n+1)/2", (("(-q;q)", 1),)): "psi1(q)  5th-order mock theta",
    ("2n^2", (("(q;q^2)", -1),)): "F0(q)    5th-order mock theta",
    ("n^2", (("(-q;q^2)", 1), ("(-q^2;q^2)", -1))): "S0(q)    8th-order mock theta (Gordon-McIntosh)",
    ("n(n+1)/2", (("(-q;q)", -1),)): "sigma(q) (Lost Notebook; Andrews-Dyson-Hickerson)",
    ("n^2", (("(q;q)", -1),)): "G(q) Rogers-Ramanujan",
    ("n^2+n", (("(q;q)", -1),)): "H(q) Rogers-Ramanujan",
    ("n^2", (("(q;q)", -1), ("(q;q)", -1))): "1/(q;q)_inf (partitions)",
}

def fmt(ename, combo):
    num = "".join(f"{nm}_n" for nm, e in combo if e > 0) or "1"
    den = "".join(f"{nm}_n" for nm, e in combo if e < 0)
    return f"sum q^({ename}) {num}" + (f" / {den}" if den else "")

print("== 20. Toy System-1 run: enumerate an Eulerian grammar, triage by product / growth / flattening tests ==")
seen = set(); out = []; n_expr = 0
for ename, efun in EXPOS.items():
    for size in (0, 1, 2):
        for combo in itertools.combinations_with_replacement(ATOMS, size):
            if size == 2 and combo[0][0] == combo[1][0] and combo[0][1] != combo[1][1]: continue
            n_expr += 1
            F = eulerian(efun, [SYMS[nm] + (e,) for nm, e in combo])
            key = tuple(F)
            if key in seen: continue
            seen.add(key)
            name = KNOWN.get((ename, combo), "")
            if product_period(F) is not None:
                out.append(("P", ename, combo, "", name)); continue
            Fa = np.array(F, dtype=object)
            ok, r = flat(Fa)
            if ok:
                out.append(("T0", ename, combo, f"growth {r:.2f}", name)); continue
            best = None
            for d in (1, 2, 4):
                ok, r = flat(mul_euler(Fa, d))
                if ok and (best is None or r < best[1]): best = (d, r)
            out.append(("M", ename, combo, f"x(q^{best[0]};q^{best[0]})_inf -> growth {best[1]:.2f}", name) if best
                       else ("J", ename, combo, "", name))
print(f"{n_expr} expressions -> {len(out)} distinct series (to q^{N}); classes: {dict(Counter(o[0] for o in out))}")
print("where the known objects landed:")
for o in out:
    if o[4]: print(f"  [{o[0]:>2}] {o[4]:52s} {fmt(o[1], o[2]):44s} {o[3]}")
print("unnamed members of class M:", sum(1 for o in out if o[0] == "M" and not o[4]))


# ====================================================================================================
# PART 5 - cubic base 1/pi law, a non-mock member of class M
# ====================================================================================================
print("\n\n##### PART 5 - cubic base 1/pi law, a non-mock member of class M #####")
# Part 5: two leftovers - (i) the cubic (signature-3) base obeys the same law b = sqrt(N(1-X)) with |q| = exp(-pi sqrt N);
# (ii) one "class M" member that is NOT mock: sum q^{n^2+n}/(q;q)_n^2 = (false theta)/(q;q)_inf.
import math
print("== 21. Signature 3: b^2 = N(1-X) with X = 4x(1-x), x = c^3/a^3 (Borwein cubic theta functions) ==")
def cubic_X(q):                   # q real, |q|<1 (may be negative)
    a = sum(q ** (m * m + m * n + n * n) for m in range(-40, 41) for n in range(-40, 41))
    prod = lambda Q: math.prod(1 - Q ** k for k in range(1, 400))
    c3 = 27 * q * prod(q ** 3) ** 9 / prod(q) ** 3          # c(q)^3, c = 3 q^(1/3) (q^3;q^3)^3/(q;q)
    x = c3 / a ** 3
    return 4 * x * (1 - x)
def s3(k):                        # (1/2)_k (1/3)_k (2/3)_k / k!^3
    return math.comb(2 * k, k) ** 2 * math.comb(3 * k, k) / 108 ** k
for label, a, b, X, sign in (("27/(4pi) = sum (2+15k) s_k (2/27)^k", 8 / 27, 60 / 27, 2 / 27, +1),
                             ("4/(sqrt3 pi) = sum (5k+1) s_k (-9/16)^k", math.sqrt(3) / 4, 5 * math.sqrt(3) / 4, -9 / 16, -1)):
    S = sum(s3(k) * (a + b * k) * X ** k for k in range(0, 250))
    Nn = b * b / (1 - X)
    q = sign * math.exp(-math.pi * math.sqrt(Nn))
    print(f"{label}:  pi*sum = {math.pi * S:.15f}   N = b^2/(1-X) = {Nn:.12f}   X(q=+-e^(-pi sqrt N)) = {cubic_X(q):.12f}  (target {X:.12f})")

print("\n== 22. A non-mock member of class M ==")
N = 300
def div1m(c, m):
    for i in range(m, N + 1): c[i] += c[i - m]
tot = [0] * (N + 1); tot[0] = 1; term = [0] * (N + 1); term[0] = 1; n = 0
while (n + 1) * (n + 2) <= N:
    n += 1; div1m(term, n); div1m(term, n)
    for i in range(N + 1 - n * (n + 1)): tot[i + n * (n + 1)] += term[i]
for k in range(1, N + 1):          # multiply by (q;q)_inf
    for i in range(N, k - 1, -1): tot[i] -= tot[i - k]
false_theta = [0] * (N + 1)
m = 0
while m * (m + 1) // 2 <= N:
    false_theta[m * (m + 1) // 2] = (-1) ** m; m += 1
print("(q;q)_inf * sum q^{n^2+n}/(q;q)_n^2 == sum_{n>=0} (-1)^n q^{n(n+1)/2}:", tot == false_theta)
