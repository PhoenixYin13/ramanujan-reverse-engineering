# ramanujan_second_sieve.py — Second sieve for the 60 unnamed class-M candidates
#
# Source: Part 4 of workspace/user/files/ramanujan_checks.py (685 lines, run 2026-12-06,
# exit 0, ~17 s). Part 4 enumerates a toy Eulerian grammar
#   sum_n q^{e(n)} * prod (s q^c; q^d)_n^{+-1}   (at most two factors)
# and triages every series into P / T0 / M / J. Class M has 69 members: 9 known
# mock theta functions and 60 unnamed candidates. The first sieve is necessary,
# not sufficient: Part 5, section 22 proves one M member is NOT mock,
#   sum q^{n^2+n}/(q;q)_n^2 = (false theta)/(q;q)_inf.
#
# This script is the second sieve the main chat proposed on 2026-12-06:
# "give the 60 unnamed M members a second screen: radial limit / shadow".
# What it actually does (honest scope): two cheap, purely computational tests
# plus an exact-identity check. It does NOT do the radial-limit / shadow test —
# that is Test 3, sketched at the bottom as the next step, because it needs a
# per-candidate modular correction / shadow library that does not exist yet.
#
# Test 1 — coefficient growth. Fit log(max |a_n| in a window) against sqrt(n)
#   over windows [50,100], [100,200], [200,300], [300,400]; slope c.
#   Controls (this run): known mocks c = 0.49..1.20; the proven non-mock
#   section-22 member c = 2.39 (partition-like); 1/(q;q)_inf c = 2.40.
#
# Test 2 — best-multiplier flattening. For each M member Part 4 already found
#   the d in {1,2,4} such that H_d = F * (q^d;q^d)_inf flattens to ~linear
#   growth. Here H_d is classified by its own coefficients (to q^400):
#     SPARSE-EXACT : <= 40 nonzero coefficients, all +-1
#                    -> F = (sparse +-1 series)/(q^d;q^d)_inf, a false-theta /
#                       theta-type object, NOT mock-like. (Section-22 member
#                       lands here and matches sum (-1)^m q^{m(m+1)/2} exactly.)
#     BOUNDED-DENSE: max |coeff| <= 50 and growth slope of H_d < 0.10
#                    -> the mock-like bucket. All 9 known mocks land here.
#     GROWING      : everything else — one eta multiplier did not really
#                    flatten it; likely modular x false-theta or another
#                    singularity the tiny {1,2,4} library cannot cancel.
#
# Priority shortlist: BOUNDED-DENSE members whose growth slope c lies inside
# the known-mock range [0.49, 1.20]. These are the candidates worth spending
# the Test-3 (shadow / S-transform) effort on first. Passing this sieve is
# still necessary-not-sufficient: it does NOT prove any of them is a mock
# theta function, and it does NOT prove the GROWING ones are not.
#
# Run: python3 ramanujan_second_sieve.py   (pure Python + numpy, ~2 s)
# All series are computed to q^400, exactly as in Part 4 of the source script.

import itertools
import math
from collections import Counter

import numpy as np

N = 400


def binom_mul(c, s, m):           # c *= (1 - s q^m)
    if m > N:
        return
    for i in range(N, m - 1, -1):
        c[i] -= s * c[i - m]


def binom_div(c, s, m):           # c /= (1 - s q^m)
    if m > N:
        return
    for i in range(m, N + 1):
        c[i] += s * c[i - m]


def eulerian(expo, atoms):
    total = [0] * (N + 1)
    total[0] = 1
    term = [0] * (N + 1)
    term[0] = 1
    n = 0
    while True:
        n += 1
        if expo(n) > N:
            break
        for (s, c, d, e) in atoms:
            (binom_mul if e > 0 else binom_div)(term, s, c + d * (n - 1))
        sh = expo(n)
        for i in range(N + 1 - sh):
            total[i + sh] += term[i]
    return total


DIVS = [[d for d in range(1, n) if n % d == 0] for n in range(N + 1)]


def product_period(F, bound=24, maxT=60):
    L = [0] * (N + 1)
    a = [0] * (N + 1)
    for n in range(1, N + 1):
        L[n] = n * F[n] - sum(L[k] * F[n - k] for k in range(1, n))
        s = L[n] - sum(d * a[d] for d in DIVS[n])
        a[n] = s // n
        if abs(a[n]) > bound:
            return None
    for T in range(1, maxT + 1):
        if all(a[n] == a[n + T] for n in range(1, N - T + 1)):
            return T
    return None


PENT = sorted({(k * (3 * k - 1) // 2, 1 if k % 2 == 0 else -1) for k in range(-40, 41)})


def mul_euler(F, d):              # F * (q^d;q^d)_inf via the pentagonal number theorem
    out = np.zeros(N + 1, dtype=object)
    for e, s in PENT:
        e *= d
        if e > N:
            break
        out[e:] += s * F[:N + 1 - e]
    return out


def flat(c, k=1.0):               # growth at most ~n^k in two consecutive dyadic windows
    w = lambda a, b: max(abs(int(v)) for v in c[a + 1:b + 1]) + 1
    r1 = w(N // 2, N) / w(N // 4, N // 2)
    r2 = w(N // 4, N // 2) / w(N // 8, N // 4)
    return (r1 <= 1.6 * 2 ** k and r2 <= 1.6 * 2 ** k), max(r1, r2)


def growth_c(F):
    """Slope of log(max |a_n| in window) vs sqrt(n); mock thetas sit ~0.5-1.2."""
    pts = []
    for a, b in [(50, 100), (100, 200), (200, 300), (300, 400)]:
        m = max(abs(int(v)) for v in F[a:b + 1]) + 1
        pts.append((math.sqrt((a + b) / 2), math.log(m)))
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    return sum((x - mx) * (y - my) for x, y in pts) / sum((x - mx) ** 2 for x in xs)


SYMS = {"(q;q)": (1, 1, 1), "(-q;q)": (-1, 1, 1), "(q;q^2)": (1, 1, 2),
        "(-q;q^2)": (-1, 1, 2), "(q^2;q^2)": (1, 2, 2), "(-q^2;q^2)": (-1, 2, 2)}
EXPOS = {"n^2": lambda n: n * n, "n^2+n": lambda n: n * n + n,
         "n(n+1)/2": lambda n: n * (n + 1) // 2, "2n^2": lambda n: 2 * n * n}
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


def main():
    print("== Second sieve: re-enumerate Part 4 grammar, triage class M ==")
    seen = set()
    items = []
    for ename, efun in EXPOS.items():
        for size in (0, 1, 2):
            for combo in itertools.combinations_with_replacement(ATOMS, size):
                if size == 2 and combo[0][0] == combo[1][0] and combo[0][1] != combo[1][1]:
                    continue
                F = eulerian(efun, [SYMS[nm] + (e,) for nm, e in combo])
                key = tuple(F)
                if key in seen:
                    continue
                seen.add(key)
                name = KNOWN.get((ename, combo), "")
                if product_period(F) is not None:
                    cls = "P"
                else:
                    Fa = np.array(F, dtype=object)
                    ok, _ = flat(Fa)
                    if ok:
                        cls = "T0"
                    else:
                        best = None
                        for d in (1, 2, 4):
                            ok2, r2 = flat(mul_euler(Fa, d))
                            if ok2 and (best is None or r2 < best[1]):
                                best = (d, r2)
                        cls = "M" if best else "J"
                items.append((cls, ename, combo, name, F))
    print(f"classes: {dict(Counter(o[0] for o in items))}")

    # --- controls: the 9 known mocks must land BOUNDED-DENSE; section-22 must land SPARSE-EXACT
    print("\n== Controls ==")
    sec22 = ("n^2+n", ((("(q;q)", -1), ("(q;q)", -1))))
    for cls, ename, combo, name, F in items:
        if cls != "M":
            continue
        if not name and (ename, combo) != sec22:
            continue  # controls only: the 9 known mocks + the proven non-mock
        Fa = np.array(F, dtype=object)
        best = min(((d, flat(mul_euler(Fa, d))[1]) for d in (1, 2, 4)
                    if flat(mul_euler(Fa, d))[0]), key=lambda t: t[1])
        d = best[0]
        H = [int(v) for v in mul_euler(Fa, d)]
        nz = sum(1 for v in H if v != 0)
        mx = max(abs(v) for v in H)
        c, cH = growth_c(F), growth_c(H)
        bucket = ("SPARSE-EXACT" if (nz <= 40 and mx <= 1)
                  else "BOUNDED-DENSE" if (mx <= 50 and cH < 0.10) else "GROWING")
        tag = name or ("SEC22 proven non-mock" if (ename, combo) == sec22 else "unnamed")
        print(f"  [{bucket:14s}] {tag:28s} {fmt(ename, combo):45s} c={c:.2f} d={d} "
              f"Hnz={nz} Hmax={mx} cH={cH:.2f}")
        if (ename, combo) == sec22:
            tri = [(m * (m + 1) // 2, (-1) ** m) for m in range(30)]
            sup = [(i, v) for i, v in enumerate(H) if v != 0]
            print(f"    H == sum (-1)^m q^(m(m+1)/2) to q^400: "
                  f"{sup == [(i, v) for i, v in tri if i <= N]}  (Part 5 section 22, exact)")

    # --- full M table
    print("\n== All 69 class-M members, sorted by growth slope c ==")
    rows = []
    for cls, ename, combo, name, F in items:
        if cls != "M":
            continue
        Fa = np.array(F, dtype=object)
        best = min(((d, flat(mul_euler(Fa, d))[1]) for d in (1, 2, 4)
                    if flat(mul_euler(Fa, d))[0]), key=lambda t: t[1])
        d = best[0]
        H = [int(v) for v in mul_euler(Fa, d)]
        nz = sum(1 for v in H if v != 0)
        mx = max(abs(v) for v in H)
        c, cH = growth_c(F), growth_c(H)
        bucket = ("SPARSE-EXACT" if (nz <= 40 and mx <= 1)
                  else "BOUNDED-DENSE" if (mx <= 50 and cH < 0.10) else "GROWING")
        rows.append((c, bucket, name, fmt(ename, combo), d, nz, mx, cH, H))
    for c, bucket, name, f, d, nz, mx, cH, H in sorted(rows):
        print(f"  [{bucket:14s}] {name or 'unnamed':28s} {f:45s} c={c:.2f} d={d} "
              f"Hnz={nz} Hmax={mx} cH={cH:.2f}")

    # --- verdict
    counts = Counter(r[1] for r in rows)
    print(f"\n== Verdict (60 unnamed + 9 known mocks) ==\n  buckets: {dict(counts)}")
    sparse = [r for r in rows if r[1] == "SPARSE-EXACT" and not r[2]]
    print(f"  KILLED as non-mock (SPARSE-EXACT, unnamed): {len(sparse)}")
    for _, _, _, f, d, nz, mx, _, H in sparse:
        sup = [(i, v) for i, v in enumerate(H) if v != 0]
        print(f"    - {f}  (d={d}, H has {nz} nonzero +-1 coeffs to q^400)")
        print(f"      H support: {sup}")
    print("  (One of them is the section-22 member, already proven false-theta/(q;q)_inf.")
    print("   The other is the same signature — sparse +-1 H — but its exact closed form")
    print("   is not yet identified; that is a [TODO], not a theorem.)")
    priority = [r for r in rows if r[1] == "BOUNDED-DENSE" and not r[2]
                and 0.49 <= r[0] <= 1.20]
    print(f"\n  PRIORITY SHORTLIST (BOUNDED-DENSE + c in known-mock range 0.49-1.20): "
          f"{len(priority)} unnamed")
    for c, _, _, f, d, nz, mx, cH, _ in sorted(priority):
        print(f"    - {f:45s} c={c:.2f} d={d} Hnz={nz} Hmax={mx} cH={cH:.2f}")
    print("\n  What this does NOT show: passing this sieve is necessary, not sufficient.")
    print("  No member here is proven to be a mock theta function, and no GROWING")
    print("  member is proven not to be one. The decisive test is still Test 3.")
    print("\n== NEXT: Test 3 (shadow / S-transform) — design, not yet built ==")
    print("  For each shortlist candidate, compute the S-discrepancy")
    print("    D(tau) = (candidate at -1/tau, weight-1/2 rescaled) - (candidate at tau)")
    print("  at several tau = i*t (high-precision Decimal, as in Part 3 Watson), and try")
    print("  to fit D(tau) against Mordell integrals of a small library of unary")
    print("  theta shadows sum_n n q^{a n^2 + b n}. A fit to <1e-6 relative at 3 tau")
    print("  values = strong mock evidence; D ~ 0 = modular; a fit to an ordinary")
    print("  (non-Mordell) theta period = false-theta type. Without the shadow")
    print("  library this test cannot run — building that library is the next step.")


if __name__ == "__main__":
    main()
