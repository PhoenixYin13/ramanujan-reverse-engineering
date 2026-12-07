#!/usr/bin/env python3
"""
ramanujan_pi_extras_check.py  --  the 13 "extra" 1/pi series of the H2 sweep: exact list, numerical values, literature rows.
Pure standard library; integer and rational arithmetic only (no floats in any reported digit).

What it does
  1. Reads the section "H2(d) blind sweep for 1/pi series" of ramanujan_hypotheses_log.txt and extracts every generated series
         sum_{k>=0} s_k (A + B k) X^k = C/pi ,      s_k = (1/2)_k (1/r)_k (1-1/r)_k / k!^3 ,   r = 2, 3, 4, 6
     (r=2: C(2k,k)^3/64^k;  r=3: (2k)!(3k)!/(k!^5 108^k);  r=4: (4k)!/(k!^4 256^k);  r=6: (6k)!/((3k)! k!^3 1728^k)).
     A row marked "<-- Ramanujan (nn)" in the log is one of the 16 rational series of the 1914 paper; the unmarked rows are the extras.
  2. Sums each series with a rigorous tail bound and prints the value to 60 digits and the size of  |sum - C/pi|  (target: < 1e-110).
     pi comes from Machin's formula, square roots from math.isqrt; nothing from the log except r, X, A, B, C is used.
  3. Compares each extra with the row of Tables 1-2 of J. Guillera, "Bilateral Ramanujan-like series for 1/pi^k and their
     congruences", arXiv:1908.05123, in which the same (s, z_0) occurs.  A table row (a_0, a_1, v_0, chi_0) stands for
         sum_n (1/2)_n (s)_n (1-s)_n / n!^3  (a_0 + a_1 n) z_0^n = v_0 sqrt(-chi_0) / pi .
     The rows below were read from the arXiv HTML through a page-fetch tool (machine-extracted text); the script checks that each
     row is the SAME identity as the log's, i.e. (a_0, a_1) = m (A, B) and v_0^2 (-chi_0) = m^2 C^2 for one rational m,
     and that the row as printed sums to v_0 sqrt(-chi_0)/pi.

Usage:  python3 ramanujan_pi_extras_check.py [path/to/ramanujan_hypotheses_log.txt]
"""
import re, sys, time
from fractions import Fraction as Fr
from math import isqrt

T0 = time.time()
LOG = sys.argv[1] if len(sys.argv) > 1 else "ramanujan_hypotheses_log.txt"
DIG = 110                      # digits of agreement demanded
GUARD = 25
SCALE = 10 ** (DIG + GUARD)

# rows of Guillera, arXiv:1908.05123, Tables 1-2:  (r, z_0) -> (row number, a_0, a_1, v_0, chi_0)
GUILLERA = {
    (2, Fr(-1, 8)):        (2, 1, 6, 1, -8),
    (3, Fr(1, 2)):         (28, 1, 6, 3, -3),
    (3, Fr(-9, 16)):       (22, 3, 15, 4, -3),
    (4, Fr(32, 81)):       (14, 4, 28, 9, -4),
    (4, Fr(-256, 3969)):   (9, 8, 65, 9, -7),
    (6, Fr(27, 125)):      (41, 6, 56, 5, -20),
    (6, Fr(8, 1331)):      (43, 40, 504, 11, -132),
    (6, Fr(-64, 125)):     (34, 8, 63, 5, -15),
    (6, Fr(-27, 512)):     (35, 15, 154, 16, -8),
    (6, Fr(-1, 512)):      (36, 25, 342, 16, -24),
    (6, Fr(-9, 64000)):    (37, 279, 4554, 80, -120),
    (6, Fr(-1, 512000)):   (38, 789, 16254, 640, -15),
    (6, Fr(-1, 85184000)): (39, 10177, 261702, 880, -1320),
}
SNAME = {2: "(1/2,1/2,1/2)", 3: "(1/2,1/3,2/3)", 4: "(1/2,1/4,3/4)", 6: "(1/2,1/6,5/6)"}


def say(s=""):
    print(s, flush=True)


def ratio(r, k):
    """s_{k+1}/s_k"""
    if r == 2:
        return Fr((2 * k + 1) ** 3, (2 * k + 2) ** 3)
    return Fr((2 * k + 1) * (r * k + 1) * (r * k + r - 1), 2 * r * r * (k + 1) ** 3)


def series(r, X, A, B):
    """sum s_k (A + B k) X^k as an integer multiple of 1/SCALE, with a rigorous error bound (in units of 1/SCALE).
    s_k is decreasing and s_0 = 1, so |term_k| <= |X|^k (|A| + |B| k) and the tail after K is at most
    |X|^(K+1) ( (|A| + |B|(K+1))/(1-|X|) + |B| |X|/(1-|X|)^2 )."""
    ax = abs(X)
    t = Fr(1)                                   # s_k X^k, exact
    tot = 0
    k = 0
    while True:
        tot += (t * (A + B * k) * SCALE).__floor__()          # each floor loses less than one unit
        tail = ax ** (k + 1) * ((abs(A) + abs(B) * (k + 1)) / (1 - ax) + abs(B) * ax / (1 - ax) ** 2)
        if tail * SCALE < Fr(1, 10 ** 6):
            break
        t = t * ratio(r, k) * X
        k += 1
    return tot, k + 1, k + 2                    # value, number of terms, error bound in units (floors + tail)


def arctan_inv(n, scale):
    """arctan(1/n) * scale, truncated; error below (number of terms) units"""
    x = scale // n
    n2 = n * n
    tot = x
    k = 1
    while x:
        x //= n2
        tot += (-x if k & 1 else x) // (2 * k + 1)
        k += 1
    return tot


def pi_scaled():
    big = SCALE * 10 ** 12
    return (16 * arctan_inv(5, big) - 4 * arctan_inv(239, big)) // 10 ** 12


def sqrt_scaled(q):
    """sqrt(q) * SCALE for a non-negative rational q, truncated"""
    return isqrt(q.numerator * SCALE * SCALE // q.denominator)


def dec(v, digits):
    """v/SCALE as a decimal string with the given number of digits after the point (truncated)"""
    sgn = "-" if v < 0 else ""
    v = abs(v) // 10 ** (DIG + GUARD - digits)
    s = str(v).rjust(digits + 1, "0")
    return sgn + s[:-digits] + "." + s[-digits:]


def frac_text(x):
    return str(x.numerator) if x.denominator == 1 else "%d/%d" % (x.numerator, x.denominator)


def surd_text(C2):
    """sqrt of a positive rational written as (p/q) sqrt(d) with d squarefree"""
    num, den = C2.numerator, C2.denominator
    n = num * den                                # sqrt(num/den) = sqrt(num*den)/den
    out, d, p = 1, n, 2
    while p * p <= d:
        while d % (p * p) == 0:
            d //= p * p; out *= p
        p += 1
    coef = Fr(out, den)
    if d == 1:
        return frac_text(coef)
    return ("" if coef == 1 else "(%s) " % frac_text(coef)) + "sqrt(%d)" % d


ROW = re.compile(r"r=(\d) q=([+-])e\^\(-pi sqrt\(([\d/]+)\)\):\s+X = (-?[\d/]+);\s+A \+ Bk = (-?\d+) \+ (-?\d+)k;\s+"
                 r"C = (.*?);\s+sums to 1/pi, \|err\|=(\S+)(.*)$")


def parse_C2(text):
    m = re.fullmatch(r"(?:\(([\d/]+)\))?sqrt\((\d+)\)", text)
    if m:
        return Fr(m.group(1) or 1) ** 2 * int(m.group(2))
    return Fr(text) ** 2


def read_rows(path):
    rows, on = [], False
    for line in open(path):
        if "H2(d) blind sweep for 1/pi series" in line:
            on = True; continue
        if on and line.startswith("== ") and "H2(d)" not in line:
            break
        m = ROW.search(line) if on else None
        if m:
            r, sg, N, X, A, B, C, err, mark = m.groups()
            mm = re.search(r"Ramanujan (\(\d+\))", mark)
            rows.append({"r": int(r), "sign": sg, "N": N, "X": Fr(X), "A": int(A), "B": int(B), "C2": parse_C2(C.strip()),
                         "Ctext": C.strip(), "log_err": err, "ram": mm.group(1) if mm else None, "line": line.strip()})
    return rows


def main():
    say("== the 1/pi series of the H2 sweep: exact list, values, literature rows ==")
    rows = read_rows(LOG)
    extras = [x for x in rows if not x["ram"]]
    say("  log: %s" % LOG)
    say("  rows in the section 'H2(d) blind sweep for 1/pi series': %d;  marked as Ramanujan 1914: %d;  unmarked (the extras): %d"
        % (len(rows), len(rows) - len(extras), len(extras)))
    if len(rows) != 29 or len(extras) != 13:
        say("  STOP: the log does not list 29 series with 13 extras; nothing below would be reliable.")
        return
    PI = pi_scaled()
    say("  arithmetic: exact rationals for the terms, sums carried to %d digits; pi from Machin's formula; demanded agreement: %d digits"
        % (DIG + GUARD, DIG))
    say("  series form:  sum_{k>=0} s_k (A + B k) X^k = C/pi,   s_k = (1/2)_k (1/r)_k (1-1/r)_k / k!^3\n")

    def check(r, X, A, B, C2):
        val, nterms, units = series(r, X, A, B)
        target = sqrt_scaled(C2) * SCALE // PI          # C/pi, scaled
        diff = abs(val - target)
        ok = diff < 10 ** GUARD                          # i.e. |sum - C/pi| < 10^-DIG
        expo = -(DIG + GUARD) + len(str(diff)) if diff else -(DIG + GUARD)
        return val, target, nterms, ok, expo

    say("  -- the 13 extra series (in the order of the log) --")
    allok = True
    for i, x in enumerate(extras, 1):
        val, target, nterms, ok, expo = check(x["r"], x["X"], x["A"], x["B"], x["C2"])
        allok &= ok
        say("  E%-2d r=%d  s=%s  q=%se^(-pi sqrt(%s))   X = %s   A + Bk = %d + %dk   C = %s"
            % (i, x["r"], SNAME[x["r"]], x["sign"], x["N"], frac_text(x["X"]), x["A"], x["B"], surd_text(x["C2"])))
        say("      series sum = %s" % dec(val, 60))
        say("      C/pi       = %s" % dec(target, 60))
        say("      |sum - C/pi| < 1e%d   (%d terms; agreement to %d digits: %s)" % (expo, nterms, DIG, ok))
        g = GUILLERA.get((x["r"], x["X"]))
        if g is None:
            say("      literature row: none entered"); allok = False
            continue
        row, a0, a1, v0, chi = g
        m = Fr(a0, x["A"])
        same = (Fr(a1, x["B"]) == m) and (Fr(v0 * v0 * (-chi)) == m * m * x["C2"])
        v2, t2, n2, ok2, e2 = check(x["r"], x["X"], a0, a1, Fr(v0 * v0 * (-chi)))
        allok &= same and ok2
        say("      Guillera, arXiv:1908.05123, Tables 1-2, row #%d: z_0 = %s, a_0 = %d, a_1 = %d, v_0 = %d, chi_0 = %d"
            % (row, frac_text(x["X"]), a0, a1, v0, chi))
        say("         same identity as the log's (a_0, a_1 = %s x (A, B); v_0 sqrt(-chi_0) = %s x C): %s;   row as printed sums to "
            "v_0 sqrt(-chi_0)/pi to %d digits: %s" % (frac_text(m), frac_text(m), same, DIG, ok2))
    say("\n  all 13 extras: numerical agreement to %d digits and identification with a table row: %s" % (DIG, allok))

    say("\n  -- control: the 16 rows the log marks as Ramanujan 1914 --")
    cok = True
    for x in rows:
        if not x["ram"]:
            continue
        val, target, nterms, ok, expo = check(x["r"], x["X"], x["A"], x["B"], x["C2"])
        cok &= ok
        say("  %-5s r=%d  X = %-14s A + Bk = %d + %dk   C = %-16s sum = %s...   |sum - C/pi| < 1e%d  %s"
            % (x["ram"], x["r"], frac_text(x["X"]), x["A"], x["B"], surd_text(x["C2"]), dec(val, 30), expo, ok))
    say("  all 16 controls agree to %d digits: %s" % (DIG, cok))
    say("\n  total %.1fs" % (time.time() - T0))


if __name__ == "__main__":
    main()
