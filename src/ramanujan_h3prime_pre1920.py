#!/usr/bin/env python3
"""
ramanujan_h3prime_pre1920.py -- the pre-registered test of H3' with historically attributed parents only.

H3' (frozen, as stated before this run):
  1. take a "sum = product" identity;
  2. flip the sign inside its Pochhammer symbols (every non-empty subset of the symbol types present);
  3. keep the neighbours that pass the frozen stage-1 triage of ramanujan_hypotheses.py (class M);
  4. those are the candidate mock theta functions.

Parents: the Rogers-Ramanujan-Slater identities which the survey of Mc Laughlin, Sills and Zimmer (arXiv:1901.00946)
attributes to Euler (1748), Rogers (1894, 1917) or Ramanujan (lost notebook, i.e. Andrews 1981 / Andrews-Berndt I, II).
Each transcribed identity is accepted only if its sum side expands to a periodic infinite product (so a transcription
error cannot enter silently).  Tier 1 = explicit attribution; tier 2 adds the survey's specialisations of Euler's
identity; tier 3 adds its specialisations of Lebesgue's and Heine's identities.

Targets: the 17 functions of Ramanujan's letter of 12 January 1920, defined as in the letter.
Pre-registered pass mark (previous report): at least 12 of the 17 generated, with at most 25 candidates.

Needs ramanujan_hypotheses.py and ramanujan_hecke_probe.py in the same directory.  Pure standard library.
"""
import re, sys, time
from itertools import combinations
from fractions import Fraction
import ramanujan_hypotheses as R
import ramanujan_hecke_probe as P

T0 = time.time()
K, NV = P.K, 600

# ------------------------------------------------------------------------------------------------ general Eulerian series
SYMRE = re.compile(r"\((-?)(1|q(?:\^(\d+))?);q(?:\^(\d+))?\)_\{?(2n\+1|2n|n\+1|n)\}?(?:\^(\d))?")


def parse(text, e):
    out = []
    for m in SYMRE.finditer(text):
        sg = -1 if m.group(1) else 1
        c = 0 if m.group(2) == "1" else int(m.group(3) or 1)
        d = int(m.group(4) or 1)
        idx = m.group(5)
        pw = int(m.group(6) or 1) * e
        if idx == "n":
            out.append((sg, c, d, 0, pw))
        elif idx == "n+1":
            out.append((sg, c, d, 1, pw))
        elif idx == "2n":
            out += [(sg, c, 2 * d, 0, pw), (sg, c + d, 2 * d, 0, pw)]
        else:  # 2n+1
            out += [(sg, c, 2 * d, 1, pw), (sg, c + d, 2 * d, 0, pw)]
    return out


def gseries(sg, a, b, syms, N):
    """sum_{n>=0} sg^n q^((a n^2 + b n)/2) prod (s q^c; q^d)_{n+off}^e"""
    tot = [0] * (N + 1)
    term = [0] * (N + 1); term[0] = 1

    def apply(s, k, e):
        nonlocal term
        if k > N:
            return
        if k == 0:
            f = 1 - s
            if e < 0:
                raise ZeroDivisionError
            term = [t * f ** e for t in term]
            return
        for _ in range(abs(e)):
            if e > 0:
                for i in range(N, k - 1, -1):
                    term[i] -= s * term[i - k]
            else:
                for i in range(k, N + 1):
                    term[i] += s * term[i - k]

    for (s, c, d, off, e) in syms:
        for j in range(off):
            apply(s, c + d * j, e)
    n = 0
    while True:
        ex = (a * n * n + b * n) // 2
        if ex > N:
            break
        sn = -1 if (sg < 0 and n & 1) else 1
        for i in range(N + 1 - ex):
            t = term[i]
            if t:
                tot[i + ex] += sn * t
        for (s, c, d, off, e) in syms:
            apply(s, c + d * (n + off), e)
        n += 1
        if n > 4 * N + 10:
            break
    return tot


def show(sg, a, b, syms):
    def sym(s, c, d, off):
        x = ("-" if s < 0 else "") + ("1" if c == 0 else "q" if c == 1 else "q^%d" % c)
        return "(%s;%s)_%s" % (x, "q" if d == 1 else "q^%d" % d, "n" if off == 0 else "{n+%d}" % off)
    num = "".join(sym(s, c, d, off) + ("^%d" % e if e > 1 else "") for s, c, d, off, e in syms if e > 0)
    den = "".join(sym(s, c, d, off) + ("^%d" % -e if e < -1 else "") for s, c, d, off, e in syms if e < 0)
    ex = "(%d n^2 %+d n)/2" % (a, b)
    return "sum %sq^(%s) %s%s" % ("(-1)^n " if sg < 0 else "", ex, num or "1", (" / " + den) if den else "")


def minus_q(sg, a, b, syms):
    """the same identity with q replaced by -q, if it stays inside the family"""
    par = [((a * n * n + b * n) // 2) & 1 for n in range(8)]
    if all(p == 0 for p in par):
        f = 1
    elif all(p == (n & 1) for n, p in enumerate(par)):
        f = -1
    else:
        return None
    new = []
    for (s, c, d, off, e) in syms:
        if d & 1:
            return None
        new.append((s * (-1) ** c, c, d, off, e))
    return (sg * f, a, b, tuple(new))


def half_shift(sg, a, b, syms):
    """Gordon-McIntosh half-shift: replace n by n + 1/2 in the summand, then q by q^2 (constant factors dropped).
    (x q^c; q^d)_{n+off+1/2} in base q^2 is, up to a factor independent of n, (x q^(2c-d); q^(2d))_{n+off+1} when 2c-d >= 1
    and (x q^(2c+d); q^(2d))_{n+off} otherwise."""
    new = []
    for (s, c, d, off, e) in syms:
        if 2 * c - d >= 1:
            new.append((s, 2 * c - d, 2 * d, off + 1, e))
        else:
            new.append((s, 2 * c + d, 2 * d, off, e))
    return (sg, 2 * a, 2 * (a + b), tuple(new))


# ------------------------------------------------------------------------------------------------ parents (transcribed)
RAW = [
    # label, tier, attribution in the survey, sign, (a, b), numerator, denominator
    ("2.1.6", 1, "Euler 1748 = (A) of the letter", 1, (2, 0), "", "(q;q)_n^2"),
    ("2.1.10", 1, "Ramanujan, LN-II Entry 4.2.6", -1, (2, 0), "(q;q^2)_n", "(q^2;q^2)_n^2"),
    ("2.2.2", 1, "Ramanujan, LN-II Entry 5.3.6; S.4", -1, (2, 0), "(-q;q^2)_n", "(q^4;q^4)_n"),
    ("2.3.3", 1, "Ramanujan, LN-II Entry 4.2.8; S.6c", 1, (2, 0), "(-1;q)_n", "(q;q)_n (q;q^2)_n"),
    ("2.3.4", 1, "Ramanujan, LN-II Entry 4.2.9", 1, (2, 0), "(-q;q)_n", "(q;q)_n (q;q^2)_{n+1}"),
    ("2.3.5", 1, "Ramanujan, LN-II Entry 5.3.3", 1, (4, 0), "(q;q^2)_n^2", "(q^2;q^2)_{2n}"),
    ("2.3.6", 1, "Ramanujan, LN-II Entry 4.2.10; S.48", 1, (2, 2), "(-1;q^2)_n", "(q;q)_{2n}"),
    ("2.4.5", 1, "Ramanujan, LN-II Entry 1.7.14; S.12", 1, (1, 1), "(-1;q)_n", "(q;q)_n"),
    ("2.4.7", 1, "Ramanujan, LN-II Entry 1.7.13", 1, (2, 0), "(-q^2;q^2)_n", "(q;q)_{2n+1}"),
    ("2.5.1", 1, "Rogers 1894; S.14", 1, (2, 2), "", "(q;q)_n"),
    ("2.5.3", 1, "Rogers 1894; S.18 = (B) of the letter", 1, (2, 0), "", "(q;q)_n"),
    ("2.5.5", 1, "Rogers 1917; S.15", -1, (6, -4), "", "(-q;q^2)_n (q^4;q^4)_n"),
    ("2.5.6", 1, "Ramanujan, LN-I (11.2.7)", -1, (6, 4), "", "(-q;q^2)_{n+1} (q^4;q^4)_n"),
    ("2.5.7", 1, "Rogers 1894; S.19", -1, (6, 0), "", "(-q;q^2)_n (q^4;q^4)_n"),
    ("2.5.8", 1, "Rogers 1917; S.16", 1, (2, 4), "", "(q^4;q^4)_n"),
    ("2.5.9", 1, "Rogers 1894; S.20", 1, (2, 0), "", "(q^4;q^4)_n"),
    ("2.6.2", 1, "Ramanujan, LN-II Entry 4.2.11", 1, (2, 4), "(-q;q^2)_n", "(q^4;q^4)_n"),
    ("2.6.3", 1, "Ramanujan, LN-II Entry 4.2.7; S.25", 1, (2, 0), "(-q;q^2)_n", "(q^4;q^4)_n"),
    ("2.6.5", 1, "Ramanujan, LN-II Entry 4.2.12; S.22", 1, (2, 2), "(-q;q)_n", "(q;q^2)_{n+1} (q;q)_n"),
    ("2.6.12", 1, "Ramanujan, LN-I (11.3.5); S.28", 1, (2, 2), "(-q^2;q^2)_n", "(q;q)_{2n+1}"),
    ("2.6.14", 1, "Ramanujan, LN-II Entry 5.3.2; S.29", 1, (2, 0), "(-q;q^2)_n", "(q;q)_{2n}"),
    ("2.7.1", 1, "Rogers 1917; S.31", 1, (4, 4), "", "(q^2;q^2)_n (-q;q)_{2n+1}"),
    ("2.7.2", 1, "Rogers 1894; S.32", 1, (4, 4), "", "(q^2;q^2)_n (-q;q)_{2n}"),
    ("2.7.3", 1, "Rogers 1894; S.33", 1, (4, 0), "", "(q^2;q^2)_n (-q;q)_{2n}"),
    ("2.8.1", 1, "Ramanujan, LN-II Entry 1.7.12; S.34", 1, (2, 4), "(-q;q^2)_n", "(q^2;q^2)_n"),
    ("2.8.4", 1, "Ramanujan, LN-II Entry 1.7.11; S.36", 1, (2, 0), "(-q;q^2)_n", "(q^2;q^2)_n"),
    ("2.8.5", 1, "Ramanujan, LN-II Entry 1.7.6; S.35", 1, (1, 3), "(-q;q^2)_n (-q;q)_n", "(q;q)_{2n+1}"),
    ("2.8.6", 1, "Ramanujan, LN-II Entry 1.7.5", 1, (1, 1), "(-q^2;q^2)_n", "(q;q^2)_{n+1} (q;q)_n"),
    ("2.8.7", 1, "Ramanujan, LN-II Entry 1.7.8; S.37", 1, (1, 1), "(-q;q^2)_n (-q;q)_n", "(q;q)_{2n+1}"),
    ("2.8.8", 1, "Ramanujan, LN-II Entry 1.7.4", 1, (1, 1), "(-1;q^2)_n", "(q;q)_n (q;q^2)_n"),
    ("2.10.1", 1, "Rogers 1917; S.43", 1, (1, 3), "(-q;q)_n", "(q;q^2)_{n+1} (q;q)_n"),
    ("2.10.2", 1, "Rogers 1917; S.45", 1, (1, 1), "(-q;q)_n", "(q;q^2)_{n+1} (q;q)_n"),
    ("2.10.3", 1, "Rogers 1917 (corrected)", 1, (1, 1), "(-1;q)_n", "(q;q^2)_n (q;q)_n"),
    ("2.10.4", 1, "Rogers 1917; S.44", 1, (3, 3), "", "(q;q^2)_{n+1} (q;q)_n"),
    ("2.10.5", 1, "Rogers 1894; S.46", 1, (3, -1), "", "(q;q^2)_n (q;q)_n"),
    ("2.10.6", 1, "Rogers 1917", 1, (3, 1), "", "(q;q^2)_{n+1} (q;q)_n"),
    ("2.10.8", 1, "Rogers 1917", 1, (3, -1), "(-q;q)_n", "(q;q)_{2n}"),
    ("2.10.9", 1, "Rogers 1917; S.63", 1, (3, 3), "(-q;q)_n", "(q;q)_{2n+1}"),
    ("2.12.2", 1, "Ramanujan, LN-II Entry 3.4.4; S.50", 1, (2, 4), "(-q;q^2)_n", "(q;q)_{2n+1}"),
    ("2.14.1", 1, "Rogers 1917; S.59", 1, (2, 4), "", "(q;q^2)_{n+1} (q;q)_n"),
    ("2.14.2", 1, "Rogers 1917; S.60", 1, (2, 2), "", "(q;q^2)_{n+1} (q;q)_n"),
    ("2.14.3", 1, "Rogers 1894; S.61", 1, (2, 0), "", "(q;q^2)_n (q;q)_n"),
    ("2.20.1", 1, "Rogers 1917/1894; S.96", 1, (2, 4), "", "(q;q)_{2n+1}"),
    ("2.20.2", 1, "Rogers 1894; S.79/S.98", 1, (2, 0), "", "(q;q)_{2n}"),
    ("2.20.3", 1, "Rogers 1894; S.99", 1, (2, 2), "", "(q;q)_{2n}"),
    ("2.20.5", 1, "Rogers 1894; S.94", 1, (2, 2), "", "(q;q)_{2n+1}"),
    ("2.24.2", 1, "Ramanujan, LN-II Entry 5.3.8", 1, (2, 0), "(-q^3;q^6)_n", "(q^2;q^2)_{2n}"),
    ("2.24.7", 1, "Ramanujan, LN-II Entry 5.3.9", 1, (2, 0), "(q^3;q^6)_n", "(q;q^2)_n^2 (q^4;q^4)_n"),
    ("2.36.6", 1, "Ramanujan, LN-II Entry 5.3.4", 1, (4, 0), "(q^3;q^6)_n", "(q^2;q^2)_{2n} (q;q^2)_n"),
    # the survey's section 3: series equal to a SUM of two theta quotients (Rogers 1917) -- not single products
    ("3.21.1", 1, "Rogers 1917; S.81 [sum of two products]", 1, (1, 1), "(-q;q)_n", "(q;q)_{2n}"),
    ("3.21.2", 1, "Rogers 1917; S.80 [sum of two products]", 1, (1, 1), "(-q;q)_n", "(q;q)_{2n+1}"),
    ("3.21.3", 1, "Rogers 1917; S.82 [sum of two products]", 1, (1, 3), "(-q;q)_n", "(q;q)_{2n+1}"),
    # tier 2: specialisations of Euler's identity [E] listed in the survey
    ("2.2.1", 2, "[E]; S.3", -1, (2, 0), "", "(q^2;q^2)_n"),
    ("2.3.1", 2, "[E]; S.2", 1, (1, 1), "", "(q;q)_n"),
    ("2.4.1", 2, "[E]; S.7", 1, (2, 2), "", "(q^2;q^2)_n"),
    # tier 3: specialisations of Lebesgue's [L] and Heine's [H] identities listed in the survey
    ("2.4.3", 3, "[L]; S.8", 1, (1, 1), "(-q;q)_n", "(q;q)_n"),
    ("2.4.2", 3, "[H]; S.4-", 1, (2, 0), "(q;q^2)_n", "(q^4;q^4)_n"),
    ("2.4.4", 3, "[H]; S.51", 1, (2, 2), "(-q;q^2)_n", "(q;q)_{2n+1}"),
    ("2.4.6", 3, "[L]", 1, (1, 1), "(-q;q)_{n+1}", "(q;q)_n"),
    ("2.4.8", 3, "[H]; S.47", 1, (2, 0), "(-1;q^2)_n", "(q;q)_{2n}"),
    ("2.2.3", 3, "[H]", 1, (2, -2), "(-q;q^2)_n", "(q;q)_{2n}"),
    ("2.8.2", 3, "[L] (Goellnitz 1967)", 1, (2, 2), "(-q;q^2)_n", "(q^2;q^2)_n"),
    # control only (never used as a parent in the test): the parent of Andrews' 2012 function, attributed to Jackson 1928
    ("2.8.10", 9, "Jackson 1928; S.39 [post-1920 control]", 1, (4, 0), "", "(q;q)_{2n}"),
]

# ------------------------------------------------------------------------------------------------ targets: the letter's 17
TARGETS = [
    ("f (3rd)", 1, (2, 0), "", "(-q;q)_n^2"),
    ("phi (3rd)", 1, (2, 0), "", "(-q^2;q^2)_n"),
    ("psi (3rd)", 1, (2, 0), "", "(q;q^2)_n"),
    ("chi (3rd)", 1, (2, 0), "(-q;q)_n", "(-q^3;q^3)_n"),
    ("f0 (5th)", 1, (2, 0), "", "(-q;q)_n"),
    ("phi0 (5th)", 1, (2, 0), "(-q;q^2)_n", ""),
    ("psi0 (5th)", 1, (1, 3), "(-q;q)_n", ""),
    ("chi0 (5th)", 1, (0, 2), "(q;q)_n", "(q;q)_{2n}"),
    ("F0 (5th)", 1, (4, 0), "", "(q;q^2)_n"),
    ("f1 (5th)", 1, (2, 2), "", "(-q;q)_n"),
    ("phi1 (5th)", 1, (2, 4), "(-q;q^2)_n", ""),
    ("psi1 (5th)", 1, (1, 1), "(-q;q)_n", ""),
    ("chi1 (5th)", 1, (0, 2), "(q;q)_n", "(q;q)_{2n+1}"),
    ("F1 (5th)", 1, (4, 4), "", "(q;q^2)_{n+1}"),
    ("F0 (7th)", 1, (2, 0), "(q;q)_n", "(q;q)_{2n}"),
    ("F1 (7th)", 1, (2, 4), "(q;q)_n", "(q;q)_{2n+1}"),
    ("F2 (7th)", 1, (2, 2), "(q;q)_n", "(q;q)_{2n+1}"),
]
# where each further labelled function is documented (used only to annotate candidates that are not among the 17)
CORPUS = {"lost notebook": ("phi (6th)", "psi (6th)", "rho (6th)", "sigma (6th)", "phi (10th)", "psi (10th)", "X (10th)", "chi (10th)",
                            "mu (2nd)", "A (2nd)"),
          "Watson 1936": ("omega (3rd)", "nu (3rd)"),
          "after Ramanujan": ("S0 (8th)", "S1 (8th)", "T0 (8th)", "T1 (8th)", "U0 (8th)", "U1 (8th)", "(1+V0)/2 (8th)", "V1 (8th)", "B (2nd)",
                              "Andrews 2012 (1.14)", "companion q^(2n^2+2n)/(-q;q)_{2n+1}")}


def build_names():
    names = {}

    def add(F, label, variants):
        for (sgn, st), lab in variants:
            G = [0] * (len(F) * st)
            for i, cf in enumerate(F):
                G[i * st] = cf * (sgn ** i)
            for k in P.strip_keys(G):
                names.setdefault(k, label + lab)
    V2 = (((1, 1), "(q)"), ((-1, 1), "(-q)"))
    V4 = V2 + (((1, 2), "(q^2)"), ((-1, 2), "(-q^2)"))
    for nm, sg, (a, b), num, den in TARGETS:                       # the letter's definitions take precedence
        add(gseries(sg, a, b, parse(num, 1) + parse(den, -1), 160), nm, V2)
    for nm in R.LIB:
        add(R.lib_series(nm, 160), nm, V4)
    add(gseries(1, 4, 0, parse("(-q;q)_{2n}", -1), 160), "Andrews 2012 (1.14)", V4)
    add(gseries(1, 4, 4, parse("(-q;q)_{2n+1}", -1), 160), "companion q^(2n^2+2n)/(-q;q)_{2n+1}", V4)
    return names


def label_of(names, F):
    for k in P.strip_keys(F):
        if k in names:
            return names[k]
    return ""


def build_tables():
    tab = {}

    def add(fam, par, co, shifts):
        for sh in shifts:
            p, g = P.prim(([0] * sh + co)[1:K + 1])
            if p is not None:
                tab.setdefault(hash(p), (fam, par, sh))
    for A in range(1, 17):
        for B in range(-A, A + 1):
            if (A - B) & 1:
                continue
            for C in range(1, 7):
                for D in range(0, C):
                    for sig in (1, -1):
                        for eps in (0, 1):
                            co = P.appell(A, B, C, D, sig, eps, K + 2)
                            if co is not None:
                                add("L", (A, B, C, D, sig, eps), co, (0, 1, 2))
    for A in range(1, 17):
        for B in range(-A + 1, A):
            if (A - B) & 1:
                continue
            for C in range(1, A):
                for D in range(-C, C + 1):
                    if (C - D) & 1:
                        continue
                    for eps in (0, 1):
                        for dl in (0, 1):
                            for kap in (1, -1):
                                co = P.hecke(A, B, C, D, eps, dl, kap, K + 2)
                                if co is not None:
                                    add("H", (A, B, C, D, eps, dl, kap), co, (0, 1, 2))
    for a in range(1, 7):
        for c in range(1, a + 1):
            for b in range(1, 10):
                if b * b <= a * c:
                    continue
                for u in range(0, a + b + c + 1):
                    for v in range(0, a + b + c - u + 1):
                        for s1 in (1, -1):
                            for s2 in (1, -1):
                                if a == c and (u, s1) < (v, s2):
                                    continue
                                co = P.fabc(a, b, c, u, v, s1, s2, K + 2)
                                if co is not None:
                                    add("F", (a, b, c, u, v, s1, s2), co, (0, 1))
    return tab


def stage4(tab, U600):
    """does U times a weight-1/2 eta quotient equal a table entry, exactly to q^600?"""
    SH, SH2 = 192, 704
    pu = P.pack(U600[:K + 1], SH)
    for m in P.MULTS:
        V = P.unpack(pu * P.pack(P.eta_quot(m[0], m[1], m[2], K), SH), K + 1, SH)
        p, g = P.prim(V[1:])
        h = tab.get(hash(p)) if p is not None else None
        if not h:
            continue
        V = P.unpack(P.pack(U600, SH2) * P.pack(P.eta_quot(m[0], m[1], m[2], NV), SH2), NV + 1, SH2)
        C = ([0] * h[2] + P.cand_series(h, NV))[:NV + 1]
        if P.prim(V[1:])[0] == P.prim(C[1:])[0]:
            return h[0]
    return ""


def run(parents, names, tab, title, verbose=True, shift=False):
    neigh = {}
    work = [(lab, expr, 1) for lab, tier, attr, expr in parents]
    if shift:                                   # exploratory: also the half-shifted series and its sign-flip neighbours
        work += [(lab + "[half-shift]", half_shift(*expr), 0) for lab, tier, attr, expr in parents]
    for lab, (sg, a, b, syms), kmin in work:
        types = sorted(set((c, d, off) for s, c, d, off, e in syms))
        for k in range(kmin, len(types) + 1):
            for sub in combinations(types, k):
                new = tuple((-s if (c, d, off) in sub else s, c, d, off, e) for s, c, d, off, e in syms)
                try:
                    F = gseries(sg, a, b, new, K + 4)
                except ZeroDivisionError:
                    continue
                if not any(F[1:]):
                    continue
                key = tuple(F)
                neigh.setdefault(key, {"expr": (sg, a, b, new), "parents": []})["parents"].append(lab)
    cls = {}
    cands = []
    for key, nb in neigh.items():
        sg, a, b, new = nb["expr"]
        c = R.stage1(gseries(sg, a, b, new, R.N))[0]
        nb["cls"] = c
        cls[c] = cls.get(c, 0) + 1
        if c == "M":
            cands.append(nb)
    hit = {}
    for nb in cands:
        sg, a, b, new = nb["expr"]
        U = gseries(sg, a, b, new, NV)
        nb["label"] = label_of(names, U)
        nb["rep"] = stage4(tab, U)
        base = nb["label"].rsplit("(", 1)[0]
        if base in TNAMES:
            hit.setdefault(base, nb)
    print("\n== %s ==" % title)
    print("  parents: %d;  distinct sign-flip neighbours: %d;  their stage-1 classes: %s" % (len(parents), len(neigh), cls))
    print("  candidates (neighbours in class M): %d;  with an exact stage-4 representation: %d;  labelled: %d"
          % (len(cands), sum(1 for nb in cands if nb["rep"]), sum(1 for nb in cands if nb["label"])))
    print("  targets generated: %d of 17  ->  %s" % (len(hit), ", ".join(sorted(hit)) or "none"))
    print("  targets not generated: %s" % ", ".join(t for t in TNAMES if t not in hit))
    ok = len(hit) >= 12 and len(cands) <= 25
    print("  PRE-REGISTERED PASS MARK (>= 12 of 17 with <= 25 candidates): %s" % ("PASS" if ok else "FAIL"))
    if verbose:
        def where(lbl):
            base = lbl.rsplit("(", 1)[0]
            if base in TNAMES:
                return "letter"
            for kx, v in CORPUS.items():
                if base in v:
                    return kx
            return "unlabelled"
        for nb in sorted(cands, key=lambda nb: (where(nb["label"]) != "letter", where(nb["label"]), nb["label"], nb["expr"])):
            print("    %-58s <- %-22s [%-15s] %-38s stage-4: %s" % (show(*nb["expr"]), ",".join(sorted(set(nb["parents"])))[:22],
                                                                 where(nb["label"]), nb["label"] or "-", nb["rep"] or "none"))
    return len(hit), len(cands), cands


TNAMES = [t[0] for t in TARGETS]


def main():
    names = build_names()
    tab = build_tables()
    print("== H3' with historically attributed parents (survey: Mc Laughlin-Sills-Zimmer, arXiv:1901.00946) ==")
    print("  tables built (%.0fs)" % (time.time() - T0))
    # ---- sanity: each target series against the main file's library where both exist
    okdef = all(label_of(names, gseries(sg, a, b, parse(num, 1) + parse(den, -1), 160)).startswith(nm) for nm, sg, (a, b), num, den in TARGETS)
    print("  the 17 target series are mutually distinct under the matching rule: %s" % okdef)
    # ---- validate parents
    good, bad = [], []
    for lab, tier, attr, sg, (a, b), num, den in RAW:
        syms = tuple(parse(num, 1) + parse(den, -1))
        F = gseries(sg, a, b, syms, R.N)
        c, info = R.stage1(F)
        (good if c == "P" else bad).append((lab, tier, attr, (sg, a, b, syms)))
        if c != "P":
            print("  not a single periodic product (class %s), so not used as a parent: %s  %s   [%s]" % (c, lab, show(sg, a, b, syms), attr))
    print("  transcribed identities: %d;  validated as periodic products: %d (tier 1: %d, tier 2: %d, tier 3: %d, control: %d)"
          % (len(RAW), len(good), sum(1 for g in good if g[1] == 1), sum(1 for g in good if g[1] == 2),
             sum(1 for g in good if g[1] == 3), sum(1 for g in good if g[1] == 9)))

    def with_images(ps):
        out = list(ps); seen = set(tuple(gseries(*p[3], K + 4)) for p in ps)
        for lab, tier, attr, expr in ps:
            im = minus_q(*expr)
            if im is None:
                continue
            key = tuple(gseries(*im, K + 4))
            if key in seen:
                continue
            if R.stage1(gseries(*im, R.N))[0] != "P":
                continue
            seen.add(key)
            out.append((lab + "(-q)", tier, attr, im))
        return out

    t1 = [g for g in good if g[1] == 1]
    t2 = [g for g in good if g[1] in (1, 2)]
    t3 = [g for g in good if g[1] in (1, 2, 3)]
    res = {}
    res["T1"] = run(with_images(t1), names, tab, "MAIN TEST: tier 1 (explicit attribution to Euler, Rogers 1894/1917, Ramanujan), with q -> -q images")
    res["T1 as written"] = run(t1, names, tab, "variant: tier 1, identities exactly as written (no q -> -q images)", verbose=False)
    res["T2"] = run(with_images(t2), names, tab, "variant: tiers 1+2 (adds the survey's specialisations of Euler's identity)", verbose=False)
    res["T3"] = run(with_images(t3), names, tab, "variant: tiers 1+2+3 (adds specialisations of Lebesgue's and Heine's identities)", verbose=True)
    sec3 = [b for b in bad if b[0].startswith("3.")]
    res["T1+sec3"] = run(with_images(t1) + sec3, names, tab, "variant: tier 1 plus Rogers' 1917 'sum of two products' series as parents", verbose=False)
    ctrl = [g for g in good if g[1] == 9]
    run(ctrl, names, tab, "control (NOT part of the test): Jackson's 1928 identity, the parent of Andrews' 2012 function")
    print("\n  summary of the pre-registered test and its variants (targets of 17 / candidates):  "
          + ";  ".join("%s: %d / %d" % (k, v[0], v[1]) for k, v in res.items()))
    # ---------------------------------------------------------------- EXPLORATORY, NOT PRE-REGISTERED
    print("\n##### EXPLORATORY (formulated after the test above; not part of it): add the half-shift of Gordon and McIntosh (2000) #####")
    gg = (1, 2, 0, tuple(parse("(-q;q^2)_n", 1) + parse("(q^2;q^2)_n", -1)))               # Goellnitz-Gordon series (LN-II 1.7.11)
    hs = half_shift(*gg)
    print("  half-shift of the Goellnitz-Gordon series:  %s   -> label: %s" % (show(*hs), label_of(names, gseries(*hs, 160))))
    t1p = (1, 2, 2, tuple(parse("(-q^2;q^2)_n", 1) + parse("(-q;q^2)_{n+1}", -1)))        # T1(q) of Gordon-McIntosh
    hs2 = half_shift(*t1p)
    print("  half-shift of T1(q) itself:                 %s   -> label: %s" % (show(*hs2), label_of(names, gseries(*hs2, 160))))
    print("  so  Goellnitz-Gordon --half-shift--> T1(-x) --(x -> -x)--> T1(x) --half-shift--> S0 :  on this family the sign flip of the"
          "\n  denominator symbol is a composition of the half-shift with a change of sign of the variable.")
    ex1 = run(with_images(t1), names, tab, "exploratory: tier 1, sign flips AND half-shift (with its sign flips)", verbose=False, shift=True)
    ex2 = run(with_images(t2), names, tab, "exploratory: tiers 1+2, sign flips AND half-shift (with its sign flips)", verbose=False, shift=True)
    print("\n  exploratory summary (targets of 17 / candidates):  tier 1: %d / %d;  tiers 1+2: %d / %d" % (ex1[0], ex1[1], ex2[0], ex2[1]))
    print("  total %.0fs" % (time.time() - T0))


if __name__ == "__main__":
    main()
