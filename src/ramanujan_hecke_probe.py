#!/usr/bin/env python3
"""
ramanujan_hecke_probe.py  --  add-on to ramanujan_hypotheses.py (pure standard library, exact integer arithmetic)

A threshold-free fourth stage for hypothesis H3.  For every Eulerian series U(q) of an extended grammar

    U(q) = sum_{n>=0} (+-1)^n q^((alpha n^2 + beta n)/2) * prod_i S_i(n)^(e_i),      sum |e_i| <= 3,
    S_i in { (q;q)_n, (-q;q)_n, (q;q^2)_n, (-q;q^2)_n, (q^2;q^2)_n, (-q^2;q^2)_n, (q;q^2)_{n+1}, (-q;q^2)_{n+1} },

and every weight-1/2 eta quotient P = (q;q)^a (q^2;q^2)^b (q^4;q^4)^c  (a+b+c = 1, |a|,|b|,|c| <= 2), look up U*P
(modulo an additive constant, a scalar and a shift q^s, s <= 2) in three tables of indefinite-theta-type objects:

  L  Appell-Lerch : 2 sum_{n in Z} (-1)^(eps n) q^((A n^2 + B n)/2) / (1 - sig q^(C n + D))
  H  Hecke type   : sum_{n>=0} sum_{|j|<=n} (-1)^(eps n + dl j) q^((A n^2 + B n - C j^2 - D j)/2) (1 - kap q^((A-B)(2n+1)/2))
  F  f_{a,b,c}    : (sum_{r,s>=0} - sum_{r,s<0}) s1^r s2^s q^(a r(r-1)/2 + b r s + c s(s-1)/2 + u r + v s),  b^2 > a c

A hit is accepted only if the identity then holds exactly to q^600.  Nothing is tuned: there is no threshold.
(The three table families, their parameter ranges and the 18 multipliers are design choices taken from the modern
literature -- Watson's Appell-Lerch forms, Andrews' Hecke-type sums, the f_{a,b,c} of Hickerson-Mortenson -- so this
stage is a discovery tool, not a model of anything Ramanujan did.)

After the lookup the script also runs two tests of the generator H3' ("flip the signs inside the Pochhammer symbols of a
sum-product identity, keep the neighbours whose coefficients stay small"): once on the two-factor grammars A/B of the
main run, once out of sample on the rest of grammar X.

Usage:  python3 ramanujan_hecke_probe.py      (needs ramanujan_hypotheses.py in the same directory; about 90 s)
The 32-function library of the main file, the three seventh-order functions and Andrews' 2012 series are used
ONLY to label the hits afterwards (definitions typed from memory: see the report, [CITATION NEEDED]).
"""
import sys, time
from math import gcd
import ramanujan_hypotheses as R

K = 56
NV = 600
T0 = time.time()

EXPOS = {"n(n+1)/2": (1, 1), "n(n+3)/2": (1, 3), "n^2": (2, 0), "n^2+n": (2, 2), "n^2+2n": (2, 4),
         "(3n^2-n)/2": (3, -1), "(3n^2+n)/2": (3, 1), "3n(n+1)/2": (3, 3),
         "2n^2-n": (4, -2), "2n^2": (4, 0), "2n^2+n": (4, 2), "2n^2+2n": (4, 4),
         "3n^2": (6, 0), "3n^2+n": (6, 2), "3n^2+3n": (6, 6)}
SYM = [("(q;q)_n", 1, 1, 1, 0), ("(-q;q)_n", -1, 1, 1, 0), ("(q;q^2)_n", 1, 1, 2, 0), ("(-q;q^2)_n", -1, 1, 2, 0),
       ("(q^2;q^2)_n", 1, 2, 2, 0), ("(-q^2;q^2)_n", -1, 2, 2, 0), ("(q;q^2)_{n+1}", 1, 1, 2, 1), ("(-q;q^2)_{n+1}", -1, 1, 2, 1)]
OLD_EXPOS = {"n^2", "n^2+n", "n(n+1)/2", "2n^2", "n^2+2n", "n(n+3)/2", "2n^2+2n", "2n^2+n"}


def vectors(dim, norm):
    """all integer vectors of the given dimension with l1 norm <= norm, in order of increasing norm"""
    out = [[]]
    for _ in range(dim):
        out = [v + [e] for v in out for e in range(-norm, norm + 1) if sum(abs(x) for x in v) + abs(e) <= norm]
    return sorted((tuple(v) for v in out), key=lambda v: (sum(abs(x) for x in v), v))


def series(al, be, ev, sg, N):
    tot = [0] * (N + 1)
    term = [0] * (N + 1); term[0] = 1

    def apply(s, k, e):
        if k > N:
            return
        for _ in range(abs(e)):
            if e > 0:
                for i in range(N, k - 1, -1):
                    term[i] -= s * term[i - k]
            else:
                for i in range(k, N + 1):
                    term[i] += s * term[i - k]

    for i, e in enumerate(ev):
        if e and SYM[i][4]:
            apply(SYM[i][1], SYM[i][2], e)
    n = 0
    while True:
        ex = (al * n * n + be * n) // 2
        if ex > N:
            break
        sn = -1 if (sg < 0 and n & 1) else 1
        for i in range(N + 1 - ex):
            t = term[i]
            if t:
                tot[i + ex] += sn * t
        for i, e in enumerate(ev):
            if e:
                _, s, c, d, off = SYM[i]
                apply(s, c + d * (n + off), e)
        n += 1
    return tot


def describe(ename, ev, sg):
    num = "".join(SYM[i][0] * e for i, e in enumerate(ev) if e > 0)
    den = "".join(SYM[i][0] * (-e) for i, e in enumerate(ev) if e < 0)
    return "sum %sq^(%s) %s%s" % ("(-1)^n " if sg < 0 else "", ename, num or "1", (" / " + den) if den else "")


def eta_quot(a, b, c, N):
    s = [0] * (N + 1); s[0] = 1
    for d, e in ((1, a), (2, b), (4, c)):
        for _ in range(abs(e)):
            for m in range(d, N + 1, d):
                if e > 0:
                    for i in range(N, m - 1, -1):
                        s[i] -= s[i - m]
                else:
                    for i in range(m, N + 1):
                        s[i] += s[i - m]
    return s


MULTS = [(a, b, 1 - a - b) for a in range(-2, 3) for b in range(-2, 3) if abs(1 - a - b) <= 2]


def pack(v, sh):
    x = 0
    for i in range(len(v) - 1, -1, -1):
        x = (x << sh) + v[i]
    return x


def unpack(x, n, sh):
    mask = (1 << sh) - 1; half = 1 << (sh - 1); full = 1 << sh
    out = []
    for _ in range(n):
        r = x & mask
        if r >= half:
            r -= full
        out.append(r)
        x = (x - r) >> sh
    return out


def prim(v):
    g = 0
    for x in v:
        if x:
            g = gcd(g, abs(x))
    if g == 0:
        return None, 0
    sgn = 1
    for x in v:
        if x:
            sgn = 1 if x > 0 else -1
            break
    g *= sgn
    return tuple(x // g for x in v), g


def hecke(A, B, C, D, eps, dl, kap, N):
    co = [0] * (N + 1)
    n = 0
    while True:
        base = A * n * n + B * n
        lo = None
        for j in range(-n, n + 1):
            e2 = base - C * j * j - D * j
            if e2 < 0:
                return None
            if lo is None or e2 < lo:
                lo = e2
            e = e2 >> 1
            if e <= N:
                s = -1 if ((eps * n + dl * j) & 1) else 1
                co[e] += s
                eb = e + (A - B) * (2 * n + 1) // 2
                if eb <= N:
                    co[eb] -= kap * s
        if lo > 2 * N and n > 0:
            return co
        n += 1


def appell(A, B, C, D, sig, eps, N):
    co = [0] * (N + 1)
    nmax = int((2 * N / A) ** 0.5) + abs(B) + 3
    for n in range(-nmax, nmax + 1):
        e = (A * n * n + B * n) >> 1
        s = -1 if (eps * n) & 1 else 1
        k = C * n + D
        if k > 0:
            if e < 0:
                return None
            x, t = e, 1
            while x <= N:
                co[x] += 2 * s * t; x += k; t *= sig
        elif k < 0:
            x, t = e - k, -sig
            if x < 0:
                return None
            while x <= N:
                co[x] += 2 * s * t; x -= k; t *= sig
        else:
            if sig == 1 or e < 0:
                return None
            if e <= N:
                co[e] += s
    return co


def fabc(a, b, c, u, v, s1, s2, N):
    co = [0] * (N + 1)
    r = 0
    while True:
        er = a * r * (r - 1) // 2 + u * r
        if er > N:
            break
        s = 0
        while True:
            e = er + b * r * s + c * s * (s - 1) // 2 + v * s
            if e > N:
                break
            co[e] += (s1 if r & 1 else 1) * (s2 if s & 1 else 1)
            s += 1
        r += 1
        if r > 4 * N + 8:
            return None
    r = 1
    while True:
        er = a * r * (r + 1) // 2 - u * r
        s = 1
        e = er + b * r + c - v
        if e < 0:
            return None
        if e > N:
            break
        while True:
            e = er + b * r * s + c * s * (s + 1) // 2 - v * s
            if e > N:
                break
            co[e] -= (s1 if r & 1 else 1) * (s2 if s & 1 else 1)
            s += 1
        r += 1
    return co


def cand_series(h, N):
    fam, par = h[0], h[1]
    if fam == "L":
        return appell(*par, N)
    if fam == "H":
        return hecke(*par, N)
    return fabc(*par, N)


def cand_text(h):
    fam, par, sh = h
    pre = "" if sh == 0 else "q^%d * " % sh
    if fam == "L":
        A, B, C, D, sig, eps = par
        return pre + "2 sum_{n in Z} %sq^((%d n^2 %+d n)/2) / (1 %s q^(%dn%+d))" % ("(-1)^n " if eps else "", A, B, "-" if sig > 0 else "+", C, D)
    if fam == "H":
        A, B, C, D, eps, dl, kap = par
        sg = {(0, 0): "", (1, 0): "(-1)^n ", (0, 1): "(-1)^j ", (1, 1): "(-1)^(n+j) "}[(eps, dl)]
        return pre + "sum_{n>=0} sum_{|j|<=n} %sq^((%d n^2 %+d n - %d j^2 %+d j)/2) (1 %s q^(%d(2n+1)))" % (
            sg, A, B, C, -D, "-" if kap > 0 else "+", (A - B) // 2)
    a, b, c, u, v, s1, s2 = par
    return pre + "f_{%d,%d,%d}: (sum_{r,s>=0} - sum_{r,s<0}) (%+d)^r (%+d)^s q^(%d r(r-1)/2 + %d rs + %d s(s-1)/2 + %d r + %d s)" % (a, b, c, s1, s2, a, b, c, u, v)


def strip_keys(v, L=36):
    """keys for 'equal up to an additive constant, a scalar and a power of q': drop the first 0, 1 or 2 coefficients"""
    out = []
    for i in (0, 1, 2):
        w = list(v[i:])
        while w and w[0] == 0:
            w.pop(0)
        if len(w) >= L:
            out.append(prim(w[:L])[0])
    return out


def label_of(names, v):
    for k in strip_keys(v):
        if k in names:
            return names[k]
    return ""


def main():
    out = open("ramanujan_hecke_probe_log.txt", "w")

    def say(s=""):
        print(s); out.write(s + "\n"); out.flush()

    say("== add-on probe: threshold-free Hecke-type / Appell-Lerch lookup on an extended Eulerian grammar ==")
    # ---------------------------------------------------------------- name dictionary (used for labelling only)
    names = {}
    def add_name(F, label):
        for tr, lab in (((1, 1), "(q)"), ((-1, 1), "(-q)"), ((1, 2), "(q^2)"), ((-1, 2), "(-q^2)")):
            sgn, st = tr
            G = [0] * (len(F) * st)
            for i, cf in enumerate(F):
                G[i * st] = cf * (sgn ** i)
            for k in strip_keys(G):
                names.setdefault(k, label + lab)
    for nm in R.LIB:
        add_name(R.lib_series(nm, 160), nm)
    ev = lambda **kw: tuple(kw.get(s, 0) for s in ("qq", "mqq", "qq2", "mqq2", "q2q2", "mq2q2", "qq2p", "mqq2p"))
    extra = [("F0 (7th)", "n^2", ev(qq=1, qq2=-1, q2q2=-1), 1), ("F1/q (7th)", "n^2+2n", ev(qq=1, qq2p=-1, q2q2=-1), 1),
             ("F2 (7th)", "n^2+n", ev(qq=1, qq2p=-1, q2q2=-1), 1), ("Andrews 2012 (1.14)", "2n^2", ev(mqq2=-1, mq2q2=-1), 1),
             ("companion q^(2n^2+2n)/(-q;q)_{2n+1}", "2n^2+2n", ev(mqq2p=-1, mq2q2=-1), 1)]
    for label, en, e, sg in extra:
        add_name(series(EXPOS[en][0], EXPOS[en][1], e, sg, 160), label)

    # ---------------------------------------------------------------- grammar X
    vecs = vectors(8, 3)
    distinct = {}
    n_expr = 0
    for size_cut in (0, 1, 2, 3):
        for en, (al, be) in EXPOS.items():
            for e in vecs:
                if sum(abs(x) for x in e) != size_cut:
                    continue
                for sg in (1, -1):
                    n_expr += 1
                    U = series(al, be, e, sg, K)
                    key = tuple(U)
                    if key not in distinct:
                        distinct[key] = (en, e, sg)
    say("  grammar X: %d expressions -> %d distinct series   (%.0fs)" % (n_expr, len(distinct), time.time() - T0))
    items = [(d, list(k)) for k, d in distinct.items()]
    old = sum(1 for d, _ in items if d[0] in OLD_EXPOS and sum(abs(x) for x in d[1]) <= 2 and not d[1][6] and not d[1][7] and d[2] == 1)
    say("  (of these, %d already belong to the two-factor grammars A and B of the main run)" % old)

    # ---------------------------------------------------------------- candidate tables
    tab = {}
    cnt = {"L": 0, "H": 0, "F": 0}
    def add(fam, par, co, shifts):
        cnt[fam] += 1
        for sh in shifts:
            p, g = prim(([0] * sh + co)[1:K + 1])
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
                            co = appell(A, B, C, D, sig, eps, K + 2)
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
                                co = hecke(A, B, C, D, eps, dl, kap, K + 2)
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
                                co = fabc(a, b, c, u, v, s1, s2, K + 2)
                                if co is not None:
                                    add("F", (a, b, c, u, v, s1, s2), co, (0, 1))
    say("  candidate tables: Appell-Lerch %d, Hecke type %d, f_{a,b,c} %d  (keys %d)   (%.0fs)" % (cnt["L"], cnt["H"], cnt["F"], len(tab), time.time() - T0))

    # ---------------------------------------------------------------- lookup
    SH = 192
    PP = {m: pack(eta_quot(m[0], m[1], m[2], K), SH) for m in MULTS}
    hits = {}
    for idx, (d, U) in enumerate(items):
        pu = pack(U, SH)
        for m in MULTS:
            V = unpack(pu * PP[m], K + 1, SH)
            p, g = prim(V[1:])
            if p is None:
                continue
            h = tab.get(hash(p))
            if h:
                hits.setdefault(idx, []).append((m, h))
    say("  lookups: %d series x %d multipliers;  series with at least one hit on %d coefficients: %d   (%.0fs)"
        % (len(items), len(MULTS), K, len(hits), time.time() - T0))

    # ---------------------------------------------------------------- verification (every hit) + labelling
    from fractions import Fraction
    SH2 = 704
    Pbig = {}
    order = {"L": 0, "H": 1, "F": 2}
    res = []
    n_fail = 0
    for idx in sorted(hits):
        d, _ = items[idx]
        en, e, sg = d
        al, be = EXPOS[en]
        U = series(al, be, e, sg, NV)
        pU = pack(U, SH2)
        good = []
        for m, h in sorted(hits[idx], key=lambda t: (order[t[1][0]], t[1][1][0], sum(abs(x) for x in t[0]), t[1][2])):
            if m not in Pbig:
                Pbig[m] = pack(eta_quot(m[0], m[1], m[2], NV), SH2)
            V = unpack(pU * Pbig[m], NV + 1, SH2)
            C = cand_series(h, NV)
            C = ([0] * h[2] + C)[:NV + 1]
            pv, gv = prim(V[1:]); pc, gc = prim(C[1:])
            if pv == pc:
                ratio = Fraction(gv, gc)
                good.append((m, h, ratio, V[0] - ratio * C[0]))
            else:
                n_fail += 1
        if good:
            res.append({"d": d, "label": label_of(names, U), "cls": R.stage1(series(al, be, e, sg, R.N))[0], "good": good})
    n_id = sum(len(r["good"]) for r in res)
    say("  verified exactly to q^%d: %d identities for %d series (identities rejected at higher order: %d)   (%.0fs)"
        % (NV, n_id, len(res), n_fail, time.time() - T0))

    size = lambda r: sum(abs(x) for x in r["d"][1])
    prod_ = [r for r in res if r["cls"] == "P"]
    named = [r for r in res if r["cls"] != "P" and r["label"]]
    other = [r for r in res if r["cls"] != "P" and not r["label"]]
    part = [r for r in other if size(r) == 0]
    other = [r for r in other if size(r) > 0]
    # second layer: the same right-hand side as a labelled function  =>  U is an eta-quotient multiple of it (plus constant/P)
    rhs_of = {}
    for r in named:
        for m, h, ratio, c0 in r["good"]:
            rhs_of.setdefault((h[0], h[1]), (r["label"], m))
    reducible, residual = [], []
    for r in other:
        link = next(((rhs_of[(h[0], h[1])], m) for m, h, ratio, c0 in r["good"] if (h[0], h[1]) in rhs_of), None)
        (reducible if link else residual).append((r, link))
    say("  by type of U:  periodic product (class P): %d;  labelled mock theta function (up to constant, scalar, power of q, q -> -q, q^2): %d;"
        % (len(prod_), len(named)))
    say("                 partial theta (no Pochhammer factor): %d;  same right-hand side as a labelled function (eta-quotient multiple of it): %d;  residual: %d"
        % (len(part), len(reducible), len(residual)))

    present = {}
    for d, U in items:
        lb = label_of(names, U)
        if lb:
            present.setdefault(lb, d)
    base = lambda s: s.rsplit("(", 1)[0]
    pres_base = sorted(set(base(s) for s in present))
    found_base = sorted(set(base(r["label"]) for r in named))
    say("  positive control (labels applied after the search): labelled functions expressible in grammar X: %d;  re-found with an explicit representation: %d"
        % (len(pres_base), len(found_base)))
    say("     re-found: " + ", ".join(found_base))
    say("     not found by these three tables: " + (", ".join(s for s in pres_base if s not in found_base) or "none"))

    def inold(r):
        d = r["d"]
        return d[0] in OLD_EXPOS and size(r) <= 2 and not d[1][6] and not d[1][7] and d[2] == 1

    def line(r, k=0):
        m, h, ratio, c0 = r["good"][k]
        P = " ".join("(q%s)^%d" % ("" if dd == 1 else "^%d" % dd, ee) for dd, ee in zip((1, 2, 4), m) if ee)
        rhs = ("%s + " % c0 if c0 else "") + ("" if ratio == 1 else "(%s) * " % ratio) + cand_text(h)
        return "%-62s x %-22s = %s" % (describe(*r["d"]), P, rhs)

    ab = [r for r in named if inold(r)]
    cl = {}
    for r in ab:
        cl[r["cls"]] = cl.get(r["cls"], 0) + 1
    say("  stage-1 check without selection: labelled series that lie inside the two-factor grammars A/B of the main run: %d;  their class under the frozen"
        "\n     stage-1 thresholds: %s   (distinct functions: %s)" % (len(ab), cl, ", ".join(sorted(set(base(r["label"]) for r in ab)))))
    say("\n  labelled functions re-found (simplest representation each):")
    for r in sorted(named, key=lambda r: r["label"]):
        say("    [%-36s class %s%s] %s" % (r["label"], r["cls"], ", in A/B" if inold(r) else "", line(r)))
    say("\n  partial theta functions times a theta quotient: %d" % len(part))
    for r in part:
        say("    " + line(r))
    say("\n  eta-quotient multiples of labelled functions (same right-hand side, different multiplier): %d" % len(reducible))
    for r, (lk, m) in sorted(reducible, key=lambda t: t[1][0][0]):
        k = next(i for i, g in enumerate(r["good"]) if (g[1][0], g[1][1]) in rhs_of)
        say("    [same RHS as %-28s x (q)^%d (q^2)^%d (q^4)^%d] %s" % (lk[0], lk[1][0], lk[1][1], lk[1][2], line(r, k)))
    # group the residual series by shared right-hand sides (mirror images and eta multiples of one another fall together)
    parent = list(range(len(residual)))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    seen = {}
    for i, (r, _) in enumerate(residual):
        for m, h, ratio, c0 in r["good"]:
            k = (h[0], h[1])
            if k in seen:
                parent[find(i)] = find(seen[k])
            else:
                seen[k] = i
    groups = {}
    for i in range(len(residual)):
        groups.setdefault(find(i), []).append(i)
    def telescopes(r):
        # Hecke sums with inner sum  sum_{|j|<=n} (-1)^j q^(-j(j-1)/2)  collapse to one term: the right-hand side is a false/partial theta series
        return all(h[0] == "H" and h[1][2] == 1 and h[1][3] == -1 and h[1][5] == 1 for m, h, ratio, c0 in r["good"])
    ft = [i for i, (r, _) in enumerate(residual) if telescopes(r)]
    say("\n  RESIDUAL: %d series (%d groups by shared right-hand side).  Exact to q^%d; not products; not reducible, by the two label tests above,"
        "\n  to any labelled function.  %d of them are of false-theta type (the inner j-sum telescopes), %d are genuinely of indefinite / Appell-Lerch type."
        "\n  Novelty relative to the literature is NOT established." % (len(residual), len(groups), NV, len(ft), len(residual) - len(ft)))
    gi = 0
    for g in sorted(groups.values(), key=lambda g: (g[0] in ft, order[residual[g[0]][0]["good"][0][1][0]], residual[g[0]][0]["d"][0])):
        for i in g:
            gi += 1
            r = residual[i][0]
            say("    R%-2d [%sclass %s%s] %s" % (gi, "false-theta type, " if i in ft else "", r["cls"], ", in grammar A/B" if inold(r) else "", line(r)))
    # ------------------------------------------------- H3': "sign-flip neighbours of product identities" as a generator
    # Take every product-type (class P) series of the two-factor grammars A and B and flip (q^c;q^d)_n <-> (-q^c;q^d)_n for every
    # non-empty subset of its Pochhammer symbols.  How many candidates does that give, and how many labelled mock theta series does it hit?
    from itertools import combinations
    AB = [(d, U) for d, U in items if d[0] in OLD_EXPOS and sum(abs(x) for x in d[1]) <= 2 and not d[1][6] and not d[1][7] and d[2] == 1]
    key_of = {tuple(U): d for d, U in AB}
    cls_of = {d: R.stage1(series(EXPOS[d[0]][0], EXPOS[d[0]][1], d[1], 1, R.N)) for d, U in AB}
    lab_keys = {}
    for r in named:
        if inold(r):
            lab_keys[tuple(series(EXPOS[r["d"][0]][0], EXPOS[r["d"][0]][1], r["d"][1], 1, K))] = r["label"]
    prods = [d for d, U in AB if cls_of[d][0] == "P"]
    neigh = {}
    for d in prods:
        en, e, sg = d
        pairs = [p for p in (0, 2, 4) if e[p] or e[p + 1]]
        for k in range(1, len(pairs) + 1):
            for sub in combinations(pairs, k):
                f = list(e)
                for p in sub:
                    f[p], f[p + 1] = f[p + 1], f[p]
                kk = tuple(series(EXPOS[en][0], EXPOS[en][1], tuple(f), 1, K))
                if kk in key_of and key_of[kk] != d:
                    neigh.setdefault(kk, d)
    ncl = {}
    for kk in neigh:
        c = cls_of[key_of[kk]][0]
        ncl[c] = ncl.get(c, 0) + 1
    hit = sorted(set(lab_keys[kk] for kk in neigh if kk in lab_keys))
    miss = sorted(set(lab_keys[kk] for kk in lab_keys if kk not in neigh))
    nM = sum(1 for d in cls_of if cls_of[d][0] == "M")
    say("\n== H3' : sign-flip neighbours of product identities (grammars A and B, %d distinct series, %d of them product-type) ==" % (len(AB), len(prods)))
    say("  distinct neighbours: %d;  their stage-1 classes: %s" % (len(neigh), ncl))
    say("  labelled mock theta series inside A/B: %d;  generated as a sign-flip neighbour of a product: %d" % (len(lab_keys), sum(1 for kk in lab_keys if kk in neigh)))
    say("     generated: " + ", ".join(hit))
    say("     not generated: " + (", ".join(miss) or "none"))
    say("  for comparison, enumerate-and-triage (H3): class M holds %d series of A/B, %d of them labelled" % (nM, len(lab_keys)))
    nb_M = [kk for kk in neigh if cls_of[key_of[kk]][0] == "M"]
    say("  neighbours that are also in class M: %d, of which labelled: %d" % (len(nb_M), sum(1 for kk in nb_M if kk in lab_keys)))
    # ------------------------------------------------- out-of-sample test of H3' on the part of grammar X outside A/B
    # (three Pochhammer factors, (n+1)-indexed symbols, new exponents; H3' was formulated before this part was looked at)
    has_rep = {}
    for r in res:
        if r["cls"] != "P":
            has_rep[tuple(series(EXPOS[r["d"][0]][0], EXPOS[r["d"][0]][1], r["d"][1], r["d"][2], K))] = r["label"] or "unlabelled"
    in_ab = lambda d: d[0] in OLD_EXPOS and sum(abs(x) for x in d[1]) <= 2 and not d[1][6] and not d[1][7] and d[2] == 1
    XS = [(d, U) for d, U in items if d[2] == 1 and not in_ab(d)]
    keyX = {tuple(U): d for d, U in XS}
    clsX = {d: R.stage1(series(EXPOS[d[0]][0], EXPOS[d[0]][1], d[1], 1, R.N))[0] for d, U in XS}
    say("\n== H3' out of sample: grammar X minus A/B, sign +: %d series; classes %s   (%.0fs) =="
        % (len(XS), {c: sum(1 for v in clsX.values() if v == c) for c in ("P", "T0", "M", "J")}, time.time() - T0))
    neighX = set()
    for d in [d for d, U in XS if clsX[d] == "P"]:
        en, e, sg = d
        pairs = [p for p in (0, 2, 4, 6) if e[p] or e[p + 1]]
        for k in range(1, len(pairs) + 1):
            for sub in combinations(pairs, k):
                f = list(e)
                for p in sub:
                    f[p], f[p + 1] = f[p + 1], f[p]
                kk = tuple(series(EXPOS[en][0], EXPOS[en][1], tuple(f), 1, K))
                if kk in keyX and keyX[kk] != d:
                    neighX.add(kk)
    Mall = [kk for kk, d in keyX.items() if clsX[d] == "M"]
    Mnb = [kk for kk in Mall if kk in neighX]
    Mnot = [kk for kk in Mall if kk not in neighX]
    r1 = sum(1 for kk in Mnb if kk in has_rep); r0 = sum(1 for kk in Mnot if kk in has_rep)
    say("  sign-flip neighbours of the product-type series: %d;  of these in class M: %d" % (len(neighX), len(Mnb)))
    say("  class-M series with an exact stage-4 representation:   neighbours of a product: %d / %d;   all other class-M series: %d / %d"
        % (r1, len(Mnb), r0, len(Mnot)))
    lab1 = sorted(set(base(has_rep[kk]) for kk in Mnb if kk in has_rep))
    say("     labels among the neighbours with a representation: " + ", ".join(lab1))
    say("\n  total %.0fs" % (time.time() - T0))
    out.close()


if __name__ == "__main__":
    main()
