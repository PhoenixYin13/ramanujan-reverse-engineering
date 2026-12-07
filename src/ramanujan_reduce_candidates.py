#!/usr/bin/env python3
"""
ramanujan_reduce_candidates.py  --  two-term reduction test for the 81 unlabelled candidates of the bivariate generator and the
46 unmatched class-M series of grammar A.   Pure standard library, exact integer / rational arithmetic.

TARGETS
  G01-G81  class-M neighbours of ramanujan_bivariate_generator.py that carry no label in the old library (rebuilt here with the
           generator's own functions; the count must be 81).
  A01-A46  class-M series of grammar A (ramanujan_hypotheses.py) with no label and not of sparse (false-theta) type; these are the
           "49 unmatched" of the main run minus the three the Hecke probe recognised (the count must be 46).

KNOWN OBJECTS (the expanded pool)
  1. the pool of ramanujan_r1_and_residuals.py PART C: periodic products of grammar X, the transcribed survey identities, and the
     labelled series, eta-quotient multiples and partial thetas of the probe log;
  2. the residuals R1-R24 of the probe log (all settled as known in the previous round);
  3. named functions: the 17 of the letter, the 32 of ramanujan_hypotheses.LIB (orders 2, 3, 5, 6, 8, 10), Andrews 2012 (1.14) and its
     companion, and five additions whose Eulerian forms were read in Hickerson-Mortenson, arXiv:1208.1421, section 4:
     rho (3rd) (4.10), lambda (6th) (4.27), gamma (6th) (4.29), phi_- (6th) (4.30), psi_- (6th) (4.31);
     NOT added: mu (6th) (its series needs an Abel-type mean), the third order functions xi, sigma of Gordon-McIntosh (no definition
     read), further functions of Andrews 2012 (not read); Guillera's 1/pi tables contain no q-series and are not relevant here;
  4. from the generator: its 78 parents (products), its class-P neighbours and its labelled class-M candidates;
  5. closure: q -> -q of every object; q -> q^2 and q -> -q^2 of the named functions.

TEST (the rule of PART C, unchanged)
  LABELLED   U = c q^s K + const                       with K known
  REDUCED    U = c q^s K + c' q^s' K' + const          with K, K' known, c in {+-1, +-2, +-1/2}, s in 0..3, c' rational, s' in -4..6
  LINKED     the same with K' another target that is itself not reduced (one object modulo a known one)
  every relation is verified exactly to q^600; otherwise the target is NOT REDUCED (no such relation among the first 100
  coefficients).  NOT REDUCED means "not a two-term combination of objects of THIS pool"; it does not mean new.

SUPPLEMENTARY PASS (not part of the PART C rule; declared here, run on the NOT REDUCED targets only, reported separately)
  RATIONAL MULTIPLE    r(q) U = c q^s K + p(q)   with K known, r in {1 +- q, 1 +- q^2, 1 +- q^3, 1 +- q^4}, p a polynomial of
                       degree < 13, verified exactly to q^600.  Reason for the pass: contiguity in the index (n -> n+1) often
                       relates a series to a named function with a factor such as 1/(1+q), which constant coefficients cannot see.

Usage:  python3 ramanujan_reduce_candidates.py [path/to/ramanujan_hecke_probe_log.txt]
Needs ramanujan_hypotheses.py, ramanujan_hecke_probe.py, ramanujan_h3prime_pre1920.py, ramanujan_bivariate_generator.py,
ramanujan_candidate_composition.py and ramanujan_r1_and_residuals.py in the same directory.
"""
import sys, time
from fractions import Fraction
import ramanujan_hypotheses as R
import ramanujan_hecke_probe as P
import ramanujan_h3prime_pre1920 as H
import ramanujan_bivariate_generator as G
import ramanujan_candidate_composition as CC
import ramanujan_r1_and_residuals as M1

T0 = time.time()
LOG = sys.argv[1] if len(sys.argv) > 1 else "ramanujan_hecke_probe_log.txt"
K, NK, NV = P.K, 100, 600
EA = {"n^2": (2, 0), "n^2+n": (2, 2), "n(n+1)/2": (1, 1), "2n^2": (4, 0)}
NEW_NAMED = [("rho (3rd)", 1, (4, 4), "(q;q^2)_{n+1}", "(q^3;q^6)_{n+1}"),
             ("lambda (6th)", -1, (0, 2), "(q;q^2)_n", "(-q;q)_n"),
             ("gamma (6th)", 1, (2, 0), "(q;q)_n", "(q^3;q^3)_n"),
             ("phi_- (6th)", 1, (0, 2), "(-q;q)_{2n+1}", "(q;q^2)_{n+1}"),
             ("psi_- (6th)", 1, (0, 2), "(-q;q)_{2n}", "(q;q^2)_{n+1}")]


def say(s=""):
    print(s, flush=True)


def gs(sg, a, b, num, den, N):
    return H.gseries(sg, a, b, tuple(H.parse(num, 1) + H.parse(den, -1)), N)


def neg(v):
    return [x if i % 2 == 0 else -x for i, x in enumerate(v)]


def dil(v, N):
    out = [0] * (N + 1)
    for i in range(N // 2 + 1):
        out[2 * i] = v[i]
    return out


# ------------------------------------------------------------------------------------------------------------- targets
def generator_objects(names):
    parents = CC.build_parents()
    neigh = {}
    for lab, attr, (sg, a, b, units) in parents:
        for op, desc, expr in G.specialisations(sg, a, b, units):
            try:
                F = H.gseries(*expr, K + 4)
            except ZeroDivisionError:
                continue
            if not any(F[1:]):
                continue
            nb = neigh.setdefault(tuple(F), {"expr": expr, "how": []})
            nb["how"].append((op, lab, desc))
    out = []
    for nb in neigh.values():
        nb["cls"] = R.stage1(H.gseries(*nb["expr"], R.N))[0]
        nb["label"] = H.label_of(names, H.gseries(*nb["expr"], 200)) if nb["cls"] == "M" else ""
        out.append(nb)
    return parents, out


def grammar_a_targets(names):
    nA, gA = R.enumerate_grammar(R.EXPOS_A)
    out, nM, nlab, nsparse = [], 0, 0, 0
    for en, combo, atoms, F in gA:
        cls, info = R.stage1(F)
        if cls != "M":
            continue
        nM += 1
        if H.label_of(names, F[:201]):
            nlab += 1
            continue
        if info[2] <= 40:                           # sparse after the best multiplier: false-theta type (R23 and its relative)
            nsparse += 1
            continue
        syms = tuple(s for nm, e in combo for s in H.parse(nm + "_n", e))
        expr = (1, EA[en][0], EA[en][1], syms)
        assert H.gseries(*expr, R.N) == F
        out.append({"expr": expr, "text": R.fmt(en, combo)})
    return out, nM, nlab, nsparse


# ---------------------------------------------------------------------------------------------------------------- pool
class Pool:
    def __init__(self):
        self.obj = {}                                # key -> dict(kind, name, f)
        self.cache = {}

    def add(self, kind, name, f):
        try:
            key = tuple(f(K))
        except ZeroDivisionError:
            return None
        if not any(key[1:]) or key in self.obj:
            return None
        self.obj[key] = {"kind": kind, "name": name, "f": f}
        return key

    def long(self, key):
        if key not in self.cache:
            self.cache[key] = self.obj[key]["f"](NV)
        return self.cache[key]


def build_pool(parents, neighbours):
    pool = Pool()
    log = M1.read_log(LOG)
    say("  probe log: %d residuals, %d labelled series, %d eta-quotient multiples, %d partial thetas"
        % (len(log["residual"]), len(log["labelled"]), len(log["eta"]), len(log["partial"])))
    named_keys = []
    # 3. named functions first, so that their names take precedence
    for nm, sg, (a, b), num, den in H.TARGETS:
        k = pool.add("named", nm, lambda N, sg=sg, a=a, b=b, num=num, den=den: gs(sg, a, b, num, den, N))
        if k:
            named_keys.append(k)
    for nm in R.LIB:
        k = pool.add("named", nm, lambda N, nm=nm: R.lib_series(nm, N))
        if k:
            named_keys.append(k)
    for nm, sg, (a, b), num, den in [("Andrews 2012 (1.14)", 1, (4, 0), "", "(-q;q)_{2n}"),
                                     ("companion of Andrews 2012 (1.14)", 1, (4, 4), "", "(-q;q)_{2n+1}")] + NEW_NAMED:
        k = pool.add("named", nm, lambda N, sg=sg, a=a, b=b, num=num, den=den: gs(sg, a, b, num, den, N))
        if k:
            named_keys.append(k)
    n_named = len(pool.obj)
    # 1. PART C pool
    vecs = P.vectors(8, 3)
    distinct = {}
    for size in (0, 1, 2, 3):
        for en, (al, be) in P.EXPOS.items():
            for e in vecs:
                if sum(abs(x) for x in e) != size:
                    continue
                for sg in (1, -1):
                    distinct.setdefault(tuple(P.series(al, be, e, sg, K)), (en, e, sg))
    msz = {}
    for lab, tier, attr, sg, (a, b), num, den in H.RAW:
        syms = tuple(H.parse(num, 1) + H.parse(den, -1))
        try:
            key = tuple(H.gseries(sg, a, b, syms, K))
        except ZeroDivisionError:
            continue
        tag = "MSZ %s [%s]" % (lab, attr)
        msz[key] = (msz[key][0] + " = " + tag, msz[key][1]) if key in msz else (tag, (sg, a, b, syms))
    for lab, attr, sg, (a, b), num, den in M1.MSZ_EXTRA:
        syms = tuple(H.parse(num, 1) + H.parse(den, -1))
        key = tuple(H.gseries(sg, a, b, syms, K))
        tag = "MSZ %s [%s]" % (lab, attr)
        msz[key] = (msz[key][0] + " = " + tag, msz[key][1]) if key in msz else (tag, (sg, a, b, syms))
    for key, d in distinct.items():
        if R.stage1(M1.ser(d, R.N))[0] == "P":
            tag = msz.get(key)
            pool.add("product", P.describe(*d) + (("  = " + tag[0]) if tag else ""), lambda N, d=d: M1.ser(d, N))
    for key, (tag, expr) in msz.items():
        if key not in pool.obj and R.stage1(H.gseries(*expr, R.N))[0] == "P":
            pool.add("product", H.show(*expr) + "  = " + tag, lambda N, expr=expr: H.gseries(*expr, N))
    for lab, d in log["labelled"]:
        pool.add("labelled", lab + ": " + P.describe(*d), lambda N, d=d: M1.ser(d, N))
    for lab, d in log["eta"]:
        pool.add("eta-multiple", lab + ": " + P.describe(*d), lambda N, d=d: M1.ser(d, N))
    for lab, d in log["partial"]:
        pool.add("partial theta", P.describe(*d), lambda N, d=d: M1.ser(d, N))
    # 2. residuals R1-R24
    for numb, tag, d in log["residual"]:
        pool.add("residual", "R%d: %s" % (numb, P.describe(*d)), lambda N, d=d: M1.ser(d, N))
    # 4. generator objects
    for lab, attr, (sg, a, b, units) in parents:
        expr = (sg, a, b, G.flat(units))
        pool.add("product", "parent %s: %s" % (lab, H.show(*expr)), lambda N, expr=expr: H.gseries(*expr, N))
    for nb in neighbours:
        if nb["cls"] == "P":
            pool.add("product", "class-P neighbour: " + H.show(*nb["expr"]), lambda N, e=nb["expr"]: H.gseries(*e, N))
        elif nb["cls"] == "M" and nb["label"]:
            pool.add("labelled", nb["label"] + ": " + H.show(*nb["expr"]), lambda N, e=nb["expr"]: H.gseries(*e, N))
    n_base = len(pool.obj)
    # 5. closure
    for key in list(pool.obj):
        v = pool.obj[key]
        pool.add(v["kind"], "[" + v["name"] + "](-q)", lambda N, f=v["f"]: neg(f(N)))
    for key in named_keys:
        v = pool.obj[key]
        pool.add("named", "[" + v["name"] + "](q^2)", lambda N, f=v["f"]: dil(f(N // 2 + 1), N))
        pool.add("named", "[" + v["name"] + "](-q^2)", lambda N, f=v["f"]: dil(neg(f(N // 2 + 1)), N))
    cnt = {}
    for v in pool.obj.values():
        cnt[v["kind"]] = cnt.get(v["kind"], 0) + 1
    say("  known objects: %d named, %d before closure, %d after closure under q -> -q (all) and q -> +-q^2 (named)  %s   (%.0fs)"
        % (n_named, n_base, len(pool.obj), cnt, time.time() - T0))
    return pool


# -------------------------------------------------------------------------------------------------------------- search
RANK = {"product": 0, "named": 0, "labelled": 1, "partial theta": 1, "eta-multiple": 2, "residual": 2, "target": 5}


def exact(U, c, s, K1, K2):
    """U - c q^s K1 = c' q^s' K2 + const exactly to q^NV ?  ->  (c', s', const) or None"""
    D = [Fraction(U[i]) - (c * K1[i - s] if i >= s else 0) for i in range(NV + 1)]
    for s2 in range(-4, 7):
        if s2 < 0 and any(K2[:-s2]):
            continue
        sh = [(K2[i - s2] if 0 <= i - s2 <= NV else 0) for i in range(NV + 1)]
        i0 = next((i for i in range(1, NV + 1) if sh[i]), None)
        if i0 is None:
            continue
        c2 = D[i0] / sh[i0]
        if c2 and all(D[i] == c2 * sh[i] for i in range(1, NV - 5)):
            return (c2, s2, D[0] - c2 * sh[0])
    return None


def term(cc, ss):
    return "%s%s" % ("" if cc == 1 else "- " if cc == -1 else "(%s) " % cc, "" if ss == 0 else "q " if ss == 1 else "q^%d " % ss)


def main():
    say("== Task 1: two-term reduction of the generator's unlabelled candidates and of grammar A's unmatched class-M series ==")
    names = H.build_names()
    parents, neighbours = generator_objects(names)
    gen = [nb for nb in neighbours if nb["cls"] == "M" and not nb["label"]]
    say("  generator: %d parents, %d neighbours, %d class-M candidates, %d of them unlabelled   (expected 78 / 302 / 133 / 81)   (%.0fs)"
        % (len(parents), len(neighbours), sum(1 for nb in neighbours if nb["cls"] == "M"), len(gen), time.time() - T0))
    ga, nM, nlab, nsparse = grammar_a_targets(names)
    say("  grammar A: class M %d, labelled %d, sparse (false-theta type) %d, unmatched %d   (expected 69 / 21 / 2 / 46)   (%.0fs)"
        % (nM, nlab, nsparse, len(ga), time.time() - T0))
    if len(gen) != 81 or len(ga) != 46:
        say("  STOP: the target sets do not have the expected sizes.")
        return
    targets = []
    for i, nb in enumerate(gen, 1):
        op, lab, desc = sorted(nb["how"])[0]
        targets.append({"id": "G%02d" % i, "expr": nb["expr"], "text": H.show(*nb["expr"]), "src": "%s %s [parent %s]" % (op, desc, lab)})
    for i, t in enumerate(ga, 1):
        targets.append({"id": "A%02d" % i, "expr": t["expr"], "text": t["text"], "src": "grammar A"})
    for t in targets:
        t["U"] = H.gseries(*t["expr"], NV)
        t["key"] = tuple(t["U"][:K + 1])
    seen = {}
    for t in targets:
        if t["key"] in seen:
            t["dup"] = seen[t["key"]]
        else:
            seen[t["key"]] = t["id"]
    dups = [(t["id"], t["dup"]) for t in targets if "dup" in t]
    say("  targets: %d (%d generator + %d grammar A);  identical series listed twice: %s" % (len(targets), len(gen), len(ga), dups or "none"))

    pool = build_pool(parents, neighbours)
    rho = gs(1, 4, 4, "(q;q^2)_{n+1}", "(q^3;q^6)_{n+1}", R.N)
    om = R.lib_series("omega (3rd)", R.N)
    third = [(2 * x + y) // 3 for x, y in zip(rho, om)]
    say("  check of one added definition (Watson's relation 2 rho + omega = 3 psi(q^3)^2/(q^2;q^2)_inf): 2 rho(q) + omega(q) is 3 times"
        "\n     a periodic product: %s" % (all((2 * x + y) % 3 == 0 for x, y in zip(rho, om)) and R.stage1(third)[0] == "P"))
    kser = {key: v["f"](NK) for key, v in pool.obj.items()}
    keydict = {}
    for key, s in sorted(kser.items(), key=lambda kv: RANK[pool.obj[kv[0]]["kind"]]):
        for k in P.strip_keys(s, 30):
            keydict.setdefault(k, key)
    say("  hashing done: %d known objects, %d keys   (%.0fs)\n" % (len(kser), len(keydict), time.time() - T0))
    COEF = (1, -1, 2, -2, Fraction(1, 2), Fraction(-1, 2))

    def single(t):
        for k in P.strip_keys(t["U"][:NK], 30):
            if k in keydict:
                key = keydict[k]
                r = exact(t["U"], 0, 0, [0] * (NV + 1), pool.long(key))
                if r:
                    return key, r
        return None

    def two(t, second, tkeys=None, tser=None):
        U = t["U"]
        best = None
        for k1, s1 in kser.items():
            r1 = RANK[pool.obj[k1]["kind"]]
            for s in range(0, 4):
                for c in COEF:
                    c2 = int(2 * c)
                    D = [2 * U[i] - (c2 * s1[i - s] if i >= s else 0) for i in range(NK)]
                    for k in P.strip_keys(D, 30):
                        if second == "known" and k in keydict:
                            k2 = keydict[k]
                            r = exact(U, c, s, pool.long(k1), pool.long(k2))
                            if r:
                                cand = (r1 + RANK[pool.obj[k2]["kind"]], s + abs(r[1]), abs(c) + abs(r[0]), c, s, k1, r, k2)
                                if best is None or cand[:3] < best[:3]:
                                    best = cand
                            break
                        if second == "target" and k in tkeys and tkeys[k] != t["id"]:
                            r = exact(U, c, s, pool.long(k1), tser[tkeys[k]])
                            if r:
                                cand = (r1, s + abs(r[1]), abs(c) + abs(r[0]), c, s, k1, r, tkeys[k])
                                if best is None or cand[:3] < best[:3]:
                                    best = cand
                            break
            if best is not None and best[0] == 0 and second == "known":
                pass
        return best

    status = {}
    for t in targets:
        if "dup" in t:
            status[t["id"]] = ("dup", t["dup"])
            say("  %s SAME SERIES as %s   %s" % (t["id"], t["dup"], t["text"]))
            continue
        r = single(t)
        if r:
            key, (c2, s2, c0) = r
            status[t["id"]] = ("labelled", pool.obj[key]["kind"])
            say("  %s LABELLED  %s   <- %s\n        = %s[%s]%s      (exact to q^%d)"
                % (t["id"], t["text"], t["src"], term(c2, s2), pool.obj[key]["name"], ("  + (%s)" % c0) if c0 else "", NV))
            continue
        b = two(t, "known")
        if b:
            _, _, _, c, s, k1, (c2, s2, c0), k2 = b
            status[t["id"]] = ("reduced", "+".join(sorted((pool.obj[k1]["kind"], pool.obj[k2]["kind"]))))
            say("  %s REDUCED   %s   <- %s\n        = %s[%s]\n          + %s[%s]%s      (exact to q^%d)"
                % (t["id"], t["text"], t["src"], term(c, s), pool.obj[k1]["name"], term(c2, s2), pool.obj[k2]["name"],
                   ("  + (%s)" % c0) if c0 else "", NV))
    say("  (%.0fs)\n" % (time.time() - T0))

    rest = [t for t in targets if t["id"] not in status]
    tkeys, tser = {}, {}
    for t in rest:
        tser[t["id"]] = t["U"]
        for k in P.strip_keys(t["U"][:NK], 30):
            tkeys.setdefault(k, t["id"])
    mirror = {}
    for t in rest:                                       # U_i(q) = c q^s U_j(-q) + const among the unreduced targets
        for k in P.strip_keys(neg(t["U"])[:NK], 30):
            if k in tkeys and tkeys[k] != t["id"]:
                mirror[t["id"]] = tkeys[k]
                break
    for t in rest:
        b = two(t, "target", tkeys, tser)
        if b:
            _, _, _, c, s, k1, (c2, s2, c0), other = b
            status[t["id"]] = ("linked", other)
            say("  %s LINKED    %s   <- %s\n        = %s[%s]\n          + %s%s%s      (exact to q^%d)   -- one object together with %s, modulo a known %s"
                % (t["id"], t["text"], t["src"], term(c, s), pool.obj[k1]["name"], term(c2, s2), other, ("  + (%s)" % c0) if c0 else "",
                   NV, other, pool.obj[k1]["kind"]))
    say("  (%.0fs)\n" % (time.time() - T0))

    tab = H.build_tables()
    nr = [t for t in targets if t["id"] not in status]
    say("  NOT REDUCED (no two-term relation to objects of the pool; stage-4 = exact lookup of U x eta-quotient in the Hecke-type /"
        "\n  Appell-Lerch / f_{a,b,c} tables of the probe, to q^%d):" % NV)
    n4 = 0
    for t in nr:
        fam = H.stage4(tab, t["U"])
        n4 += bool(fam)
        status[t["id"]] = ("open", fam)
        say("  %s NOT REDUCED  %-74s <- %-46s%s%s" % (t["id"], t["text"], t["src"],
                                                      ("  mirror image of %s" % mirror[t["id"]]) if t["id"] in mirror else "",
                                                      ("  [stage-4 table hit: %s]" % fam) if fam else ""))
    say("")
    say("  SUPPLEMENTARY PASS on the NOT REDUCED targets:  r(q) U = c q^s K + p(q),  r in {1 +- q^j, j = 1..4},  deg p < 13")
    MULT = [(j, e) for j in (1, 2, 3, 4) for e in (1, -1)]
    PD = 13

    def exact_poly(V, Ks):
        for s2 in range(-6, 9):
            if s2 < 0 and any(Ks[:-s2]):
                continue
            sh = [(Ks[i - s2] if 0 <= i - s2 <= NV else 0) for i in range(NV + 1)]
            i0 = next((i for i in range(PD, NV + 1) if sh[i]), None)
            if i0 is None:
                continue
            c2 = Fraction(V[i0], sh[i0])
            if c2 and all(V[i] == c2 * sh[i] for i in range(PD, NV - 5)):
                return c2, s2, [V[i] - c2 * sh[i] for i in range(PD)]
        return None

    def poly_text(p):
        out = []
        for i, c in enumerate(p):
            if c:
                out.append("%s%s" % ("" if (c == 1 and i) else "-" if (c == -1 and i) else str(c), "" if i == 0 else "q" if i == 1 else "q^%d" % i))
        return " + ".join(out).replace("+ -", "- ") or "0"

    ratio = {}
    for t in nr:
        U = t["U"]
        found = None
        for j, e in MULT:
            V = [U[i] + (e * U[i - j] if i >= j else 0) for i in range(NV + 1)]
            for drop in range(0, PD):
                w = V[drop:NK + drop]
                while w and w[0] == 0:
                    w.pop(0)
                if len(w) < 30:
                    continue
                k = P.prim(w[:30])[0]
                if k in keydict:
                    r = exact_poly(V, pool.long(keydict[k]))
                    if r:
                        found = (j, e, keydict[k], r)
                        break
            if found:
                break
        if found:
            j, e, key, (c2, s2, pol) = found
            ratio[t["id"]] = key
            say("  %s RATIONAL MULTIPLE  %s\n        (1 %s q%s) U = %s[%s]  + (%s)      (exact to q^%d)"
                % (t["id"], t["text"], "+" if e > 0 else "-", "" if j == 1 else "^%d" % j, term(c2, s2), pool.obj[key]["name"], poly_text(pol), NV))
    say("  supplementary pass: %d of the %d NOT REDUCED targets are a rational multiple of one known object (plus a rational function)"
        % (len(ratio), len(nr)))
    say("")
    for tag, lo in (("generator, G01-G81", "G"), ("grammar A, A01-A46", "A")):
        ids = [t["id"] for t in targets if t["id"].startswith(lo)]
        c = {}
        for i in ids:
            c[status[i][0]] = c.get(status[i][0], 0) + 1
        say("  SUMMARY %s:  labelled (one known object) %d;  reduced (two known objects) %d;  linked to another target %d;  "
            "same series as an earlier target %d;  NOT REDUCED %d   (total %d)"
            % (tag, c.get("labelled", 0), c.get("reduced", 0), c.get("linked", 0), c.get("dup", 0), c.get("open", 0), len(ids)))
    opn = [t["id"] for t in targets if status[t["id"]][0] == "open"]
    pairs = sum(1 for i in opn if i in mirror and mirror[i] in opn) // 2
    say("  NOT REDUCED in total: %d of %d;  of these, mirror pairs U_i(q) ~ U_j(-q): %d;  with a stage-4 table hit: %d"
        % (len(opn), len(targets), pairs, n4))
    still = [i for i in opn if i not in ratio]
    say("  after the supplementary pass: rational multiples of a known object %d (G: %d, A: %d);  left with no relation of any kind "
        "tested here: %d (G: %d, A: %d)"
        % (len(ratio), sum(1 for i in ratio if i[0] == "G"), sum(1 for i in ratio if i[0] == "A"),
           len(still), sum(1 for i in still if i[0] == "G"), sum(1 for i in still if i[0] == "A")))
    say("  left with no relation: %s" % ", ".join(still))
    say("  kinds of the two known objects in the reductions: %s"
        % dict((k, sum(1 for v in status.values() if v[0] == "reduced" and v[1] == k)) for k in sorted(set(v[1] for v in status.values() if v[0] == "reduced"))))
    say("\n  total %.0fs" % (time.time() - T0))


if __name__ == "__main__":
    main()
