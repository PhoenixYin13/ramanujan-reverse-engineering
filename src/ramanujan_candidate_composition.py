#!/usr/bin/env python3
"""
ramanujan_candidate_composition.py  --  POST-HOC description of the candidate set of the Task 3 generator.

This script does NOT change or re-judge the pre-registered test of ramanujan_bivariate_generator.py.
That test FAILED its pass mark (15 of 17 targets, 133 candidates against a ceiling of 25) and stays failed.
What is printed here is information only: what the class-M candidates are, according to the label library
(the letter's 17 functions, the mock theta library of ramanujan_hypotheses.py, and two series of Andrews 2012).

It rebuilds the same parents and the same neighbours with the functions of the generator and asserts that the
counts agree with the generator's log (78 parents, 302 neighbours, 133 candidates; 39 / 144 / 66 for Euler+Rogers).

Pure standard library.  Needs ramanujan_hypotheses.py, ramanujan_hecke_probe.py, ramanujan_h3prime_pre1920.py and
ramanujan_bivariate_generator.py in the same directory.
"""
import time
import ramanujan_hypotheses as R
import ramanujan_hecke_probe as P
import ramanujan_h3prime_pre1920 as H
import ramanujan_bivariate_generator as G

T0 = time.time()
K = P.K
LETTER = set(H.TNAMES)


def build_parents():
    parents = []
    for lab, tier, attr, sg, (a, b), num, den in H.RAW:
        if tier != 1:
            continue
        units = G.parse_units(num, 1) + G.parse_units(den, -1)
        if R.stage1(H.gseries(sg, a, b, G.flat(units), R.N))[0] != "P":
            continue
        parents.append((lab, attr, (sg, a, b, units)))
    seen = set(tuple(H.gseries(p[2][0], p[2][1], p[2][2], G.flat(p[2][3]), K + 4)) for p in parents)
    allp = list(parents)
    for lab, attr, (sg, a, b, units) in parents:
        im = G.image_units(sg, a, b, units)
        if im is None:
            continue
        F = H.gseries(im[0], im[1], im[2], G.flat(im[3]), R.N)
        if tuple(F[:K + 5]) in seen or R.stage1(F)[0] != "P":
            continue
        seen.add(tuple(F[:K + 5]))
        allp.append((lab + "(-q)", attr, im))
    return allp


def candidates(parents, names):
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
    cands = []
    for nb in neigh.values():
        if R.stage1(H.gseries(*nb["expr"], R.N))[0] == "M":
            nb["label"] = H.label_of(names, H.gseries(*nb["expr"], 200))
            cands.append(nb)
    return len(neigh), cands


def describe(title, parents, names, expect, listing):
    nn, cands = candidates(parents, names)
    print("\n== %s ==" % title)
    print("  parents %d, distinct neighbours %d, class-M candidates %d   (generator log: %d / %d / %d)  -> %s"
          % (len(parents), nn, len(cands), expect[0], expect[1], expect[2],
             "agrees" if (len(parents), nn, len(cands)) == expect else "DISAGREES"))
    letter, other, none = {}, {}, []
    for nb in cands:
        lab = nb["label"]
        if not lab:
            none.append(nb)
            continue
        base = lab.rsplit("(", 1)[0].replace("/q", "")
        (letter if base in LETTER else other).setdefault(base, []).append(nb)
    nl = sum(len(v) for v in letter.values()); no = sum(len(v) for v in other.values())
    print("  candidates that are one of the letter's 17 functions (up to constant, scalar, power of q, q -> -q, q -> q^2): %d series, %d distinct functions"
          % (nl, len(letter)))
    print("      " + ", ".join("%s%s" % (k, " x%d" % len(v) if len(v) > 1 else "") for k, v in sorted(letter.items())))
    print("  candidates that are another named function of the library: %d series, %d distinct functions, by where the function is documented:"
          % (no, len(other)))
    placed = set()
    for src, group in H.CORPUS.items():
        here = [(k, v) for k, v in sorted(other.items()) if k in group]
        placed.update(k for k, v in here)
        print("      %-16s %2d series: %s" % (src + ":", sum(len(v) for k, v in here),
                                              ", ".join("%s%s" % (k, " x%d" % len(v) if len(v) > 1 else "") for k, v in here) or "-"))
    rest = [(k, v) for k, v in sorted(other.items()) if k not in placed]
    if rest:
        print("      %-16s %2d series: %s" % ("unclassified:", sum(len(v) for k, v in rest),
                                              ", ".join("%s%s" % (k, " x%d" % len(v) if len(v) > 1 else "") for k, v in rest)))
    print("  candidates with no label: %d   (no label means 'not in this library', NOT 'new')" % len(none))
    print("  share of candidates carrying a label: %d of %d = %.0f%%;  share that are letter functions: %d of %d = %.0f%%"
          % (nl + no, len(cands), 100.0 * (nl + no) / len(cands), nl, len(cands), 100.0 * nl / len(cands)))
    byop = {}
    for nb in none:
        for op in sorted(set(h[0] for h in nb["how"])):
            byop[op] = byop.get(op, 0) + 1
    print("  unlabelled candidates by operation (a candidate reachable in two ways counted twice): %s" % byop)
    if listing:
        print("  the unlabelled candidates (first route found):")
        for nb in none:
            op, lab, desc = sorted(nb["how"])[0]
            print("      %-78s <- %-6s %s  [parent %s]" % (H.show(*nb["expr"]), op, desc, lab))


def main():
    names = H.build_names()
    allp = build_parents()
    print("== Task 3, post-hoc: composition of the generator's candidate set (information only; the pre-registered verdict is FAIL) ==")
    print("  label library: the 17 functions of the letter, the mock theta library of ramanujan_hypotheses.py (%d names), 2 series of Andrews 2012" % len(R.LIB))
    describe("MAIN TEST candidate set (tier-1 parents with q -> -q images)", allp, names, (78, 302, 133), True)
    er = [p for p in allp if ("Euler" in p[1] or "Rogers" in p[1]) and "Ramanujan" not in p[1]]
    describe("SECONDARY candidate set (parents attributed to Euler or Rogers only)", er, names, (39, 144, 66), False)
    print("\n  total %.0fs" % (time.time() - T0))


if __name__ == "__main__":
    main()
