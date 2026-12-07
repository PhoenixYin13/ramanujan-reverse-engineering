#!/usr/bin/env python3
"""
ramanujan_bivariate_generator.py  --  Task 3: a one-parameter ("bivariate") generator, tested against the SAME
pre-registered pass mark as the failed H3' test:   >= 12 of the letter's 17 functions,  <= 25 candidates,
parents restricted to identities attributed to Euler, Rogers (1894, 1917) or Ramanujan's lost notebook.

Record: H3' (sign flips only) FAILED this mark: 6 of 17 with 61 candidates (ramanujan_h3prime_pre1920_log.txt).
This script does not re-run H3' as a main generator; sign flips are one of four specialisations here.

GENERATOR (fixed before the run; nothing below was tuned on its output)
  parents  : the same list as the H3' test -- 52 validated sum = product identities from the survey of Mc Laughlin, Sills
             and Zimmer (arXiv:1901.00946) attributed to Euler, Rogers or Ramanujan, plus their q -> -q images (78 parents).
  unit     : one q-Pochhammer symbol exactly as written in the source, e.g. (q;q)_{2n} or (q;q^2)_{n+1}.
  family   : insert a parameter x into ONE unit:  (q^c;q^d)_m -> (x q^c;q^d)_m ;  a unit written as a square is replaced by
             the symmetric pair (x q^c;q^d)_m (q^c/x;q^d)_m.
  specialisation points (exactly one per candidate, no compositions):
     flip      x = -1                              any unit
     remove    x = 0                               units in the denominator only
     root      x = i, exp(2 pi i/3), exp(pi i/3)   squared units only (these keep the coefficients rational)
     half      n -> n + 1/2 in the whole summand, then q -> q^2 (the half-shift of Gordon and McIntosh)
  triage   : the frozen stage-1 rule of ramanujan_hypotheses.py (class M).
  targets  : the 17 functions of the letter of 12 January 1920; a candidate matches a target if the two series agree up to
             an additive constant, a scalar, a power of q and q -> -q.
  PASS     : >= 12 targets generated AND <= 25 candidates.
  secondary analysis (declared before the run): the same generator with the parents attributed to Euler or Rogers only.

Needs ramanujan_hypotheses.py, ramanujan_hecke_probe.py, ramanujan_h3prime_pre1920.py in the same directory.
"""
import sys, time
import ramanujan_hypotheses as R
import ramanujan_hecke_probe as P
import ramanujan_h3prime_pre1920 as H

T0 = time.time()
K, NV = P.K, 600
PREVIOUSLY_MISSED = ["phi (3rd)", "psi (3rd)", "chi (3rd)", "phi0 (5th)", "psi0 (5th)", "chi0 (5th)", "F0 (5th)",
                     "phi1 (5th)", "psi1 (5th)", "chi1 (5th)", "F1 (5th)"]


def parse_units(text, e):
    """units = symbols as written; (a;q)_{2n} and (a;q)_{2n+1} stay one unit made of two half-symbols"""
    out = []
    for m in H.SYMRE.finditer(text):
        sg = -1 if m.group(1) else 1
        c = 0 if m.group(2) == "1" else int(m.group(3) or 1)
        d = int(m.group(4) or 1)
        idx = m.group(5)
        sq = int(m.group(6) or 1)
        pw = sq * e
        if idx == "n":
            syms = [(sg, c, d, 0, pw)]
        elif idx == "n+1":
            syms = [(sg, c, d, 1, pw)]
        elif idx == "2n":
            syms = [(sg, c, 2 * d, 0, pw), (sg, c + d, 2 * d, 0, pw)]
        else:
            syms = [(sg, c, 2 * d, 1, pw), (sg, c + d, 2 * d, 0, pw)]
        out.append({"syms": syms, "squared": sq == 2, "den": e < 0, "text": m.group(0)})
    return out


def flat(units):
    return tuple(s for u in units for s in u["syms"])


def image_units(sg, a, b, units):
    """q -> -q on a parent, keeping the unit structure; None if the image leaves the family"""
    im = H.minus_q(sg, a, b, flat(units))
    if im is None:
        return None
    new = []
    for u in units:
        new.append(dict(u, syms=[(s * (-1) ** c, c, d, off, e) for (s, c, d, off, e) in u["syms"]]))
    return (im[0], a, b, new)


def specialisations(sg, a, b, units):
    """yield (operation, description, (sg, a, b, flat symbols))"""
    for i, u in enumerate(units):
        rest = [s for j, v in enumerate(units) if j != i for s in v["syms"]]
        yield ("flip", "x=-1 in %s" % u["text"], (sg, a, b, tuple(rest + [(-s, c, d, off, e) for (s, c, d, off, e) in u["syms"]])))
        if u["den"]:
            yield ("remove", "x=0 in %s" % u["text"], (sg, a, b, tuple(rest)))
        if u["squared"] and len(u["syms"]) == 1:
            (s, c, d, off, e) = u["syms"][0]
            h = e // 2
            yield ("root", "x=i in %s" % u["text"], (sg, a, b, tuple(rest + [(-1, 2 * c, 2 * d, off, h)])))
            yield ("root", "x=exp(2 pi i/3) in %s" % u["text"], (sg, a, b, tuple(rest + [(s, 3 * c, 3 * d, off, h), (s, c, d, off, -h)])))
            yield ("root", "x=exp(pi i/3) in %s" % u["text"], (sg, a, b, tuple(rest + [(-s, 3 * c, 3 * d, off, h), (-s, c, d, off, -h)])))
    yield ("half", "half-shift", H.half_shift(sg, a, b, flat(units)))


def run(parents, names, tab, title, verbose=True):
    neigh = {}
    nops = {}
    for lab, attr, (sg, a, b, units) in parents:
        for op, desc, expr in specialisations(sg, a, b, units):
            try:
                F = H.gseries(*expr, K + 4)
            except ZeroDivisionError:
                continue
            if not any(F[1:]):
                continue
            nops[op] = nops.get(op, 0) + 1
            nb = neigh.setdefault(tuple(F), {"expr": expr, "how": []})
            nb["how"].append((op, lab, desc))
    cls, cands = {}, []
    for key, nb in neigh.items():
        c = R.stage1(H.gseries(*nb["expr"], R.N))[0]
        nb["cls"] = c
        cls[c] = cls.get(c, 0) + 1
        if c == "M":
            cands.append(nb)
    hit = {}
    for nb in neigh.values():                       # labels for every neighbour (to see which targets fail the triage)
        U = H.gseries(*nb["expr"], 200)
        nb["label"] = H.label_of(names, U)
    for nb in cands:
        base = nb["label"].rsplit("(", 1)[0]
        if base in H.TNAMES:
            hit.setdefault(base, nb)
    lost = {}
    for nb in neigh.values():
        base = nb["label"].rsplit("(", 1)[0]
        if base in H.TNAMES and base not in hit and nb["cls"] != "M":
            lost.setdefault(base, nb)
    say = print
    say("\n== %s ==" % title)
    say("  parents: %d;  specialisations applied: %s;  distinct neighbours: %d;  stage-1 classes: %s" % (len(parents), nops, len(neigh), cls))
    bycat = {}
    for nb in cands:
        for op in sorted(set(h[0] for h in nb["how"])):
            bycat[op] = bycat.get(op, 0) + 1
    say("  candidates (neighbours in class M): %d   (by operation, a candidate reachable in two ways counted twice: %s)" % (len(cands), bycat))
    say("  targets generated: %d of 17  ->  %s" % (len(hit), ", ".join(t for t in H.TNAMES if t in hit) or "none"))
    say("  targets not generated: %s" % (", ".join(t for t in H.TNAMES if t not in hit) or "none"))
    if lost:
        say("  targets produced by a specialisation but rejected by the frozen triage: %s"
            % ", ".join("%s (class %s)" % (t, nb["cls"]) for t, nb in lost.items()))
    ok = len(hit) >= 12 and len(cands) <= 25
    say("  PRE-REGISTERED PASS MARK (>= 12 of 17 AND <= 25 candidates): %s   [targets %s 12: %s;  candidates %s 25: %s]"
        % ("PASS" if ok else "FAIL", ">=" if len(hit) >= 12 else "<", "met" if len(hit) >= 12 else "not met",
           "<=" if len(cands) <= 25 else ">", "met" if len(cands) <= 25 else "not met"))
    if verbose:
        say("  how each target is reached (first route found; * = one of the 11 functions H3' missed):")
        for t in H.TNAMES:
            if t in hit:
                op, lab, desc = sorted(hit[t]["how"])[0]
                say("    %s%-11s <- %-6s %-34s parent %s" % ("*" if t in PREVIOUSLY_MISSED else " ", t, op, desc, lab))
        newly = [t for t in PREVIOUSLY_MISSED if t in hit]
        cat = {}
        for t in newly:
            op = sorted(hit[t]["how"])[0][0]
            cat.setdefault(op, []).append(t)
        say("  of the 11 functions missed by H3': %d now generated, by category: %s;  still missed: %s"
            % (len(newly), {k: v for k, v in cat.items()}, ", ".join(t for t in PREVIOUSLY_MISSED if t not in hit) or "none"))
        nrep = 0; nlab = 0
        for nb in cands:
            nb["rep"] = H.stage4(tab, H.gseries(*nb["expr"], NV))
            nrep += bool(nb["rep"]); nlab += bool(nb["label"])
        say("  (information only) candidates with an exact stage-4 representation: %d;  labelled: %d;  neither: %d"
            % (nrep, nlab, sum(1 for nb in cands if not nb["rep"] and not nb["label"])))
    return len(hit), len(cands)


def main():
    names = H.build_names()
    tab = H.build_tables()
    print("== Task 3: bivariate generator, pre-registered pass mark unchanged (>= 12 of 17, <= 25 candidates) ==")
    print("  record: H3' (sign flips only) on the same parents: 6 of 17 with 61 candidates -> FAIL")
    parents = []
    for lab, tier, attr, sg, (a, b), num, den in H.RAW:
        if tier != 1:
            continue
        units = parse_units(num, 1) + parse_units(den, -1)
        if R.stage1(H.gseries(sg, a, b, flat(units), R.N))[0] != "P":
            continue
        parents.append((lab, attr, (sg, a, b, units)))
    seen = set(tuple(H.gseries(p[2][0], p[2][1], p[2][2], flat(p[2][3]), K + 4)) for p in parents)
    allp = list(parents)
    for lab, attr, (sg, a, b, units) in parents:
        im = image_units(sg, a, b, units)
        if im is None:
            continue
        F = H.gseries(im[0], im[1], im[2], flat(im[3]), R.N)
        if tuple(F[:K + 5]) in seen or R.stage1(F)[0] != "P":
            continue
        seen.add(tuple(F[:K + 5]))
        allp.append((lab + "(-q)", attr, im))
    print("  parents: %d validated tier-1 identities + %d q -> -q images = %d   (%.0fs)" % (len(parents), len(allp) - len(parents), len(allp), time.time() - T0))
    r1 = run(allp, names, tab, "MAIN TEST: all tier-1 parents (Euler, Rogers 1894/1917, Ramanujan's lost notebook), with q -> -q images")
    er = [p for p in allp if ("Euler" in p[1] or "Rogers" in p[1]) and "Ramanujan" not in p[1]]
    r2 = run(er, names, tab, "SECONDARY (declared before the run): parents attributed to Euler or Rogers only")
    print("\n  summary (targets of 17 / candidates):  main test %d / %d;  Euler+Rogers parents only %d / %d" % (r1[0], r1[1], r2[0], r2[1]))
    print("  total %.0fs" % (time.time() - T0))


if __name__ == "__main__":
    main()
