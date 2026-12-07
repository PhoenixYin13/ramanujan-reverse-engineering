#!/usr/bin/env python3
"""
ramanujan_bivariate_generator_tightened.py  --  Task 3: ONE tightening rule for the bivariate generator, declared before the run.
Pure standard library.

PASS MARK (pre-registered, unchanged):  >= 12 of the letter's 17 functions generated  AND  <= 25 candidates.
On record: the generator with the frozen stage-1 rule FAILED: 15 of 17 targets, 133 candidates.

THE ONE RULE (written here before the first run; the script was then run once)
  The frozen stage-1 rule puts a series F in class M if, for some d in {1, 2, 4}, the coefficients of F (q^d;q^d)_inf are "flat":
  the maxima over the windows (N/8, N/4], (N/4, N/2], (N/2, N] grow by a factor of at most 1.6 * 2^k per octave, with k = 1
  (linear growth allowed).
  TIGHTENED RULE: the same test with k = 0, i.e. at most the fluctuation factor 1.6 per octave and no power growth.
  Reason given in advance: a mock theta function times the right eta factor is a Hecke-type double sum, whose coefficients are
  bounded by a divisor-type count and do not grow like a power of n.
  Everything else is unchanged: the 78 parents, the four specialisations, the multipliers d in {1, 2, 4}, the matching of targets.

WHAT WAS KNOWN TO THE AUTHOR OF THE RULE BEFORE THE RUN (so that the reader can judge how blind it is)
  - the octave ratios of the 46 unlabelled class-M series of grammar A (printed in an exploratory listing): between 1.2 and 3.2;
  - NOT known: the ratios of any of the 17 targets, of any generator candidate, and the two counts printed below;
  - known and deliberately not used as the rule: 42 candidates have an exact stage-4 representation and 52 carry a label
    (both counts are in ramanujan_bivariate_generator_log.txt and both exceed 25, so those rules were known failures).

Usage:  python3 ramanujan_bivariate_generator_tightened.py
Needs ramanujan_hypotheses.py, ramanujan_hecke_probe.py, ramanujan_h3prime_pre1920.py, ramanujan_bivariate_generator.py and
ramanujan_candidate_composition.py in the same directory.
"""
import time
import ramanujan_hypotheses as R
import ramanujan_hecke_probe as P
import ramanujan_h3prime_pre1920 as H
import ramanujan_bivariate_generator as G
import ramanujan_candidate_composition as CC

T0 = time.time()
K_TIGHT = 0.0


def say(s=""):
    print(s, flush=True)


def tight(F):
    return any(R.flat(R.mul_euler(F, d), K_TIGHT)[0] for d in (1, 2, 4))


def run(parents, names, title):
    neigh = {}
    for lab, attr, (sg, a, b, units) in parents:
        for op, desc, expr in G.specialisations(sg, a, b, units):
            try:
                F = H.gseries(*expr, P.K + 4)
            except ZeroDivisionError:
                continue
            if not any(F[1:]):
                continue
            nb = neigh.setdefault(tuple(F), {"expr": expr, "how": []})
            nb["how"].append((op, lab, desc))
    old, new = [], []
    for nb in neigh.values():
        F = H.gseries(*nb["expr"], R.N)
        nb["cls"] = R.stage1(F)[0]
        nb["label"] = H.label_of(names, H.gseries(*nb["expr"], 200))
        if nb["cls"] == "M":
            old.append(nb)
            if tight(F):
                new.append(nb)

    def hits(cands):
        hit = {}
        for nb in cands:
            base = nb["label"].rsplit("(", 1)[0]
            if base in H.TNAMES:
                hit.setdefault(base, nb)
        return hit
    h_old, h_new = hits(old), hits(new)
    say("\n== %s ==" % title)
    say("  parents: %d;  distinct neighbours: %d" % (len(parents), len(neigh)))
    say("  frozen rule (k = 1), for the record:  candidates %d;  targets generated %d of 17" % (len(old), len(h_old)))
    say("  TIGHTENED RULE (k = 0):               candidates %d;  targets generated %d of 17" % (len(new), len(h_new)))
    say("     targets generated: %s" % (", ".join(t for t in H.TNAMES if t in h_new) or "none"))
    say("     targets lost by the tightening: %s" % (", ".join(t for t in H.TNAMES if t in h_old and t not in h_new) or "none"))
    say("     targets not generated under either rule: %s" % (", ".join(t for t in H.TNAMES if t not in h_old) or "none"))
    byop = {}
    for nb in new:
        for op in sorted(set(h[0] for h in nb["how"])):
            byop[op] = byop.get(op, 0) + 1
    nlab = sum(1 for nb in new if nb["label"])
    say("     candidates by operation (a candidate reachable in two ways counted twice): %s;  labelled: %d;  unlabelled: %d"
        % (byop, nlab, len(new) - nlab))
    ok_t, ok_c = len(h_new) >= 12, len(new) <= 25
    say("  PRE-REGISTERED PASS MARK (>= 12 of 17 AND <= 25 candidates): %s   [targets %s 12: %s;  candidates %s 25: %s]"
        % ("PASS" if (ok_t and ok_c) else "FAIL", ">=" if ok_t else "<", "met" if ok_t else "not met", "<=" if ok_c else ">",
           "met" if ok_c else "not met"))
    return len(h_new), len(new)


def main():
    say("== Task 3: bivariate generator with ONE tightening rule (stage-1 flatness without growth allowance), run once ==")
    say("  pass mark unchanged: >= 12 of 17 targets AND <= 25 candidates;  on record without the tightening: 15 of 17, 133 candidates -> FAIL")
    names = H.build_names()
    allp = CC.build_parents()
    r1 = run(allp, names, "MAIN TEST: all tier-1 parents (Euler, Rogers 1894/1917, Ramanujan's lost notebook), with q -> -q images")
    er = [p for p in allp if ("Euler" in p[1] or "Rogers" in p[1]) and "Ramanujan" not in p[1]]
    r2 = run(er, names, "SECONDARY (same rule, parents attributed to Euler or Rogers only)")
    say("\n  summary (targets of 17 / candidates) under the tightened rule:  main test %d / %d;  Euler+Rogers parents only %d / %d"
        % (r1[0], r1[1], r2[0], r2[1]))
    say("  total %.0fs" % (time.time() - T0))


if __name__ == "__main__":
    main()
