#!/usr/bin/env python3
"""
ramanujan_second_family_overlap.py  --  post-run analysis announced in PRE_REG_TASK2.md, Section 5: which candidates of
the second family are among the 116 series of the first study, and do the verdicts agree?  Also a breakdown of the
NOT TESTABLE verdicts.  Reads ramanujan_second_family_results.txt and ramanujan_116_status.txt; rebuilds the 116 series
with the project's own code (so it needs the scripts of the first study and their logs in the same directory).
Pure standard library.   Usage:  python3 ramanujan_second_family_overlap.py ramanujan_hecke_probe_log.txt
"""
import sys, time
import ramanujan_h3prime_pre1920 as H
import ramanujan_reduce_candidates as RC
import ramanujan_check_116 as C
import ramanujan_second_family as SF

out = open("ramanujan_second_family_overlap_log.txt", "w")
def log(s=""):
    line = "%s  %s" % (time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), s)
    print(line, flush=True); out.write(line + "\n")

res = {}
for l in open("ramanujan_second_family_results.txt"):
    if l.startswith("#"): continue
    p = [x.strip() for x in l.split(" | ")]
    res[tuple(int(x) for x in p[0].split())] = (p[1], p[2], p[3], p[4], p[5])
st116 = {}
for l in open("ramanujan_116_status.txt"):
    if l.startswith("#"): continue
    p = [x.strip() for x in l.split(" | ")]
    st116[p[0]] = (p[1], p[2], p[5])
ids, rows = C.read_task1("ramanujan_reduce_candidates_log.txt")
names = H.build_names()
parents, neighbours = RC.generator_objects(names)
gen = [nb for nb in neighbours if nb["cls"] == "M" and not nb["label"]]
ga = RC.grammar_a_targets(names)[0]
built = {}
for i, nb in enumerate(gen, 1): built["G%02d" % i] = nb["expr"]
for i, t in enumerate(ga, 1): built["A%02d" % i] = t["expr"]
N = 300
fam = {}
for c in SF.grammar():
    U = SF.gseries(SF.expr_of(c), N)
    fam.setdefault(tuple(U), []).append(c)
    fam.setdefault(tuple((-x if i & 1 else x) for i, x in enumerate(U)), []).append(("mirror", c))
log("overlap of the second family (480 expressions) with the 116 series of the first study, by equality of coefficients to q^%d" % N)
n = 0
for i in ids:
    U = tuple(H.gseries(*built[i], N))
    for c in fam.get(U, []):
        mir = isinstance(c[0], str)
        cc = c[1] if mir else c
        n += 1
        log("  %s %s= %s  %-44s | 116 run: %s; %s | this run: %s"
            % (i, "= mirror image (q -> -q) of " if mir else "", cc, res[cc][0], st116[i][0], st116[i][2] or "reduced to library objects", res[cc][3]))
log("  series of the 116 list that are members of the family (directly or as q -> -q images): %d" % n)
nt = [(c, r) for c, r in res.items() if r[3] == "NOT TESTABLE"]
nogrowth = [c for c, r in nt if "not meaningful" not in r[4]]
log("NOT TESTABLE: %d;  no growth at any examined cusp: %d;  growth detected but the fit was not meaningful at every such cusp: %d"
    % (len(nt), len(nogrowth), len(nt) - len(nogrowth)))
for d in (1, 2, 3, 4):
    c = (-1, d, d, d)
    log("  sigma(q^%d) = %s (Andrews-Dyson-Hickerson; known, not a mock theta function): verdict %s" % (d, res[c][0], res[c][3]))
fails = [r for r in res.values() if r[3] == "FAIL"]
import re
c2 = [abs(float(re.findall(r"c2 = (\S+)", r[4])[-1])) for r in fails]
log("FAIL: %d;  smallest |c2| among the failing fits: %.3e;  largest: %.3e" % (len(fails), min(c2), max(c2)))
ps = [r for r in res.values() if r[3] == "PASS"]
c2p = [abs(float(x)) for r in ps for x in re.findall(r"c2 = (\S+)", r[4])]
log("PASS: %d;  cusps passed in total: %d;  largest |c2| among the passing fits: %.3e" % (len(ps), len(c2p), max(c2p)))
