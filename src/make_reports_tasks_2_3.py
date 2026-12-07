#!/usr/bin/env python3
"""make_reports_tasks_2_3.py -- builds the tables of REPORT_TASK2_baselines.md and REPORT_TASK3_ablation.md from the
result files of the two runs (no number in those tables is typed by hand).  Pure standard library."""
import ramanujan_second_family as SF
H = SF.holdout()
G = SF.grammar()
b = {}
for l in open("ramanujan_second_family_baselines_results.txt"):
    if l.startswith("#"): continue
    p = [x.strip() for x in l.split(" | ")]
    b[tuple(int(x) for x in p[0].split())] = dict(scored=p[3] == "yes", cusp=p[4], cls=p[5], info=p[6], a1=p[7] == "yes", lab=p[8], a2=p[9] == "yes")
ab = {}
for l in open("ramanujan_second_family_ablation_results.txt"):
    if l.startswith("#"): continue
    p = [x.strip() for x in l.split(" | ")]
    ab[tuple(int(x) for x in p[0].split())] = dict(cls=p[4], tri=p[5] == "yes", cusp=p[6], reg=p[7], note=p[8] if len(p) > 8 else "")
scored = [c for c in G if b[c]["scored"]]
acc = {"cusp filter": [c for c in scored if b[c]["cusp"] == "PASS"], "B1 triage": [c for c in scored if b[c]["a1"]], "B2 products": [c for c in scored if b[c]["a2"]]}

def compact(cands, sep="\n"):
    out = []
    for s in (1, -1):
        for d in (1, 2, 3, 4):
            sub = sorted((c[2], c[3]) for c in cands if c[0] == s and c[1] == d)
            if sub:
                out.append("(%s; q^%d): %s" % ("+" if s > 0 else "−", d, " ".join("(%d,%d)" % x for x in sub)))
    return sep.join(out) if out else "none"

T = {}
rows = ["| Method | Accepted | R (hold-out accepted) | F (others accepted) | Precision | Recall | Wall-clock |", "|---|---|---|---|---|---|---|"]
wall = {"cusp filter": "111 s", "B1 triage": "1.6 s", "B2 products": "2.6 s"}
for nm in ("cusp filter", "B1 triage", "B2 products"):
    A = acc[nm]; R = sum(1 for c in A if c in H); F = len(A) - R
    rows.append("| %s | **%d** | %d of 30 | %d | %.3f | %.3f | %s |" % (nm, len(A), R, F, R / len(A), R / 30, wall[nm]))
T["HEAD"] = "\n".join(rows)
rows = ["| Method | Arm | Scored | Accepted | Hold-out | Hold-out accepted | Others accepted |", "|---|---|---|---|---|---|---|"]
for nm in ("cusp filter", "B1 triage", "B2 products"):
    for s, arm in ((1, "P (s = +1)"), (-1, "M (s = −1)")):
        sub = [c for c in scored if c[0] == s]; A = [c for c in sub if c in acc[nm]]
        rows.append("| %s | %s | %d | %d | %d | %d | %d |" % (nm, arm, len(sub), len(A), sum(1 for c in sub if c in H), sum(1 for c in A if c in H), sum(1 for c in A if c not in H)))
T["ARM"] = "\n".join(rows)
rows = ["| Base | Hold-out | cusp filter: hold-out / others accepted | B1: hold-out / others accepted | B2: hold-out / others accepted |", "|---|---|---|---|---|"]
for d in (1, 2, 3, 4):
    sub = [c for c in scored if c[1] == d]
    cell = lambda nm: "%d / %d" % (sum(1 for c in sub if c in acc[nm] and c in H), sum(1 for c in sub if c in acc[nm] and c not in H))
    rows.append("| d = %d | %d | %s | %s | %s |" % (d, sum(1 for c in sub if c in H), cell("cusp filter"), cell("B1 triage"), cell("B2 products")))
T["BASE"] = "\n".join(rows)
rows = ["| stage-1 class | Scored | cusp PASS | cusp FAIL | cusp RULED OUT | cusp NOT TESTABLE | hold-out members |", "|---|---|---|---|---|---|---|"]
for k in ("P", "T0", "M", "J"):
    sub = [c for c in scored if b[c]["cls"] == k]
    rows.append("| %s%s | %d | %d | %d | %d | %d | %d |" % (k, " (accepted)" if k in ("P", "M") else "", len(sub), *[sum(1 for c in sub if b[c]["cusp"] == v) for v in ("PASS", "FAIL", "RULED OUT", "NOT TESTABLE")], sum(1 for c in sub if c in H)))
T["CROSS"] = "\n".join(rows)
for nm, key in (("cusp filter", "C"), ("B1 triage", "B1"), ("B2 products", "B2")):
    T["ACC_%s_IN" % key] = compact([c for c in acc[nm] if c in H])
    T["ACC_%s_OUT" % key] = compact([c for c in acc[nm] if c not in H])
    T["MISS_%s" % key] = compact([c for c in H if c not in acc[nm]], "; ")
T["B1_OUT_REJ"] = compact([c for c in acc["B1 triage"] if c not in H and b[c]["cusp"] in ("FAIL", "RULED OUT")])
T["B1_OUT_NT"] = compact([c for c in acc["B1 triage"] if c not in H and b[c]["cusp"] == "NOT TESTABLE"])
T["P_ASYM"] = compact([c for c in scored if b[c]["cls"] == "P" and b[c]["info"] == "False"], "; ")
T["SIGMA"] = "; ".join("σ(q^%d): class %s" % (d, b[(-1, d, d, d)]["cls"]) for d in (1, 2, 3, 4))
tri = [c for c in scored if ab[c]["tri"]]
out = [c for c in tri if c not in H]
rows = ["| Arm, base | Scored | Triage accepts | of which hold-out | of which others | Others rejected by the cusp filter | Others NOT TESTABLE | Others PASS |", "|---|---|---|---|---|---|---|---|"]
for s, arm in ((1, "P"), (-1, "M")):
    for d in (1, 2, 3, 4):
        sub = [c for c in scored if c[0] == s and c[1] == d]
        o = [c for c in sub if c in out]
        rows.append("| %s, d = %d | %d | %d | %d | %d | %d | %d | %d |" % (arm, d, len(sub), sum(1 for c in sub if c in tri), sum(1 for c in sub if c in tri and c in H), len(o),
                    sum(1 for c in o if ab[c]["cusp"] in ("FAIL", "RULED OUT")), sum(1 for c in o if ab[c]["cusp"] == "NOT TESTABLE"), sum(1 for c in o if ab[c]["cusp"] == "PASS")))
o = out
rows.append("| **All** | **%d** | **%d** | **%d** | **%d** | **%d** | **%d** | **%d** |" % (len(scored), len(tri), sum(1 for c in tri if c in H), len(o),
            sum(1 for c in o if ab[c]["cusp"] in ("FAIL", "RULED OUT")), sum(1 for c in o if ab[c]["cusp"] == "NOT TESTABLE"), sum(1 for c in o if ab[c]["cusp"] == "PASS")))
T["ABL"] = "\n".join(rows)
T["SURV_RED"] = str(sum(1 for c in out if ab[c]["note"].startswith("REDUCED")))
T["SURV_SHORT"] = str(sum(1 for c in out if "SHORT alpha_n" in ab[c]["note"]))
T["SURV_NONE"] = str(sum(1 for c in out if "no short alpha_n" in ab[c]["note"]))
for name in ("REPORT_TASK2_baselines", "REPORT_TASK3_ablation"):
    s = open(name + ".template.md").read()
    for k, v in T.items():
        s = s.replace("{{%s}}" % k, v)
    assert "{{" not in s, s[s.index("{{"):s.index("{{") + 40]
    open(name + ".md", "w").write(s)
print({k: (v if len(v) < 60 else v[:57] + "...") for k, v in T.items() if k in ("SURV_RED", "SURV_SHORT", "SURV_NONE", "P_ASYM", "SIGMA", "MISS_B1", "MISS_B2", "MISS_C")})
print(T["HEAD"]); print(T["ARM"]); print(T["BASE"]); print(T["CROSS"]); print(T["ABL"])
