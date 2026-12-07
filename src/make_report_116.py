#!/usr/bin/env python3
"""make_report_116.py -- builds the per-series table of REPORT_116.md from ramanujan_116_status.txt (output of ramanujan_check_116.py)."""
FOUND = {
 "G19": "= phi(q^4), tenth-order phi  [HM (4.43)]",
 "G17": "= q^-4 psi(q^4), tenth-order psi  [HM (4.44)]",
 "G23": "= rho(q^4), sixth-order rho  [HM sect. 4]",
 "G22": "= q^-4 sigma(q^4), sixth-order sigma  [HM sect. 4]",
 "G30": "= F2(q^4), seventh-order F2; this very series is Patkowski (4.6)  [P]",
 "G29": "= F1(q^4), seventh-order F1 (library normalisation)  [HM sect. 4]",
 "G27": "= q^-4 (F0(q^4) - 1), seventh-order F0  [HM sect. 4]",
 "G54": "= q^-2 (P(q^2) - 1), P = sum q^(n^2)/(q;q)_2n = MSZ (2.20.2), Slater 79/98",
 "G53": "= q^-4 (P(q^2) - 1), P = sum q^(n^2+n)/(q;q)_2n = MSZ (2.20.3), Slater 99",
 "G73": "= q^-4 (P(q^4) - 1), P = sum q^(n^2)/((q;q)_n (q;q^2)_n) = MSZ (2.14.3), Slater 61",
 "G49": "= (1/2) q^-4 (P(q^2) - 1), P = MSZ (2.3.6), Lost Notebook II Entry 4.2.10, Slater 48",
 "G46": "= q^-1 (P - 1), P = MSZ (2.5.5) with q -> -q (a product)",
 "G25": "= q^-2 (P - 1), P = MSZ (2.3.5) with q -> -q (a product)",
 "G52": "= q^-2 (P - 1), P = sum q^(2n^2)/((q;q^2)_n (q^4;q^4)_n), an infinite product in the library  [CITATION NEEDED: its number in MSZ]",
 "G41": "= q^-3 (P - 1), P = sum q^(3n^2)/((q;q^2)_n (q^4;q^4)_n), an infinite product in the library  [CITATION NEEDED: its number in MSZ]",
 "G51": "= q^-4 (P - 1), P = sum q^(2n^2+2n)/((q;q^2)_n (q^4;q^4)_n), an infinite product in the library  [CITATION NEEDED: its number in MSZ]",
 "G59": "= q^-1 (P - 1), P = sum q^(n^2)/((q;q^2)_n (q^4;q^4)_n), an infinite product in the library  [CITATION NEEDED: its number in MSZ]",
 "G60": "= q^-3 (P - 1), P = sum q^(n^2+2n)/((q;q^2)_n (q^4;q^4)_n), an infinite product in the library  [CITATION NEEDED: its number in MSZ]",
 "G26": "= q^-2 (P - 1), P = sum q^(2n^2) (-q^2;q^4)_n/((q^2;q^4)_n (q^4;q^4)_n), an infinite product in the library  [CITATION NEEDED: its number in MSZ]",
 "G33": "1 + q U = sum q^(n^2) (-q^2;q^4)_n/((q;q^2)_n (q^4;q^4)_n) = f(-q^8,-q^8)/psi(-q) = MSZ (2.16.4)  [Sills 2007, (5.5)]",
 "G81": "U(q) = W(q^4), W = sum q^(n(n+1)) (-q^3;q^3)_n/((-q;q)_n (q;q)_(2n+1)) = MSZ (2.18.6)  [McLaughlin-Sills 2008, (1.5)]",
 "G47": "= (-q;q^2)_inf * sum_k q^k/(-q;q^2)_(k+1); inner sum = sum (-1)^n q^(6n^2+4n) (1 + q^(4n+2)) to q^579, a partial theta function  [LN-II ch. 6; entry number CITATION NEEDED]",
 "G75": "= G47(-q) = (q;q^2)_inf * sum_k (-q)^k/(q;q^2)_(k+1): product times the same partial theta function",
 "G31": "= (-q;q)_inf * sum_k q^k/(-q;q)_(2k+1); inner sum has coefficients 0, +-1 only (partial theta type)  [LN-II ch. 6; entry number CITATION NEEDED]",
 "G34": "= (-q;q)_inf * sum_k q^k/(-q;q)_(2k); inner sum has coefficients 0, +-1 only (partial theta type)  [LN-II ch. 6; entry number CITATION NEEDED]",
 "G50": "q U = G(q) - H(q), the Rogers-Ramanujan functions = MSZ (2.5.3), (2.5.1)",
 "G37": "q U = MSZ (2.4.5) - MSZ (2.4.3)  (both products; Lebesgue's identity at a = -q^2 and a = -q)",
 "A25": "(1 + q) U = 1 + q rho(q) + sigma(q), sixth-order rho, sigma  [HM sect. 4]",
 "G74": "(1 + q) U = 2 + q M1 - M2, M1, M2 = the companion of Andrews 2012 (1.14) and Andrews 2012 (1.14), at -q",
 "G28": "(1 - q) U = 2 - q M1 - M2, M2 = sum q^(2n^2)/(-q;q)_2n = Andrews 2012 (1.14), M1 = its companion sum q^(2n^2+2n)/(-q;q)_(2n+1)",
 "G61": "= R2(e^(pi i/3); q), the M2-rank generating function sum q^(n^2) (-q;q^2)_n/((z q^2;q^2)_n (q^2/z;q^2)_n) at z = e^(pi i/3)  [LO (1.1)]",
 "G02": "= G61(-q)  [LO (1.1) at z = e^(pi i/3), q -> -q]",
}
SEARCHED = {"A34", "A35", "A10", "A12", "A33", "A36", "A23", "A24", "G56", "G78", "G43"}
rows = [l.rstrip("\n").split(" | ") for l in open("ramanujan_116_status.txt") if not l.startswith("#")]
out = ["| # | id | series (sum over n >= 0) | source | literature | evidence |", "|---|---|---|---|---|---|"]
cnt = {}
for k, (i, st, text, src, growth, verdict, detail) in enumerate(rows, 1):
    if i in FOUND:
        lit, ev = "FOUND", FOUND[i]
    else:
        lit = "NOT FOUND (S1-S4)" if i in SEARCHED else "NOT SEARCHED [TODO: RESULT]"
        ev = verdict + ("; " + growth if growth else "")
        if st in ("DEPENDENT", "MIRROR"):
            ev += "; " + (detail.split(" U = ")[0] if st == "MIRROR" else "combination of other series of this list (see log)")
    cnt[lit] = cnt.get(lit, 0) + 1
    out.append("| %d | %s | `%s` | %s | %s | %s |" % (k, i, text.replace("sum ", ""), src.replace("|", "/"), lit, ev))
open("REPORT_116_table.md", "w").write("\n".join(out) + "\n")
print(cnt, len(rows))
