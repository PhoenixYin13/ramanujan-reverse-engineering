#!/usr/bin/env python3
"""
ramanujan_r1_and_residuals.py  --  Tasks 1 and 2 for residual R1, and a reduction test for all residuals R1-R24.
Pure standard library, exact integer / rational arithmetic.

R1 as printed in logs/verification_hecke_probe_2026-12-06.txt (line 122) and logs/ramanujan_hecke_probe_log.txt:

    R1  [class M] sum q^(2n^2) 1 / (q^2;q^2)_n(q;q^2)_{n+1}   x (q^2)^1   = (1/2) * 2 sum_{n in Z} q^((8 n^2 +2 n)/2) / (1 - q^(2n+1))

i.e.   (q^2;q^2)_inf * sum_{n>=0} q^(2n^2)/(q;q)_{2n+1}  =  sum_{n in Z} q^(4n^2+n)/(1 - q^(2n+1)).

PART A checks, coefficient by coefficient, every step of an elementary proof of R1 (no Bailey pair is needed):
  step 1 (termwise)   1/(q;q)_{2n+1} = 1/(q;q)_{2n} + q^(2n+1)/(q;q)_{2n+1}
                      =>  sum q^(2n^2)/(q;q)_{2n+1} = sum q^(2n^2)/(q;q)_{2n} + q * sum q^(2n^2+2n)/(q;q)_{2n+1}
  step 2 (Slater 39, 38)   (q^2;q^2)_inf sum q^(2n^2)/(q;q)_{2n}       = f(q^3,q^5) = sum_k q^(4k^2-k)
                           (q^2;q^2)_inf sum q^(2n^2+2n)/(q;q)_{2n+1}  = f(q,q^7)   = sum_k q^(4k^2-3k)
  step 3 (antisymmetry)    sum_{n in Z} q^(4n^2+5n+2)/(1-q^(2n+1)) = 0    under n -> -n-1,
                      =>  sum_{n in Z} q^(4n^2+n)/(1-q^(2n+1)) = sum_{n in Z} q^(4n^2+n) (1 + q^(2n+1)) = f(q^3,q^5) + q f(q,q^7).
PART B checks the literature identity that covers R4 (Dhar-Goswami-Li, arXiv:2606.27702, eq. (4.22)).
PART C tests every residual R1-R24 for a reduction to objects that are already known:
  known = periodic products of grammar X, the labelled functions, the eta-quotient multiples and the partial thetas
          listed in the probe log, and the transcribed Rogers-Ramanujan-Slater identities;
  a residual is REDUCED if  U = c q^s K + c' q^s' K' + const  holds exactly to q^600 with K, K' known.
PART D settles the residuals PART C leaves over (R5, R14, R16-R24), again with every step checked exactly:
  R5        = R4 with q -> -q.
  R14       = the function of Andrews 2012, eq. (1.11) (as quoted by Mortenson and Sahu, arXiv:2208.00796, eqs. (2.12), (2.15)),
              whose Hecke-type sum is f_{4,4,3}(-q^3,-q^2;q); the probe's f_{3,5,3}(-q^3,-q^2;q) is the same sum (folding lemma).
  R16       = (f(q,q^2)/(q;q)_inf - R14)/q  (termwise), with f(q,q^2)/(q;q)_inf the product of survey eqs. (2.3.3) = (2.3.4).
  R17-R24   three base series (R23, R18, R21) and their images under q -> q^2, q -> -q and one contiguity step; each base series
              is a product times a partial/false theta series by Heine's transformation and the Rogers-Fine identity.
  Theorems used as steps (Euler, Jacobi triple product, q-Gauss, Heine (III.1)-(III.2) of Gasper-Rahman, Rogers-Fine = Fine (14.1))
  are cited, not re-proved; what is checked here is that each specialisation of them is the stated power-series identity.

FOLDING LEMMA (proved, used for R14).  With f_{a,b,c}(x,y;q) = (sum_{r,s>=0} - sum_{r,s<0}) (-1)^(r+s) x^r y^s q^(a C(r,2) + b r s + c C(s,2)):
  if a = b (mod 2), m = (a+b)/2, d = (b-a)/2, then  f_{a,b,a}(q^d y, y; q) = f_{m,m,a}(q^d y, y; q)  as formal series in y.
  Proof: collect the terms with r + s = u.  Both sides carry the factor (-1)^u y^u q^(a C(u,2)) and the same sign; what is left is
  q^(d r (2u-2r+1)) on the left and q^(d r (2u-r+1)/2) on the right, with r running over 0..u (u >= 0) or u+1..-1 (u <= -2).
  The map  r -> 2r  if 2r is in that range,  r -> 2u+1-2r  otherwise,  is a bijection of the range onto itself and turns the left
  exponent into the right one.  QED.   PART D also tests the lemma numerically for 14 pairs (a,b).
  (Not searched for in the literature; it is a two-line reindexing and no novelty is claimed.)

Usage:  python3 ramanujan_r1_and_residuals.py [path/to/ramanujan_hecke_probe_log.txt]
Needs ramanujan_hypotheses.py, ramanujan_hecke_probe.py, ramanujan_h3prime_pre1920.py in the same directory.
"""
import re, sys, time
from fractions import Fraction
import ramanujan_hypotheses as R
import ramanujan_hecke_probe as P
import ramanujan_h3prime_pre1920 as H

T0 = time.time()
LOG = sys.argv[1] if len(sys.argv) > 1 else "ramanujan_hecke_probe_log.txt"


def say(s=""):
    print(s, flush=True)


# ----------------------------------------------------------------------------------------------------------- PART A
def mul(a, b, N):
    out = [0] * (N + 1)
    for i, x in enumerate(a[:N + 1]):
        if x:
            for j in range(N + 1 - i):
                y = b[j]
                if y:
                    out[i + j] += x * y
    return out


def qpoch_inf(d, N):
    s = [0] * (N + 1); s[0] = 1
    for m in range(d, N + 1, d):
        for i in range(N, m - 1, -1):
            s[i] -= s[i - m]
    return s


def slater_sum(shift, odd, N):
    """sum_{n>=0} q^(2n^2 + shift*n) / (q;q)_{2n+odd}"""
    tot = [0] * (N + 1)
    term = [0] * (N + 1); term[0] = 1
    if odd:
        for i in range(1, N + 1):
            term[i] += term[i - 1]
    n = 0
    while 2 * n * n + shift * n <= N:
        s = 2 * n * n + shift * n
        for i in range(N + 1 - s):
            tot[i + s] += term[i]
        for k in (2 * n + 1 + odd, 2 * n + 2 + odd):
            for i in range(k, N + 1):
                term[i] += term[i - k]
        n += 1
    return tot


def theta(a, b, N):
    """sum_{k in Z} q^(a k^2 + b k)"""
    out = [0] * (N + 1)
    for k in range(-N - 2, N + 3):
        e = a * k * k + b * k
        if 0 <= e <= N:
            out[e] += 1
    return out


def lerch(a, b, N):
    """sum_{n in Z} q^(a n^2 + b n) / (1 - q^(2n+1)), expanded in |q|<1"""
    out = [0] * (N + 1)
    for n in range(-N - 2, N + 3):
        e = a * n * n + b * n
        k = 2 * n + 1
        if k > 0:
            x = e
            if x < 0:
                raise ValueError("negative power")
            while x <= N:
                out[x] += 1; x += k
        else:
            x = e - k
            if x < 0:
                raise ValueError("negative power")
            while x <= N:
                out[x] -= 1; x -= k
    return out


def part_a(N=1500):
    say("== PART A: R1, every step of the elementary proof checked to q^%d (exact integers) ==" % N)
    U = slater_sum(0, 1, N)                       # sum q^(2n^2)/(q;q)_{2n+1}
    E = slater_sum(0, 0, N)                       # Slater (39)
    O = slater_sum(2, 1, N)                       # Slater (38)
    J2 = qpoch_inf(2, N)
    AL = lerch(4, 1, N)
    say("  R1 as stated:   (q^2;q^2)_inf * sum q^(2n^2)/(q;q)_{2n+1} == sum_Z q^(4n^2+n)/(1-q^(2n+1)) :  %s" % (mul(J2, U, N) == AL))
    say("  step 1 (termwise):  sum q^(2n^2)/(q)_{2n+1} == sum q^(2n^2)/(q)_{2n} + q sum q^(2n^2+2n)/(q)_{2n+1} :  %s"
        % (U == [E[i] + (O[i - 1] if i else 0) for i in range(N + 1)]))
    say("  step 2a (Slater 39): (q^2;q^2)_inf * sum q^(2n^2)/(q)_{2n} == f(q^3,q^5) = sum_k q^(4k^2-k) :  %s" % (mul(J2, E, N) == theta(4, -1, N)))
    say("  step 2b (Slater 38): (q^2;q^2)_inf * sum q^(2n^2+2n)/(q)_{2n+1} == f(q,q^7) = sum_k q^(4k^2-3k) :  %s" % (mul(J2, O, N) == theta(4, -3, N)))
    say("  step 3 (lemma):     sum_Z q^(4n^2+5n+2)/(1-q^(2n+1)) == 0 :  %s" % (not any(lerch(4, 5, N - 2))))
    t3 = theta(4, -1, N); t1 = theta(4, -3, N)
    say("  conclusion:         sum_Z q^(4n^2+n)/(1-q^(2n+1)) == f(q^3,q^5) + q f(q,q^7) :  %s" % (AL == [t3[i] + (t1[i - 1] if i else 0) for i in range(N + 1)]))
    # closed form in x = q^(1/2):  U(x^2) = ( (1+x)(-x;x^2)_inf + (1-x)(x;x^2)_inf ) / 2
    M = 2 * N
    A = [0] * (M + 1); A[0] = 1
    for m in range(1, M + 1, 2):
        for i in range(M, m - 1, -1):
            A[i] += A[i - m]
    Am = [c * (-1) ** i for i, c in enumerate(A)]
    rhs = [(A[i] + (A[i - 1] if i else 0)) + (Am[i] - (Am[i - 1] if i else 0)) for i in range(M + 1)]
    ok = all(rhs[2 * i] == 2 * U[i] for i in range(N + 1)) and not any(rhs[1::2])
    say("  closed form:        sum q^(2n^2)/(q)_{2n+1} == ((1+q^(1/2))(-q^(1/2);q)_inf + (1-q^(1/2))(q^(1/2);q)_inf)/2 :  %s" % ok)
    say("  => the right-hand side of R1 is a degenerate Appell-Lerch sum (a sum of two theta functions);  the series is the Slater product (39)"
        "\n     plus q times the Slater product (38).  It is not a mock theta function and R1 is not a new identity.")


# ----------------------------------------------------------------------------------------------------------- PART B
def part_b(N=1500):
    say("\n== PART B: R4 against the literature (Dhar, Goswami, Li, arXiv:2606.27702, eq. (4.22)) ==")
    U = slater_sum(1, 0, N)                       # sum q^(2n^2+n)/(q;q)_{2n}
    mq = [0] * (N + 1); mq[0] = 1                 # (-q;q)_inf = 1/(q;q^2)_inf
    for m in range(1, N + 1):
        for i in range(N, m - 1, -1):
            mq[i] += mq[i - m]
    pt = [0] * (N + 1)
    n = 0
    while n * n <= N:
        pt[n * n] += (-1) ** n; n += 1
    say("  sum q^(2n^2+n)/(q;q)_{2n} == (1/(q;q^2)_inf) * sum_{n>=0} (-1)^n q^(n^2)   [their (4.22)] :  %s" % (U == mul(mq, pt, N)))
    q1 = qpoch_inf(1, N)
    say("  equivalently        == ((-q;q)_inf + (q;q)_inf)/2   [even part of Euler's identity at z = q] :  %s"
        % all(2 * U[i] == mq[i] + q1[i] for i in range(N + 1)))


# ----------------------------------------------------------------------------------------------------------- PART C
ALT = re.compile("|".join(re.escape(s[0]) for s in sorted(P.SYM, key=lambda s: -len(s[0]))))
IDX = {s[0]: i for i, s in enumerate(P.SYM)}
LINE = re.compile(r"(sum (?:\(-1\)\^n )?q\^\(.*?)\s+x \(")


def parse_desc(desc):
    sg = 1
    rest = desc[4:]
    if rest.startswith("(-1)^n "):
        sg = -1; rest = rest[7:]
    for key in sorted(P.EXPOS, key=len, reverse=True):
        if rest.startswith("q^(" + key + ") "):
            en = key; body = rest[len(key) + 5:]
            break
    else:
        raise ValueError(desc)
    num, den = (body.split(" / ") + [""])[:2] if " / " in body else (body, "")
    ev = [0] * 8
    for t in ALT.findall(num):
        ev[IDX[t]] += 1
    for t in ALT.findall(den):
        ev[IDX[t]] -= 1
    return (en, tuple(ev), sg)


def read_log(path):
    sec = None
    out = {"labelled": [], "partial": [], "eta": [], "residual": []}
    for line in open(path):
        if "labelled functions re-found" in line:
            sec = "labelled"; continue
        if "partial theta functions times a theta quotient" in line:
            sec = "partial"; continue
        if "eta-quotient multiples of labelled functions" in line:
            sec = "eta"; continue
        if line.lstrip().startswith("RESIDUAL:"):
            sec = "residual"; continue
        if line.startswith("== H3'"):
            sec = None
        m = LINE.search(line)
        if not m or sec is None:
            continue
        d = parse_desc(m.group(1).strip())
        if sec == "residual":
            k = re.match(r"\s+R(\d+)\s+\[(.*?)\]", line)
            out[sec].append((int(k.group(1)), k.group(2), d))
        elif sec == "labelled":
            lab = re.match(r"\s+\[(.*?)\s+class", line).group(1).strip()
            out[sec].append((lab, d))
        elif sec == "eta":
            lab = re.match(r"\s+\[same RHS as (.*?)\s+x \(", line).group(1).strip()
            out[sec].append(("eta-quotient x " + lab, d))
        else:
            out[sec].append(("partial theta", d))
    return out


def ser(d, N):
    en, ev, sg = d
    return P.series(P.EXPOS[en][0], P.EXPOS[en][1], ev, sg, N)


MSZ_EXTRA = [("2.8.9", "Slater 38", 1, (4, 4), "", "(q;q)_{2n+1}"),
             ("2.4.9", "Slater 9 = 84 (Jackson)", 1, (4, 2), "", "(q;q)_{2n+1}"),
             ("2.16.12", "Slater 85 (Starcher)", 1, (4, -2), "", "(q;q)_{2n}")]


def part_c():
    say("\n== PART C: reduction test for the residuals R1-R24 of %s ==" % LOG)
    log = read_log(LOG)
    say("  read from the log: %d residuals, %d labelled series, %d eta-quotient multiples, %d partial thetas"
        % (len(log["residual"]), len(log["labelled"]), len(log["eta"]), len(log["partial"])))
    K = P.K
    # --- grammar X and its periodic products
    vecs = P.vectors(8, 3)
    distinct = {}
    for size in (0, 1, 2, 3):
        for en, (al, be) in P.EXPOS.items():
            for e in vecs:
                if sum(abs(x) for x in e) != size:
                    continue
                for sg in (1, -1):
                    key = tuple(P.series(al, be, e, sg, K))
                    distinct.setdefault(key, (en, e, sg))
    say("  grammar X: %d distinct series   (%.0fs)" % (len(distinct), time.time() - T0))
    msz = {}                                          # series key -> survey label(s), and a way to expand it

    def addmsz(key, tag, expr):                       # two survey entries with the same series keep both labels
        if key in msz:
            if tag not in msz[key][0]:
                msz[key] = (msz[key][0] + " = " + tag, msz[key][1])
        else:
            msz[key] = (tag, expr)
    for lab, tier, attr, sg, (a, b), num, den in H.RAW:
        syms = tuple(H.parse(num, 1) + H.parse(den, -1))
        try:
            addmsz(tuple(H.gseries(sg, a, b, syms, K)), "MSZ %s [%s]" % (lab, attr), (sg, a, b, syms))
        except ZeroDivisionError:
            pass
    for lab, attr, sg, (a, b), num, den in MSZ_EXTRA:
        syms = tuple(H.parse(num, 1) + H.parse(den, -1))
        addmsz(tuple(H.gseries(sg, a, b, syms, K)), "MSZ %s [%s]" % (lab, attr), (sg, a, b, syms))

    known = {}                                        # series key -> dict(kind, name, f)
    def add(kind, nm, f):
        key = tuple(f(K))
        if key in known:
            return
        tag = msz.get(key)
        known[key] = {"kind": kind, "name": nm + (("  = " + tag[0]) if tag else ""), "f": f}
    for key, d in distinct.items():
        if R.stage1(ser(d, R.N))[0] == "P":
            add("product", P.describe(*d), lambda N, d=d: ser(d, N))
    npx = len(known)
    for key, (tag, expr) in msz.items():              # survey identities that are not Eulerian series of grammar X
        if key not in known and R.stage1(H.gseries(*expr, R.N))[0] == "P":
            known[key] = {"kind": "product", "name": H.show(*expr) + "  = " + tag, "f": (lambda N, expr=expr: H.gseries(*expr, N))}
    say("  periodic products: %d in grammar X + %d further identities of the survey   (%.0fs)" % (npx, len(known) - npx, time.time() - T0))
    for lab, d in log["labelled"]:
        add("labelled", lab, lambda N, d=d: ser(d, N))
    for lab, d in log["eta"]:
        add("eta-multiple", lab + ": " + P.describe(*d), lambda N, d=d: ser(d, N))
    for lab, d in log["partial"]:
        add("partial theta", P.describe(*d), lambda N, d=d: ser(d, N))
    cnt = {}
    for v in known.values():
        cnt[v["kind"]] = cnt.get(v["kind"], 0) + 1
    say("  known objects: %d  %s" % (len(known), cnt))

    NK, NV = 110, 600
    kser = {key: v["f"](NK) for key, v in known.items()}
    keydict = {}
    for key, s in kser.items():
        for k in P.strip_keys(s, 30):
            keydict.setdefault(k, key)
    rank = {"product": 0, "partial theta": 1, "labelled": 2, "eta-multiple": 3, "residual": 4}
    res = [(numb, tag, d, ser(d, NV)) for numb, tag, d in log["residual"]]
    rkey = {}
    for numb, tag, d, U in res:
        for k in P.strip_keys(U[:NK], 30):
            rkey.setdefault(k, numb)
    rser = {numb: U for numb, tag, d, U in res}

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

    def search(numb, U, second):
        """second = None: both pieces known;  second = 'residual': the second piece is another residual"""
        best = None
        for k1, s1 in kser.items():
            for s in range(0, 4):
                for c in (1, -1, 2, -2, Fraction(1, 2), Fraction(-1, 2)):
                    D = [2 * U[i] - (int(2 * c) * s1[i - s] if i >= s else 0) for i in range(NK)]
                    for k in P.strip_keys(D, 30):
                        if second is None and k in keydict:
                            k2 = keydict[k]
                            r = exact(U, c, s, known[k1]["f"](NV), known[k2]["f"](NV))
                            if r:
                                cand = (rank[known[k1]["kind"]] + rank[known[k2]["kind"]], s + abs(r[1]), abs(c) + abs(r[0]), c, s, k1, r, k2)
                                if best is None or cand[:3] < best[:3]:
                                    best = cand
                            break
                        if second == "residual" and k in rkey and rkey[k] != numb:
                            r = exact(U, c, s, known[k1]["f"](NV), rser[rkey[k]])
                            if r:
                                cand = (rank[known[k1]["kind"]], s + abs(r[1]), abs(c) + abs(r[0]), c, s, k1, r, rkey[k])
                                if best is None or cand[:3] < best[:3]:
                                    best = cand
                            break
        return best

    status = {}
    for numb, tag, d, U in res:
        b = search(numb, U, None)
        if b:
            _, _, _, c, s, k1, (c2, s2, c0), k2 = b
            status[numb] = ("reduced", "+".join(sorted((known[k1]["kind"], known[k2]["kind"]))))
            say("  R%-2d REDUCED   %s\n        = %s[%s]\n          + %s[%s]%s      (exact to q^%d)"
                % (numb, P.describe(*d), term(c, s), known[k1]["name"], term(c2, s2), known[k2]["name"], ("  + (%s)" % c0) if c0 else "", NV))
    say("")
    for numb, tag, d, U in res:
        if numb in status:
            continue
        b = search(numb, U, "residual")
        if b:
            _, _, _, c, s, k1, (c2, s2, c0), other = b
            status[numb] = ("linked", "R%d" % other)
            say("  R%-2d LINKED    %s\n        = %s[%s]\n          + %sR%d%s      (exact to q^%d)   -- one object together with R%d, modulo a known %s"
                % (numb, P.describe(*d), term(c, s), known[k1]["name"], term(c2, s2), other, ("  + (%s)" % c0) if c0 else "", NV, other, known[k1]["kind"]))
    for numb, tag, d, U in res:
        if numb not in status:
            status[numb] = ("open", tag)
            say("  R%-2d no two-term relation to known objects or to another residual:  %s   [%s]" % (numb, P.describe(*d), tag))

    # --- span test for everything not reduced:  is U a combination of  q^s K (K known, s = 0,1,2)  and constants ?
    PR = (1 << 61) - 1
    gens = [("1", [1])]
    for key, v in known.items():
        for s in range(0, 3):
            gens.append((("q^%d " % s if s else "") + "[" + v["name"] + "]", (key, s)))
    NS = int(1.5 * len(gens)) + 100
    say("\n  span test: %d generators (known objects times 1, q, q^2, and the constant), %d coefficients   (%.0fs)" % (len(gens), NS + 1, time.time() - T0))
    full = {key: v["f"](NS) for key, v in known.items()}
    basis = []
    for gn, spec in gens:
        if gn == "1":
            v = [1] + [0] * NS
        else:
            key, s = spec
            v = ([0] * s + full[key])[:NS + 1]
        v = [x % PR for x in v]
        for piv, bv in basis:
            f = v[piv]
            if f:
                v = [(x - f * y) % PR for x, y in zip(v, bv)]
        piv = next((i for i, x in enumerate(v) if x), None)
        if piv is None:
            continue
        inv = pow(v[piv], PR - 2, PR)
        basis.append((piv, [x * inv % PR for x in v]))
    say("  rank of the generators: %d   (%.0fs)" % (len(basis), time.time() - T0))
    for numb, tag, d, U in res:
        if status[numb][0] == "reduced":
            continue
        v = [x % PR for x in ser(d, NS)]
        for piv, bv in basis:
            f = v[piv]
            if f:
                v = [(x - f * y) % PR for x, y in zip(v, bv)]
        inspan = not any(v)
        status[numb] = status[numb] + (inspan,)
        say("  R%-2d %s the span of the known objects" % (numb, "LIES IN" if inspan else "is NOT in"))
    say("\n  SUMMARY of R1-R24:")
    red = [n for n, v in status.items() if v[0] == "reduced"]
    lnk = [n for n, v in status.items() if v[0] == "linked"]
    opn = [n for n, v in status.items() if v[0] == "open"]
    kinds = {}
    for n in red:
        kinds[status[n][1]] = kinds.get(status[n][1], 0) + 1
    say("    reduced to two known objects (exact to q^%d): %d  %s   -> R%s" % (NV, len(red), kinds, ", R".join(map(str, red))))
    say("    linked to another residual modulo a known object: %d   -> R%s" % (len(lnk), ", R".join(map(str, lnk)) if lnk else "-"))
    say("    no relation found: %d   -> R%s" % (len(opn), ", R".join(map(str, opn)) if opn else "-"))
    say("    (%.0fs)" % (time.time() - T0))
    return status, rser, {numb: P.describe(*d) for numb, tag, d, U in res}


# ----------------------------------------------------------------------------------------------------------- PART D
def pinf(sign, c, d, N):
    """prod_{k>=0} (1 - sign * q^(c + d k))"""
    s = [0] * (N + 1); s[0] = 1
    for m in range(c, N + 1, d):
        for i in range(N, m - 1, -1):
            s[i] -= sign * s[i - m]
    return s


def f_abc(a, b, c, sx, ex, sy, ey, N):
    """f_{a,b,c}(sx q^ex, sy q^ey; q) = (sum_{r,s>=0} - sum_{r,s<0}) (-1)^(r+s) x^r y^s q^(a C(r,2) + b r s + c C(s,2)),  to q^N"""
    out = [0] * (N + 1)
    B = 2 * int((2 * N) ** 0.5) + 40
    for r in range(-B, B):
        for s in range(-B, B):
            if (r >= 0) != (s >= 0):
                continue
            e = a * r * (r - 1) // 2 + b * r * s + c * s * (s - 1) // 2 + ex * r + ey * s
            if 0 <= e <= N:
                sg = (1 if r >= 0 else -1) * (-1) ** (r + s) * (sx if r & 1 else 1) * (sy if s & 1 else 1)
                out[e] += sg
            elif e < 0:
                raise ValueError("negative power")
    return out


def f_formal(a, b, c, d, N):
    """f_{a,b,c}(q^d y, y; q) with y a formal variable: {(power of q, power of y): coefficient}, all terms with power of q <= N"""
    out = {}
    B = 2 * int((2 * N) ** 0.5) + 40
    for r in range(-B, B):
        for s in range(-B, B):
            if (r >= 0) != (s >= 0):
                continue
            e = a * r * (r - 1) // 2 + b * r * s + c * s * (s - 1) // 2 + d * r
            if e <= N:
                k = (e, r + s)
                out[k] = out.get(k, 0) + (1 if r >= 0 else -1) * (-1) ** (r + s)
    return {k: v for k, v in out.items() if v}


def part_d(status, rser, desc, N=600):
    say("\n== PART D: the residuals PART C leaves over (R5, R14, R16-R24), every step checked exactly to q^%d ==" % N)

    def S(sg, a, b, num, den=""):
        return H.gseries(sg, a, b, tuple(H.parse(num, 1) + H.parse(den, -1)), N)

    def neg(v):
        return [c if i % 2 == 0 else -c for i, c in enumerate(v)]

    def dil(v):
        out = [0] * (N + 1)
        for i in range(N // 2 + 1):
            out[2 * i] = v[i]
        return out

    def sh(v, k=1):
        return ([0] * k + list(v))[:N + 1]

    def plus(u, v):
        return [x + y for x, y in zip(u, v)]

    def minus(u, v):
        return [x - y for x, y in zip(u, v)]

    def sparse(pairs):
        out = [0] * (N + 1)
        for e, c in pairs:
            if 0 <= e <= N:
                out[e] += c
        return out

    oks = []

    def chk(text, cond):
        oks.append(bool(cond))
        say("    %-5s  %s" % ("True" if cond else "FALSE", text))

    Rs = {k: list(v[:N + 1]) for k, v in rser.items()}
    q1, q2 = pinf(1, 1, 1, N), pinf(1, 2, 2, N)
    mq1, mq12 = pinf(-1, 1, 1, N), pinf(-1, 1, 2, N)
    M = int((2 * N) ** 0.5) + 5

    say("  R5")
    chk("R5 == R4 with q -> -q   (R4 = ((-q;q)_inf + (q;q)_inf)/2, PART B)", Rs[5] == neg(Rs[4]))

    say("  R14, R16")
    U14 = S(1, 2, 0, "(-q;q)_n^2", "(q;q)_{2n}")
    chk("R14 of the log is  sum q^(n^2) (-q;q)_n^2 / (q;q)_{2n}", U14 == Rs[14])
    A = [0] * (N + 1)
    n = 0
    while (3 * n * n + n) // 2 <= N:
        for m in range(n + 1):
            e = 2 * n * n + n - m * (m + 1) // 2
            if e <= N:
                A[e] += 1
            if e + 6 * n + 6 <= N:
                A[e + 6 * n + 6] -= 1
        n += 1
    chk("(q;q)_inf R14 == sum_{n>=0} sum_{m=0}^{n} (1 - q^(6n+6)) q^(2n^2+n-m(m+1)/2)   [Andrews 2012 (1.11), as quoted by Mortenson-Sahu (2.12)]",
        mul(q1, U14, N) == A)
    chk("        ... == f_{4,4,3}(-q^3,-q^2;q)   [Mortenson-Sahu (2.15)]", A == f_abc(4, 4, 3, -1, 3, -1, 2, N))
    chk("        ... == f_{3,5,3}(-q^3,-q^2;q)   [the form printed by the probe]", A == f_abc(3, 5, 3, -1, 3, -1, 2, N))
    NF = 300
    pairs = [(1, 3), (3, 5), (1, 5), (2, 4), (3, 7), (2, 6), (1, 7), (5, 7), (4, 6), (3, 9), (5, 9), (3, 1), (5, 3), (7, 3)]
    good = all(f_formal(a, b, a, (b - a) // 2, NF) == f_formal((a + b) // 2, (a + b) // 2, a, (b - a) // 2, NF) for a, b in pairs)
    chk("folding lemma  f_{a,b,a}(q^d y, y; q) == f_{m,m,a}(q^d y, y; q),  m = (a+b)/2, d = (b-a)/2,  y a formal variable,"
        "\n           for (a,b) in %s, to q^%d" % (pairs, NF), good)
    Pp = S(1, 2, 0, "(-q;q)_n^2", "(q;q)_{2n+1}")
    chk("(q;q)_inf sum q^(n^2) (-q;q)_n^2/(q;q)_{2n+1} == f(q,q^2) = sum_{k in Z} q^(k(3k-1)/2)   [survey (2.3.4)]",
        mul(q1, Pp, N) == sparse((k * (3 * k - 1) // 2, 1) for k in range(-M, M + 1)))
    U16 = S(1, 2, 4, "(-q;q)_n^2", "(q;q)_{2n+1}")
    chk("R16 of the log is  sum q^(n^2+2n) (-q;q)_n^2 / (q;q)_{2n+1}", U16 == Rs[16])
    chk("R14 == [that product] - q R16   (termwise: 1/(q;q)_{2n} = (1 - q^(2n+1))/(q;q)_{2n+1})", U14 == minus(Pp, sh(U16)))
    chk("(q;q)_inf R16 == (1/2) f_{3,2,1}(-q^4,q^2;q)   [the probe's form: numerical only, NOT proved here]",
        [2 * x for x in mul(q1, U16, N)] == f_abc(3, 2, 1, -1, 4, 1, 2, N))

    say("  R23, R17")
    chk("(q;q)_inf R23 == sum_{n>=0} (-1)^n q^(n(n+1)/2)   [Heine (III.2) with a, b -> infinity, c = q, z = q^2]",
        mul(q1, Rs[23], N) == sparse((k * (k + 1) // 2, (-1) ** k) for k in range(0, 2 * M)))
    chk("R17 == R23 with q -> q^2", Rs[17] == dil(Rs[23]))

    say("  R18, R24")
    G0 = S(1, 1, 1, "(-1;q)_n", "(q;q)_n^2")
    G1 = S(1, 1, 3, "(-1;q)_n", "(q;q)_n^2")
    chk("2 R18 == G0 + G1,  G_i = sum (-1;q)_n q^(n(n+1)/2 + i n)/(q;q)_n^2   (termwise: (-q;q)_n = (-1;q)_n (1 + q^n)/2)",
        [2 * x for x in Rs[18]] == plus(G0, G1))
    chk("(q;q)_inf G0 == (-q;q)_inf   [q-Gauss sum]", mul(q1, G0, N) == mq1)
    L = S(-1, 0, 2, "(-1;q)_n")
    chk("(q;q)_inf G1 == (-q;q)_inf * sum_n (-1;q)_n (-q)^n   [Heine (III.2): a -> infinity, b = -1, c = q, z = -q^2]",
        mul(q1, G1, N) == mul(mq1, L, N))
    Mm = S(-1, 0, 2, "(-q;q)_n")
    chk("sum_n (-1;q)_n (-q)^n == 1 - 2q sum_n (-q;q)_n (-q)^n   (termwise)", L == minus([1] + [0] * N, [2 * x for x in sh(Mm)]))
    chk("sum_n (-q;q)_n (-q)^n == sum_{n>=0} q^(n(3n+5)/2) (1 - q^(n+1))   [Rogers-Fine: a = -1, b -> 0, t = -q]",
        Mm == sparse([(k * (3 * k + 5) // 2, 1) for k in range(0, M)] + [(k * (3 * k + 5) // 2 + k + 1, -1) for k in range(0, M)]))
    F18 = sparse([(0, 1)] + [(k * (3 * k - 1) // 2, -1) for k in range(1, M)] + [(k * (3 * k + 1) // 2, 1) for k in range(1, M)])
    chk("=> (q;q)_inf R18 == (-q;q)_inf * (1 - sum_{m>=1} q^(m(3m-1)/2) (1 - q^m))", mul(q1, Rs[18], N) == mul(mq1, F18, N))
    chk("R24 == R18 with q -> q^2", Rs[24] == dil(Rs[18]))

    say("  R21, R22, R19, R20")
    L2 = S(-1, 0, 2, "(-q;q^2)_n")
    chk("(q^2;q^2)_inf R21 == (-q;q^2)_inf * sum_n (-q;q^2)_n (-q)^n   [Heine (III.2), base q^2: a -> infinity, b = -q, c = q^2, z = -q^3]",
        mul(q2, Rs[21], N) == mul(mq12, L2, N))
    chk("sum_n (-q;q^2)_n (-q)^n == sum_{n>=0} q^(3n^2+2n) (1 - q^(2n+1))   [Rogers-Fine, base q^2: a = -1/q, b -> 0, t = -q]",
        L2 == sparse([(3 * k * k + 2 * k, 1) for k in range(0, M)] + [(3 * k * k + 4 * k + 1, -1) for k in range(0, M)]))
    chk("R22 == R21 with q -> -q", Rs[22] == neg(Rs[21]))
    G = S(1, 2, 0, "(-q;q^2)_n", "(q^2;q^2)_n^2")
    chk("(q^2;q^2)_inf sum q^(n^2) (-q;q^2)_n/(q^2;q^2)_n^2 == (-q;q^2)_inf   [q-Gauss sum]", mul(q2, G, N) == mq12)
    chk("R19 == [that product] + q R21   (termwise: (-q;q^2)_{n+1} = (-q;q^2)_n (1 + q^(2n+1)))", Rs[19] == plus(G, sh(Rs[21])))
    chk("R20 == R19 with q -> -q", Rs[20] == neg(Rs[19]))

    say("  the identities 'series = eta-quotient x third order function' that PART C uses for R12, R13, R15")
    E12 = S(1, 2, 2, "(-q;q^2)_n", "(q;q)_{2n}")
    chk("(q;q^2)_inf sum q^(n^2+n) (-q;q^2)_n/(q;q)_{2n} == (-q^2;q^2)_inf phi(-q),  phi(q) = sum q^(n^2)/(-q^2;q^2)_n   [Dhar-Goswami-Li (4.23)]",
        mul(pinf(1, 1, 2, N), E12, N) == mul(pinf(-1, 2, 2, N), S(-1, 2, 0, "", "(-q^2;q^2)_n"), N))
    chk("the series used for R13 is the previous one with q -> -q", S(1, 2, 2, "(q;q^2)_n", "(-q;q^2)_n (q^2;q^2)_n") == neg(E12))
    E15 = S(-1, 2, 4, "(-q;q^2)_n", "(q^2;q^2)_n (-q^2;q^2)_n")
    W = S(1, 0, 2, "(-q;q^2)_n")
    chk("(-q^2;q^2)_inf sum (-1)^n q^(n^2+2n) (-q;q^2)_n/(q^4;q^4)_n == (q;q^2)_inf sum_k q^k (-q;q^2)_k"
        "\n           [Heine (III.1), base q^2: a -> infinity, b = -q, c = -q^2, z = q^3; then Euler's sum 1/(t;q^2)_inf and a geometric series]",
        mul(pinf(-1, 2, 2, N), E15, N) == mul(pinf(1, 1, 2, N), W, N))
    chk("sum_k q^k (-q;q^2)_k == nu(-q),  nu(q) = sum q^(n^2+n)/(-q;q^2)_{n+1}   [second representation of nu: arXiv:1709.03213, Theorem 2, eq. (9) at z = 1, then q -> -q]",
        W == S(1, 2, 2, "", "(q;q^2)_{n+1}"))

    say("\n  all %d checks of PART D true: %s" % (len(oks), all(oks)))
    how = {5: "R4 with q -> -q (PART D)",
           14: "Andrews 2012 (1.11); f_{3,5,3} form = f_{4,4,3} form by the folding lemma (PART D)",
           16: "(f(q,q^2)/(q;q)_inf - R14)/q, termwise (PART D)",
           17: "R23 with q -> q^2 (PART D)",
           18: "product x false theta: Heine + Rogers-Fine (PART D)",
           19: "q-Gauss product + q R21, termwise (PART D)",
           20: "R19 with q -> -q (PART D)",
           21: "product x false theta: Heine + Rogers-Fine (PART D)",
           22: "R21 with q -> -q (PART D)",
           23: "product x partial theta: Heine (PART D)",
           24: "R18 with q -> q^2 (PART D)"}
    say("\n  FINAL STATUS of the 24 residuals:")
    for numb in sorted(desc):
        if status[numb][0] == "reduced":
            w = "two-term combination of known objects: %s (PART C)" % status[numb][1]
        else:
            w = how.get(numb, "OPEN")
        say("    R%-2d  %-78s %s" % (numb, desc[numb], w))
    nopen = sum(1 for numb in desc if status[numb][0] != "reduced" and numb not in how)
    say("  residuals with no reduction or proof path: %d of %d" % (nopen, len(desc)))


if __name__ == "__main__":
    part_a()
    part_b()
    st, rs, ds = part_c()
    part_d(st, rs, ds)
    say("\n  total %.0fs" % (time.time() - T0))
