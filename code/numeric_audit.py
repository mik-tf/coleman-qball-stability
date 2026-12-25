"""Audit of the decimal numbers published in paper.md.

Usage: python3 numeric_audit.py <paper.md> <dir with brackets.txt, sweep_*.txt, thinwall.txt> [root ...]

Roots of the turning point and absolute stability equations are recomputed with
the shooting solver of mpcheck.py (no code shared with the C certificate), and
the thin-wall estimate (5.9) to (5.12) and the trial function inequality are
recomputed directly from the formulas in the paper. A check, not a proof.
"""
import re, sys
from mpmath import mp
import mpcheck

mp.dps = 60
F = mp.mpf
hx = lambda s: F(float.fromhex(s))
IV = r"\[(-?0x[^,\]]+),(-?0x[^\]]+)\]"
tests = bad = 0


def ok(cond, what):
    global tests, bad
    tests += 1
    if not cond:
        bad += 1
    print("ok  " if cond else "FAIL", what, flush=True)


def table(paper, label):
    """rows of the pipe table whose caption carries \\label{label}"""
    lines = paper.split("\n")
    i = next(k for k, l in enumerate(lines) if "\\label{%s}" % label in l and l.startswith("Table:"))
    # the caption stands either before or after its table
    step, k = (1, i + 2) if lines[i + 2].startswith("|") else (-1, i - 2)
    rows = []
    while 0 <= k < len(lines) and lines[k].startswith("|"):
        rows.append([c.strip() for c in lines[k].strip("|").split("|")])
        k += step
    return rows[::step][2:]


def pair(s):
    a, b = re.search(r"\[([0-9.]+), ([0-9.]+)\]", s).groups()
    return F(a), F(b)


def gam(s):
    return None if "infty" in s else F(s.strip("$ "))


def brackets(d):
    out = {}
    for l in open(d + "/brackets.txt"):
        w = l.split()
        if len(w) < 3 or w[1] not in ("crit", "abs"):
            continue
        n, m = map(int, w[2][6:].split("/"))
        g = F(n) / m if m else None
        om = re.search("omega=" + IV, l)
        out[w[1], g] = (re.search("mu=" + IV, l).groups(), om.groups() if om else None)
    return out


def func(kind, g, mu):
    q = mpcheck.quant(mp.nstr(mu, 40))
    if kind == "crit":
        a = mu * q["P1"] - q["P"] / 2
        return a if g is None else 2 * (g - mu) * a - mu * q["P"]
    w = mp.sqrt(1 - mu / g) if g else 1
    return (1 + w) * mu * q["B"] / (3 * q["P"]) - 1


def root(kind, g, lo, hi):
    """secant iteration from the certified bracket; returns (root, last step)"""
    x0, x1 = lo, hi
    f0, f1 = func(kind, g, x0), func(kind, g, x1)
    ok(f0 < 0 < f1, "%s gamma=%s sign change on the certified bracket" % (kind, g and mp.nstr(g, 4)))
    for _ in range(2):
        x2 = x1 - f1 * (x1 - x0) / (f1 - f0)
        x0, f0 = x1, f1
        x1, f1 = x2, func(kind, g, x2)
    x2 = x1 - f1 * (x1 - x0) / (f1 - f0)
    return x2, abs(x2 - x1)


def omega(g, mu):
    return mp.sqrt(1 - mu / g)


def tables(paper, br):
    for label, kind, n in (("tab.main", "crit", 9), ("tab.abs", "abs", 9)):
        rows = table(paper, label)
        ok(len(rows) == n, "%s has %d rows" % (label, len(rows)))
        for row in rows:
            g = gam(row[0])
            mu, om = br[kind, g]
            a, b = pair(row[1])
            ok(a <= hx(mu[0]) and hx(mu[1]) <= b, "%s %s mu [%s] contains the certified bracket" % (label, row[0], row[1]))
            if g:
                a, b = pair(row[2])
                lo, hi = omega(g, hx(mu[1])), omega(g, hx(mu[0]))
                ok(a <= hx(om[0]) <= lo and hi <= hx(om[1]) <= b, "%s %s omega %s contains the certified bracket" % (label, row[0], row[2]))
    rows = table(paper, "tab.hex")
    for row in rows:
        kind = "abs" if "abs" in row[0] else "crit"
        om = br[kind, gam(row[1])][1]
        ok((row[2].strip("`"), row[3].strip("`")) == om, "tab.hex %s gamma=%s equals brackets.txt" % (kind, row[1]))
    ok(len(rows) == 6, "tab.hex has 6 rows")


def sweep(paper, d):
    rows = table(paper, "tab.sweep")
    ok(len(rows) == 3, "tab.sweep has 3 rows")
    total = 0
    for row, f in zip(rows, ("sweep_1.txt", "sweep_2.txt", "sweep_3.txt")):
        lines = [l for l in open(d + "/" + f)]
        box = [l for l in lines if l.startswith("box ")]
        total += len(box)
        ok(int(row[1]) == len(box), "%s boxes %s, counted %d" % (f, row[1], len(box)))
        cnt = [sum(1 for l in box if l.split()[4] == c) for c in "ABC"]
        ok([int(x) for x in row[2].split(",")] == cnt, "%s A, B, C counts %s, counted %s" % (f, row[2], cnt))
        ex = dict(re.findall(r"(lam1|K|rad)=(0x\S+)", lines[-1].split(" exact ")[1]))
        num = lambda s: F(s.strip("$ ").replace("\\cdot10^{", "e").replace("}", ""))
        ok(num(row[3]) <= hx(ex["lam1"]), "%s lambda_1 lower bound %s <= %s" % (f, row[3], mp.nstr(hx(ex["lam1"]), 12)))
        ok(num(row[5]) >= hx(ex["K"]), "%s K upper bound %s >= %s" % (f, row[5], mp.nstr(hx(ex["K"]), 12)))
        ok(num(row[4]) >= hx(ex["rad"]), "%s radius upper bound %s >= %s" % (f, row[4], mp.nstr(hx(ex["rad"]), 12)))
    ok(total == 15672 and "15672" in paper, "total number of boxes %d" % total)


def extreme_l(d):
    """ell(c) of (4.5) on every box; A0 is bounded by the largest h(0) on a grid
    of the sweep range (shooting solver) plus 0.05, which is not a certified bound"""
    worst = margin = None
    for f, grid in (("sweep_1.txt", ("0.0", "0.1", "0.2", "0.3", "0.4")),
                    ("sweep_2.txt", ("0.4", "0.5", "0.6", "0.7")),
                    ("sweep_3.txt", ("0.7", "0.71"))):
        A0 = float(max(mpcheck.quant(m)["h0"] for m in grid)) + 0.05
        top = 0
        for l in open(d + "/" + f):
            if not l.startswith("box "):
                continue
            lam = float(re.search(r" lam1=(\S+)", l).group(1))
            rad = float(re.search(r" rad=(\S+)", l).group(1))
            hi = float.fromhex(re.search(r"box \d+ \[[^,]+,([^\]]+)\]", l).group(1))
            c = rad / 2 ** 0.5
            ell = max(12 * A0, 20 * hi * A0 ** 3) * c + (6 + 30 * hi * A0 ** 2) * c ** 2 + 20 * hi * A0 * c ** 3 + 5 * hi * c ** 4
            top = max(top, ell)
            margin = min(margin if margin is not None else 1e9, lam - ell)
        print("     %s: A0 <= %.4f, largest ell(c) %.3e" % (f, A0, top))
        worst = max(worst or 0, top)
    ok(worst < 1e-3, "ell(c) < 1e-3 on every box (largest estimate %.3e)" % worst)
    ok(margin > 0, "ell(c) < lambda on every box (smallest lambda - ell %.3e)" % margin)


def thin_value(e):
    """right side of (5.9) with the bounds (5.10) to (5.12) at one eps"""
    mu = F(3) / 4 - e
    E0 = e * (F(3) / 2 + e) / 2
    u0lo, u0hi = F(3) / 2 - mp.sqrt(3 * e), F(3) / 2 + e
    W = lambda g: g * g * ((F(3) / 2 - g * g) ** 2 / 3 - e) / 2
    g0 = mp.sqrt(u0hi)
    sig = mp.quad(lambda g: mp.sqrt(max(2 * W(g) + 2 * E0, 0)), [0, 1, g0])
    M = max(mp.sqrt(u) * abs(u * u - 2 * u + mu) for u in [F("1.1") + (u0hi - F("1.1")) * k / 400 for k in range(401)])
    tau = M * M / 9 + E0 / 2
    root_ = lambda v: mp.sqrt(max((F(3) / 2 - v) ** 2 / 3 - e, 0))
    s1, ss = F(1) / 8, F(35) / 32
    sp = mp.quad(lambda v: root_(v), [s1, u0lo]) / 2
    D = lambda s: mp.quad(lambda v: 1 / (2 * v * root_(v)), [s, ss], maxdegree=4)
    r = 2 * sp / E0 - D(s1)
    cube = mp.quad(lambda s: (1 + D(s) / r) ** 3, [0, s1, ss], maxdegree=4)
    X = F(3) / 4 * ss ** 2 * r / ((u0hi - ss) + cube)
    return 2 * e * X / sig * (1 - 40 * tau / (9 * sig)) - 80 * e / 9


def trial_min(n=600):
    """min of (L phi - 9/20 phi)/(power of g) over the two regions, eps and E corners and samples"""
    best = F(10)
    cut = F(21) / 32
    for e in [F("0.019") * k / 4 for k in range(5)]:
        mu = F(3) / 4 - e
        E0 = e * (F(3) / 2 + e) / 2
        for k in range(n + 1):
            for side in (0, 1):
                u = cut * k / n if side == 0 else cut + (F(3) / 2 + e - cut) * k / n
                g = mp.sqrt(u)
                W = u * ((F(3) / 2 - u) ** 2 / 3 - e) / 2
                W1 = mu * g - 2 * g ** 3 + g ** 5
                W2 = mu - 6 * u + 5 * u * u
                # Phi, Phi', Phi'' divided by g^(1/2) (side 0) or by 1 (side 1), analytic
                if side == 0:
                    if u == 0:
                        continue
                    q, qu, quu = 58 - 60 * u - 41 * u * u, -60 - 82 * u, F(-82)
                    q1, q2 = 2 * g * qu, 2 * qu + 4 * u * quu
                    P0, P1, P2 = q, q / (2 * g) + q1, -q / (4 * u) + q1 / g + q2
                else:
                    x = u - 1
                    P0 = 50 + 60 * x - 60 * x * x
                    pu, puu = 60 - 120 * x, F(-120)
                    P1, P2 = 2 * g * pu, 2 * pu + 4 * u * puu
                for E in (0, E0):
                    val = -2 * (W + E) * P2 - W1 * P1 + (W2 - F(9) / 20) * P0
                    best = min(best, val)
    return best


def thin(paper, d):
    lines = open(d + "/thinwall.txt").read().split("\n")
    cells = [re.search(r"cell \[(\S+),(\S+)\].*2epsN'/N>=\S+ \[(\S+)\]", l).groups() for l in lines if l.startswith("cell ")]
    ok(len(cells) == 19, "19 thin-wall cells")
    ok(all(hx(cells[i + 1][0]) <= hx(cells[i][1]) for i in range(18)) and hx(cells[0][0]) == 0 and hx(cells[-1][1]) >= F("0.019"),
       "cells cover (0, 0.019] without gaps")
    bounds = [hx(c[2]) for c in cells]
    ok(F("2.200") <= bounds[0], "first cell bound %s >= 2.200" % mp.nstr(bounds[0], 8))
    ok(F("1.186") <= min(bounds), "smallest cell bound %s >= 1.186" % mp.nstr(min(bounds), 8))
    old = mp.dps
    mp.dps = 30
    for i, (a, b, c) in enumerate(cells):
        lo, hi = max(hx(a), F("1e-6")), min(hx(b), F("0.019"))
        v = [thin_value(e) for e in (lo, (lo + hi) / 2, hi)]
        ok(hx(c) <= min(v), "cell %d certified %s <= formula (5.9) at its ends and middle %s" % (i, mp.nstr(hx(c), 8), mp.nstr(min(v), 10)))
    mg = trial_min()
    ok(mg >= F("0.418"), "trial function minimum on a grid %s >= 0.418" % mp.nstr(mg, 8))
    mp.dps = old


def constants(paper, br, roots):
    have = lambda s: ok(s in paper, "paper contains %s" % s)
    for s in ("0.1021811", "0.1188818", "0.917328", "0.2189411", "0.2486833", "0.817570", "0.02554529971",
              "0.02554530348", "0.872410338", "0.872410340", "0.941473853", "0.941473862"):
        have(s)
    inf, lowg = None, F(3) / 4
    ok(F("0.1021811") < hx(br["crit", inf][0][0]), "0.1021811 below the gamma=infinity turning bracket")
    ok(hx(br["crit", lowg][0][1]) < F("0.1188818"), "0.1188818 above the gamma=3/4 turning bracket")
    ok(F("0.917328") < hx(br["crit", lowg][1][0]), "0.917328 below omega_c at gamma=3/4")
    ok(F("0.2189411") < hx(br["abs", inf][0][0]), "0.2189411 below the gamma=infinity absolute bracket")
    ok(hx(br["abs", lowg][0][1]) < F("0.2486833"), "0.2486833 above the gamma=3/4 absolute bracket")
    ok(F("0.817570") < hx(br["abs", lowg][1][0]), "0.817570 below omega_abs at gamma=3/4")
    mu0 = br["crit", inf][0]
    ok(F("0.02554529971") <= hx(mu0[0]) / 4 and hx(mu0[1]) / 4 <= F("0.02554530348"), "cor.nls interval contains mu0/4")
    for kind, s in (("abs", ("0.872410338", "0.872410340")), ("crit", ("0.941473853", "0.941473862"))):
        om = br[kind, F(1)][1]
        ok(F(s[0]) <= hx(om[0]) and hx(om[1]) <= F(s[1]), "gamma=1 %s interval %s" % (kind, s))
    ok(F("0.749") <= F("0.75"), "spectral bound 0.749 below 3/4")
    ok(F("0.75") - F("0.7311") == F("0.0189") or abs(F("0.75") - F("0.7311") - F("0.0189")) < F("1e-50"), "0.75 - 0.7311 = 0.0189")


def independent(br, only):
    mp.dps = 60
    res = {}
    for (kind, g), (mu, om) in br.items():
        if only and not any(r == "%s:%s" % (kind, mp.nstr(g, 4) if g else "inf") for r in only):
            continue
        r, step = root(kind, g, hx(mu[0]), hx(mu[1]))
        res[kind, g] = r
        name = "%s gamma=%s" % (kind, mp.nstr(g, 4) if g else "inf")
        ok(hx(mu[0]) < r < hx(mu[1]) and step < F("1e-20"),
           "%s root mu=%s%s (last step %s)" % (name, mp.nstr(r, 30), " omega=" + mp.nstr(omega(g, r), 30) if g else "", mp.nstr(step, 2)))
    return res


def published_contains_roots(paper, res):
    for label, kind in (("tab.main", "crit"), ("tab.abs", "abs")):
        for row in table(paper, label):
            g = gam(row[0])
            r = res.get((kind, g))
            if r is None:
                continue
            a, b = pair(row[1])
            ok(a < r < b, "%s %s published mu interval holds the recomputed root" % (label, row[0]))
            if g:
                a, b = pair(row[2])
                ok(a < omega(g, r) < b, "%s %s published omega interval holds the recomputed root" % (label, row[0]))
    if ("crit", None) in res:
        r = res["crit", None]
        ok(F("0.02554529971") < r / 4 < F("0.02554530348"), "cor.nls nu* = %s" % mp.nstr(r / 4, 30))


def main():
    paper = open(sys.argv[1]).read()
    d = sys.argv[2]
    br = brackets(d)
    ok(len(br) == 18, "18 brackets read")
    tables(paper, br)
    sweep(paper, d)
    extreme_l(d)
    constants(paper, br, None)
    p0 = mpcheck.quant("0.0")["P"]
    ok(mp.nstr(p0, 20).startswith("0.7518977"), "P(0) = %s" % mp.nstr(p0, 30))
    thin(paper, d)
    res = independent(br, sys.argv[3:])
    published_contains_roots(paper, res)
    print("numeric audit: %d checks, %d failures" % (tests, bad))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
