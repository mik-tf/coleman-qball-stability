#!/usr/bin/env python3
"""Independent check of the interval certificate.  Usage: python3 mpcheck.py <results dir> [group ...]
Groups: points bracketsC bracketsA sweep thinwall spectrum.   No number is shared with the C code: the
profile h, p = dh/dmu and q = d2h/dmu2 are found by single shooting from r = 0 with Taylor series of
order 44 in 260-bit fixed point; the final algebra, hexadecimal comparison and constants use mpmath."""
import sys, re, math, random
from functools import lru_cache
import mpmath as mp
mp.mp.dps = 60
W, ORD = 260, 44
ONE = 1 << W
def fx(x): return int(mp.nint(mp.mpf(x) * ONE))
def un(n): return mp.mpf(n) / ONE
def conv(a, b, k): return sum(map(int.__mul__, a[:k+1], b[k::-1])) >> W
def pint(a, H):                      # integral over [0,H] of a fixed-point polynomial, H = 1/m
    s = mp.mpf(0)
    for k in range(len(a) - 1, -1, -1): s = (s + mp.mpf(a[k]) / (k + 1)) * H
    return s / ONE
def march(h0, mu, R, m, lin, pa=0):
    """unknowns [h, v, P, Q]: v = dh/dh(0), P (with P(0) = pa) and Q particular solutions; returns end data and integrals"""
    H = mp.mpf(1) / m; Hi = [ONE // m**k for k in range(ORD + 3)]; MU = fx(mu)
    ns = 4 if lin == 2 else (3 if lin == 1 else 2)
    y = [(fx(h0), 0), (ONE, 0), (fx(pa), 0), (0, 0)][:ns]; r0 = 0; segs = []
    for st in range(R * m):
        r0 = (st * ONE) // m
        c = [[a, b] for a, b in y]; h2, h4, h3, h5, V, Vh = [], [], [], [], [], []
        F = [[] for _ in y]; p2 = []
        for k in range(ORD):
            h = c[0]; h2.append(conv(h, h, k)); h3.append(conv(h2, h, k)); h4.append(conv(h2, h2, k)); h5.append(conv(h4, h, k))
            V.append((ONE if k == 0 else 0) - 6*h2[k] + ((5*MU*h4[k]) >> W))
            F[0].append(h[k] - 2*h3[k] + ((MU*h5[k]) >> W)); F[1].append(conv(V, c[1], k))
            if ns > 2: F[2].append(conv(V, c[2], k) + h5[k])
            if ns > 3:
                Vh.append(-12*h[k] + ((20*MU*h3[k]) >> W)); p2.append(conv(c[2], c[2], k))
                F[3].append(conv(V, c[3], k) + conv(Vh, p2, k) + 10*conv(h4, c[2], k))
            for j in range(ns):
                if st == 0:
                    if k + 2 <= ORD: c[j].append(F[j][k] // ((k+2)*(k+3)))
                else:
                    s = ((r0*F[j][k]) >> W) + (F[j][k-1] if k else 0) - (k+1)*(k+2)*c[j][k+1]
                    c[j].append((s << W) // (r0*(k+2)*(k+1)))
        segs.append((r0, c))
        y = [(sum(map(lambda a, b: (a*b) >> W, cc, Hi)),
              sum((i*cc[i]*Hi[i-1]) >> W for i in range(1, len(cc)))) for cc in c]
    return y, segs, H
def guess(mu):                       # double-precision bisection on h(0)
    lo = 1.0 if mu > .05 else 2.0; hi = min(3.2, math.sqrt((1+math.sqrt(1-mu))/mu)*(1-1e-15)) if mu else 3.2
    def over(a):                     # True if h crosses zero, False if it turns up
        f = lambda r, h, d: h - 2*h**3 + mu*h**5 - 2*d/r
        r, s = .01, .01; d = (a - 2*a**3 + mu*a**5)*r/3; h = a + d*r/2
        while r < 60:
            k1 = f(r, h, d); k2 = f(r+s/2, h+s/2*d, d+s/2*k1); k3 = f(r+s/2, h+s/2*(d+s/2*k1), d+s/2*k2)
            k4 = f(r+s, h+s*(d+s/2*k2), d+s*k3)
            h, d, r = h+s*d+s*s/6*(k1+k2+k3), d+s/6*(k1+2*k2+2*k3+k4), r+s
            if h < 0: return True
            if d > 0: return False
        return False
    for _ in range(46):
        a = (lo+hi)/2
        if over(a): hi = a
        else: lo = a
    return (lo+hi)/2
@lru_cache(None)
def quant(mus):
    mu = mp.mpf(mus); m = 10; R = 26 if mu < .35 else (32 if mu < .62 else 44)
    h0 = mp.mpf(guess(float(mu))); r1 = 12 if mu < .62 else int(.866/(.75-float(mu))) + 1
    crit = mp.sqrt((1 + mp.sqrt(1 - mu))/mu) if mu else mp.mpf(10)
    c = lambda yy, RR: un(yy[1]) + (1 + mp.mpf(1)/RR)*un(yy[0])
    for RR in ((r1, r1, R-10, R, R, R) if mu < .62 else [r1 + j//2 for j in range(2*(R - r1) + 2)]):   # Newton with a growing interval
        y, _, _ = march(h0, mu, RR, m, 0); dl = c(y[0], RR)/c(y[1], RR)
        while h0 - dl >= crit: dl /= 2
        h0 -= dl
    for _ in range(8):
        if abs(dl) < mp.mpf(10)**-30: break
        y, _, _ = march(h0, mu, R, m, 0); dl = c(y[0], R)/c(y[1], R)
        while h0 - dl >= crit: dl /= 2
        h0 -= dl
    assert abs(dl) < mp.mpf(10)**-30, (mus, dl)
    y, _, _ = march(h0, mu, R, m, 1); a = -c(y[2], R)/c(y[1], R)
    return finish(h0, mu, R, m, a)
def finish(h0, mu, R, m, a):
    # rerun with the decaying p as initial data, then fix q
    y, segs, H = march(h0, mu, R, m, 2, a)
    c = lambda yy: un(yy[1]) + (1 + mp.mpf(1)/R)*un(yy[0])
    b = -c(y[3])/c(y[1]); I = [mp.mpf(0)]*6; B_ = fx(b)
    for r0, cc in segs:
        h, v, p = cc[0], cc[1], cc[2]; q = [x + ((B_*z) >> W) for x, z in zip(cc[3], v)]; n = ORD
        r2 = [(r0*r0) >> W, 2*r0, ONE]
        def J(f, g):
            s = [conv(f, g, k) for k in range(n)]
            return pint([sum((s[k-i]*r2[i]) >> W for i in range(3) if k >= i) for k in range(n)], H)
        h3 = [conv([conv(h, h, k) for k in range(n)], h, k) for k in range(n)]
        for i, (f, g) in enumerate([(h, h), (h, p), (p, p), (h, q), (h3, h3)]): I[i] += J(f, g)
    e = [un(y[0][0]), un(y[2][0]), un(y[3][0]) + b*un(y[1][0])]; t = mp.mpf(R)**2/2
    I[0] += t*e[0]**2; I[1] += t*e[0]*e[1]; I[2] += t*e[1]**2; I[3] += t*e[0]*e[2]
    return dict(h0=h0, P=I[0], P1=2*I[1], P2=2*(I[2]+I[3]), B=I[4])
hexv = lambda s: mp.mpf(float.fromhex(s))
IV = r"\[(-?0x[^,\]]+),(-?0x[^\]]+)\]"
tests = viol = 0
def ok(c, msg):
    global tests, viol
    tests += 1
    if not c: viol += 1; print("VIOLATION", msg)
def inside(x, a, b, msg): ok(hexv(a) <= x <= hexv(b), f"{msg}: {mp.nstr(x, 20)} not in [{a},{b}]")
def ab(q, mu): return mu*q["P1"] - q["P"]/2
def main(d, groups):
    if "points" in groups:
        for l in open(d + "/points.txt"):
            mus = l.split()[1]; mu = hexv(mus); q = quant(mp.nstr(mu, 40))
            for k in ("P", "P1", "P2", "B"):
                a, b = re.search(" " + k + "=" + IV, l).groups(); inside(q[k], a, b, f"point {mus} {k}")
            print("mu =", mp.nstr(mu, 8), *(f"{k} = {mp.nstr(q[k], 16)}" for k in q))
    for g, kind in (("bracketsC", "crit"), ("bracketsA", "abs")):
        if g not in groups: continue
        for l in open(d + "/brackets.txt"):
            w = l.split()
            if len(w) < 3 or w[1] != kind: continue
            n, m = map(int, w[2][6:].split("/")); ga = mp.mpf(n)/m if m else None
            a, b = re.search("mu=" + IV, l).groups(); s = []
            for e in (a, b):
                mu = hexv(e); q = quant(mp.nstr(mu, 40))
                if kind == "crit": s.append(ab(q, mu) if ga is None else 2*(ga-mu)*ab(q, mu) - mu*q["P"])
                else: s.append((1 + (mp.sqrt(1-mu/ga) if ga else 1))*mu*q["B"]/(3*q["P"]) - 1)
            ok(s[0] < 0 < s[1], f"{kind} {w[2]} signs {s}")
            if ga:
                o1, o2 = re.search("omega=" + IV, l).groups()
                ok(hexv(o1) <= mp.sqrt(1-hexv(b)/ga) and mp.sqrt(1-hexv(a)/ga) <= hexv(o2), f"{kind} {w[2]} omega")
            z = hexv(a) - s[0]*(hexv(b)-hexv(a))/(s[1]-s[0])
            print(kind, w[2], "mu =", mp.nstr(z, 13), "omega =", mp.nstr(mp.sqrt(1-z/ga), 13) if ga else "-")
    if "sweep" in groups:
        rnd = random.Random(20261225)
        for f, k in (("sweep_1.txt", 9), ("sweep_2.txt", 5), ("sweep_3.txt", 2)):
            L = [l for l in open(f"{d}/{f}") if l.startswith("box")]
            if f == "sweep_3.txt": L = L[:1500]
            for l in rnd.sample(L, k):
                a, b = re.search(IV, l).groups(); t = mp.mpf(rnd.random()); mu = hexv(a)*(1-t) + hexv(b)*t
                q = quant(mp.nstr(mu, 40)); c = re.search(r" ([ABC]) margin", l).group(1)
                for nm in ("P", "P1"):
                    x, y = re.search(" " + nm + "=" + IV, l).groups(); inside(q[nm], x, y, f"{f} mu {mp.nstr(mu,8)} {nm}")
                A = ab(q, mu); P, P1, P2 = q["P"], q["P1"], q["P2"]
                v = {"A": -A, "C": 2*(mp.mpf(3)/4-mu)*A - mu*P, "B": P*(mu**2*P2 - mu*P1 + 3*P/4) - 3*A**2}[c]
                ok(v > 0, f"{f} mu {mp.nstr(mu,8)} criterion {c}")
                print(f, "mu =", mp.nstr(mu, 8), c, mp.nstr(v, 8))
    if "thinwall" in groups: thinwall(d)
    if "spectrum" in groups: spectrum(d)
def thinwall(d):
    """the pointwise supersolution inequality at random points, from the definitions, by mpmath differentiation"""
    rnd = random.Random(7); mp.mp.dps = 30; lo = 9
    for _ in range(3000):
        eps = mp.mpf(rnd.random())*mp.mpf("0.019"); E = mp.mpf(rnd.random())*(1.5+eps)*eps/2
        mu = mp.mpf(3)/4 - eps; u = mp.mpf(rnd.random())*(1.5+eps); g = mp.sqrt(u); inn = u >= mp.mpf(21)/32
        F = (lambda g: 50 + 60*(g*g-1) - 60*(g*g-1)**2) if inn else (lambda g: mp.sqrt(g)*(58 - 60*g*g - 41*g**4))
        K = u*((1.5-u)**2/3 - eps) + 2*E          # (g')^2 = 2(W+E)
        if K < 0 or u < 1e-6: continue
        W1 = mu*g - 2*g**3 + g**5; W2 = mu - 6*u + 5*u*u
        # phi = F(g): L phi = -F'' g'^2 - F'(g''+2g'/r) + W'' F, and g''+2g'/r = W'(g)
        v = (-mp.diff(F, g, 2)*K - mp.diff(F, g)*W1 + W2*F(g) - mp.mpf(9)/20*F(g))*(g**mp.mpf(1.5) if not inn else g*g)
        lo = min(lo, v); ok(v > 0 and F(g) > 0, f"supersolution eps={eps} u={u} E={E}: {v}")
    print("thin wall supersolution: smallest sampled value", mp.nstr(lo, 8)); mp.mp.dps = 60
    # 2 eps N'/N inside the thin wall range: finite differences for u = r g on a uniform mesh, Newton's method, and
    # the exact relation L (dg/dmu) = -g, so that N'/N = 2 <g, dg/dmu> / <g, g>
    import numpy as np
    from scipy.linalg import solve_banded
    for eps in (0.019, 0.015, 0.011, 0.007):
        out = []
        for dx in (0.02, 0.01):
            mu = .75 - eps; R0 = 0.866/eps; g0 = math.sqrt(1 + math.sqrt(1-mu)); n = int((R0 + 45)/dx); r = dx*np.arange(1, n+1)
            u = r*g0/np.sqrt(1 + np.exp(np.clip(2*.866*(r-R0), -300, 300)))
            def lin(rhs):                       # (-d^2/dr^2 + mu - 6 g^2 + 5 g^4) w = rhs, w = 0 at both ends
                g = u/r; A = np.full((3, n), -1/dx**2); A[1] = 2/dx**2 + mu - 6*g*g + 5*g**4; return solve_banded((1, 1), A, rhs)
            for it in range(60):
                g = u/r; w = np.concatenate(([0], u, [0]))
                res = -(w[2:] - 2*u + w[:-2])/dx**2 + mu*u - 2*g*g*u + g**4*u
                du = lin(-res); u = u + du*min(1, .1/np.max(np.abs(du/r)))
                if np.max(np.abs(du)) < 1e-9: break
            conv_ = np.max(np.abs(du)) < 1e-8 and u[0]/r[0] > 1 and np.min(u) > -1e-9
            ok(conv_, f"finite differences at {eps}"); out.append(2*eps*2*np.dot(u, lin(-u))/np.dot(u, u))
        val = (4*out[1] - out[0])/3; ok(val >= 1.18636 and abs(out[1] - out[0]) < .02, f"2 eps N'/N at {eps}: {out}")
        print(f"eps = {eps}: 2 eps N'/N = {val:.6f} (finite differences), smallest certified lower bound 1.18636")
def spectrum(d):
    """lowest two radial eigenvalues of L by finite differences, against the certified gap bounds"""
    import numpy as np
    from scipy.linalg import eigh_tridiagonal
    for l in open(d + "/points.txt"):
        mu = float.fromhex(l.split()[1]); l1 = float(re.search("lam1=(\\S+)", l).group(1)); l2 = float(re.search("lam2=(\\S+)", l).group(1))
        if mu > .65: continue
        q = quant(mp.nstr(mp.mpf(mu), 40)); R = 26 if mu < .35 else 32
        _, segs, _ = march(q["h0"], mp.mpf(mu), R, 10, 0); n = 40; hh = []
        for r0, c in segs:
            f = [float(un(x)) for x in c[0]]; hh += [sum(f[i]*(j/(10*n))**i for i in range(len(f)-1)) for j in range(n)]
        h = np.array(hh[1:]); s = 1/(10*n)
        w = eigh_tridiagonal(2/s**2 + 1 - 6*h**2 + 5*mu*h**4, -np.ones(len(h)-1)/s**2, select="i", select_range=(0, 2), eigvals_only=True)
        ok(w[0] <= -l1*0.9999, f"lambda1 {w[0]} {l1}"); ok(w[1] >= l2, f"lambda2 {w[1]}")
        print(f"mu = {mu:.3f}: eigenvalues {w[0]:.6f} {w[1]:.6f}; certified lambda1 <= -{l1}, lambda2 >= {l2}")
if __name__ == "__main__":
    G = sys.argv[2:] or ["points", "bracketsC", "bracketsA", "sweep", "thinwall", "spectrum"]
    main(sys.argv[1], G); print(f"{' '.join(G)}: {tests} tests, {viol} violations")
