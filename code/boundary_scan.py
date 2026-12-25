"""Adversarial boundary scan of the statements of the paper. Evidence only, not proof.

Own numerics: Chebyshev collocation in binary64 (numpy, scipy) for y = r h,
with mpmath cross-checks (mpcheck.quant, 60 digits).  Nothing is shared with
the C programs; their sweep files are only read as data to be tested.

Usage: python3 boundary_scan.py <results dir> [part ...]
Parts: engine sup gap negnk cert thin curve (default: all, in this order).
The slowest loops use JOBS processes (environment variable, default 4).
Norms are radial, int f^2 r^2 dr, as in the paper.
"""
import bisect
import multiprocessing
import os
import re
import sys
import time

import numpy as np
import scipy.linalg as sl
import scipy.optimize as so
from mpmath import mp, mpf

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpcheck  # noqa: E402

RNG = np.random.default_rng(61)
T0 = time.time()

COUNT = {}
FAILS = {}
EDGE = {}


def check(stmt, ok, what=""):
    COUNT[stmt] = COUNT.get(stmt, 0) + 1
    if not ok:
        FAILS.setdefault(stmt, []).append(what)


def note(stmt, key, value, best=min):
    d = EDGE.setdefault(stmt, {})
    d[key] = value if key not in d else best(d[key], value)


def _task(arg):
    """One item of a parallel loop: fresh tallies and its own random stream."""
    global RNG
    func, i, item = arg
    for d in (COUNT, FAILS, EDGE):
        d.clear()
    RNG = np.random.default_rng([61, i])
    return func(item), COUNT, FAILS, EDGE


def run_parallel(func, items, best):
    """func over items in forked processes, tallies merged; best[key] = min or max."""
    jobs = int(os.environ.get("JOBS", "4"))
    out = []
    with multiprocessing.get_context("fork").Pool(jobs) as pool:
        tasks = [(func, i, x) for i, x in enumerate(items)]
        for val, count, fails, edge in pool.imap(_task, tasks, chunksize=1):
            out.append(val)
            for k, n in count.items():
                COUNT[k] = COUNT.get(k, 0) + n
            for k, f in fails.items():
                FAILS.setdefault(k, []).extend(f)
            for k, d in edge.items():
                for q, v in d.items():
                    note(k, q, v, best[q])
    return out


# ---------------------------------------------------------------- collocation
def cheb(n):
    """Chebyshev-Lobatto nodes (ascending), derivative matrix, quadrature."""
    x = -np.cos(np.pi * np.arange(n + 1) / n)
    c = np.r_[2.0, np.ones(n - 1), 2.0] * (-1.0) ** np.arange(n + 1)
    dx = x[:, None] - x[None, :]
    d = np.outer(c, 1 / c) / (dx + np.eye(n + 1))
    d -= np.diag(d.sum(axis=1))
    k = np.arange(n + 1)
    vander = np.polynomial.chebyshev.chebvander(x, n)
    moments = np.array([0.0 if j % 2 else 2.0 / (1 - j * j) for j in k])
    w = np.linalg.solve(vander.T, moments)
    return x, d, w


def wall_radius(mu):
    return np.sqrt(mu) * 0.866 / (0.75 - mu)


def breaks(mu):
    rw = wall_radius(mu)
    if rw < 6:
        return [0, .25, .5, 1, 1.5, 2.25, 3, 4, 5, 6.5, 8, 10, 12.5, 15,
                18, 22, 26, 30, 34]
    lo = max(0.0, rw - 18)
    b = list(np.arange(lo, rw + 12, 1.5))
    b += list(np.arange(b[-1] + 3, rw + 34, 3.0))
    d = 8.0
    while lo > 0:
        nxt = lo - d
        if nxt < 0.5 * d:
            nxt = 0.0
        b.insert(0, nxt)
        lo = nxt
        d *= 2
    return b


class Mesh:
    def __init__(self, br, n):
        self.br = np.array(br, float)
        self.n = n
        x, d, w = cheb(n)
        ne = len(br) - 1
        size = ne * (n + 1)
        self.r = np.zeros(size)
        self.w = np.zeros(size)
        self.d1 = np.zeros((size, size))
        self.d2 = np.zeros((size, size))
        for e in range(ne):
            a, b = self.br[e], self.br[e + 1]
            s = slice(e * (n + 1), (e + 1) * (n + 1))
            self.r[s] = a + (b - a) * (x + 1) / 2
            self.w[s] = w * (b - a) / 2
            de = d * 2 / (b - a)
            self.d1[s, s] = de
            self.d2[s, s] = de @ de
        dep, rows = [0], []
        row = np.zeros(size)
        row[0] = 1
        rows.append(row)                       # y(0) = 0
        for e in range(ne - 1):
            i, j = (e + 1) * (n + 1) - 1, (e + 1) * (n + 1)
            row = np.zeros(size)
            row[i], row[j] = 1, -1
            rows.append(row)                   # continuity of y
            rows.append(self.d1[i] - self.d1[j])   # and of y'
            dep += [i, j]
        row = self.d1[size - 1].copy()
        row[size - 1] += 1
        rows.append(row)                       # y' + y = 0 at the end
        dep.append(size - 1)
        self.c = np.array(rows)
        self.dep = np.array(dep)
        self.free = np.setdiff1d(np.arange(size), self.dep)
        # y = T y_free
        self.t = np.zeros((size, len(self.free)))
        self.t[self.free, np.arange(len(self.free))] = 1
        self.t[self.dep] = -np.linalg.solve(self.c[:, self.dep],
                                            self.c[:, self.free])
        self.lap = -(self.d2 @ self.t)[self.free]     # -y'' at free nodes
        self.rf = self.r[self.free]
        self.gram = self.t.T @ (self.w[:, None] * self.t)

    def full(self, yf):
        return self.t @ yf

    def integ(self, f):
        return float(np.dot(self.w, f))


def hfun(br, n, h0, y, rr):
    """h = y/r at radii rr, by barycentric interpolation."""
    x = -np.cos(np.pi * np.arange(n + 1) / n)
    bw = (-1.0) ** np.arange(n + 1)
    bw[0] *= .5
    bw[-1] *= .5
    rr = np.maximum(np.asarray(rr, float), 0)
    out = np.zeros_like(rr)
    el = np.clip(np.searchsorted(br, rr, side="right") - 1, 0,
                 len(br) - 2)
    for e in np.unique(el):
        m = el == e
        a, b = br[e], br[e + 1]
        t = np.minimum(2 * (rr[m] - a) / (b - a) - 1, 1.0)
        diff = t[:, None] - x[None, :]
        diff[diff == 0] = 1e-300
        q = bw / diff
        val = q @ y[e * (n + 1):(e + 1) * (n + 1)] / q.sum(axis=1)
        small = rr[m] < 1e-9
        out[m] = np.where(small, h0, val / np.where(small, 1, rr[m]))
    out[rr > br[-1]] = 0
    return out


MESH = {}


def mesh_for(mu, n):
    br = breaks(mu)
    key = (n, len(br), round(float(br[-1]), 6), round(float(br[1]), 6))
    if key not in MESH:
        if len(MESH) > 6:
            MESH.clear()
        MESH[key] = Mesh(br, n)
    return MESH[key]


def newton(m, mu, yf):
    r = m.rf
    stall = max(5e-8, 2e-13 * wall_radius(mu) ** 2)
    for it in range(40):
        y = m.full(yf)[m.free]
        res = m.lap @ yf + y - 2 * y ** 3 / r ** 2 + mu * y ** 5 / r ** 4
        jac = m.lap.copy()
        jac[np.diag_indices_from(jac)] += 1 - 6 * y ** 2 / r ** 2 + 5 * mu * y ** 4 / r ** 4
        step = np.linalg.solve(jac, res)
        big = np.abs(step / r).max()
        lim = 0.6
        yf = yf - step * min(1.0, lim / max(big, 1e-300))
        if not np.all(np.isfinite(yf)):
            return None
        # for a thin wall at radius R round-off stalls the step near 5e-14 R^2
        # (the wall translation is almost a zero mode), so stop at that level
        if big < 2e-10 or (big < stall and it >= 5):
            break
    else:
        return None
    if np.abs(yf / r).max() < 0.5:            # fell onto h = 0
        return None
    y = m.full(yf)[m.free]
    if (y / r).min() < -1e-7:                 # not the positive solution
        return None
    return yf


SOL = {}        # mu -> (breaks, n, h(0), y): no matrices are kept
KEYS = []


def remember(mu, m, y):
    if mu not in SOL:
        bisect.insort(KEYS, mu)
    SOL[mu] = (m.br, m.n, float(m.d1[0] @ y), y)


def guess_from(mu0, mu, m):
    dr = 0.0
    if wall_radius(mu) > 6 or wall_radius(mu0) > 6:
        dr = max(wall_radius(mu), 6) - max(wall_radius(mu0), 6)
    return m.rf * hfun(*SOL[mu0], m.rf - dr)


def profile(mu, n=20, depth=0):
    """Positive radial solution at mu (collocation), by continuation."""
    m = mesh_for(mu, n)
    if not KEYS:
        h0 = 0.3
        base = mesh_for(h0, n)
        g = base.rf * float(mpcheck.guess(mpf("0.3"))) / np.cosh(1.1 * base.rf)
        yf = newton(base, h0, g)
        assert yf is not None, "no start solution"
        remember(h0, base, base.full(yf))
    i = bisect.bisect_left(KEYS, mu)
    near = [KEYS[j] for j in (i - 1, i) if 0 <= j < len(KEYS)]
    mu0 = min(near, key=lambda k: abs(k - mu))
    gap = abs(mu - mu0)
    limit = min(0.05, 0.25 * (0.75 - max(mu, mu0)))
    if gap > limit and depth < 200:
        step = mu0 + np.sign(mu - mu0) * min(gap / 2, limit)
        profile(step, n, depth + 1)
        return profile(mu, n, depth + 1)
    yf = newton(m, mu, guess_from(mu0, mu, m))
    if yf is None:
        assert depth < 200 and gap > 1e-13, "continuation failed at %r" % mu
        profile((mu + mu0) / 2, n, depth + 1)
        return profile(mu, n, depth + 1)
    y = m.full(yf)
    remember(mu, m, y)
    return m, y


class Ball:
    """All functionals of the profile at mu."""

    def __init__(self, mu, n=20, derivs=True):
        self.mu = mu
        m, y = profile(mu, n)
        self.m, self.y = m, y
        r = np.where(m.r > 0, m.r, 1.0)
        self.h = y / r
        self.h[0] = float(m.d1[0] @ y)
        self.P = m.integ(y * y)
        self.B = m.integ(self.h ** 4 * y * y)
        if not derivs:
            return
        hf = self.h[m.free]
        jac = m.lap.copy()
        jac[np.diag_indices_from(jac)] += 1 - 6 * hf ** 2 + 5 * mu * hf ** 4
        lu = sl.lu_factor(jac)
        yf = y[m.free]
        p = sl.lu_solve(lu, -hf ** 4 * yf)
        rhs = -((-12 * hf + 20 * mu * hf ** 3) * p ** 2 / m.rf + 10 * hf ** 4 * p)
        q = sl.lu_solve(lu, rhs)
        self.p, self.q = m.full(p), m.full(q)
        self.P1 = 2 * m.integ(y * self.p)
        self.P2 = 2 * m.integ(self.p ** 2 + y * self.q)
        P, P1, P2 = self.P, self.P1, self.P2
        self.a = mu * P1 - P / 2
        self.A = self.a
        self.Bc = P * (mu * mu * P2 - mu * P1 + 0.75 * P) - 3 * self.a ** 2
        self.C = 2 * (0.75 - mu) * self.a - mu * P
        self.theta = mu * self.B / (3 * P)
        if mu > 0:
            self.N = 4 * np.pi * P / np.sqrt(mu)
            self.N1 = 4 * np.pi * self.a / mu ** 1.5
            self.N2 = 4 * np.pi * (mu * mu * P2 - mu * P1 + .75 * P) / mu ** 2.5

    def op(self, kind="plus", ell=0):
        """L_+ (or L_-) of the profile in sector ell, on the free unknowns."""
        m = self.m
        h = self.h[m.free]
        v = (-6 * h ** 2 + 5 * self.mu * h ** 4 if kind == "plus"
             else -2 * h ** 2 + self.mu * h ** 4)
        a = m.lap.copy()
        a[np.diag_indices_from(a)] += 1 + v + ell * (ell + 1) / m.rf ** 2
        return a


def lowest(a, k=3):
    w = sl.eigvals(a, check_finite=False)
    w = w[np.abs(w.imag) < 1e-6].real
    return np.sort(w)[:k]


# ---------------------------------------------------------------- inputs
def read_sweeps(res):
    boxes = []
    pat = re.compile(r"^box \d+ \[([^,]+),([^\]]+)\] mu=\S+ (\S+) margin=\S+"
                     r".* P=\[([^,]+),([^\]]+)\] P1=\[([^,]+),([^\]]+)\]")
    for i in (1, 2, 3):
        for line in open(os.path.join(res, "sweep_%d.txt" % i)):
            g = pat.match(line)
            if g:
                lo, hi = float.fromhex(g[1]), float.fromhex(g[2])
                boxes.append((lo, hi, g[3], float.fromhex(g[4]),
                              float.fromhex(g[5]), float.fromhex(g[6]),
                              float.fromhex(g[7]), i))
    return boxes


def log_edge(lo, hi, n, a, b):
    """n points between a and b, clustered towards both ends."""
    k = n // 3
    u = np.r_[a + np.geomspace(lo, (b - a) / 2, k),
              b - np.geomspace(hi, (b - a) / 2, k),
              np.linspace(a + lo, b - hi, n - 2 * k)]
    return np.unique(u)


# ---------------------------------------------------------------- the scan
def scan_engine():
    mp.dps = 60
    worst = 0.0
    # mpcheck.quant (shooting on a fixed interval) is only a reference up to 0.7:
    # at 0.71 it returns a false profile, whose P changes with the interval length.
    # Beyond 0.7 the engine is tested against the certified boxes in scan_cert.
    for s in ["0", "0.05", "0.2", "0.4", "0.5", "0.6", "0.65", "0.69", "0.7"]:
        b = Ball(float(s))
        q = mpcheck.quant(s)
        for k, v in (("P", b.P), ("P1", b.P1), ("P2", b.P2), ("B", b.B)):
            d = abs(mpf(float(v)) / q[k] - 1)
            worst = max(worst, float(d))
            check("engine", d < 1e-5, "mu=%s %s rel %s" % (s, k, float(d)))
    print("engine against mpmath at 9 values of mu: largest relative difference %.1e" % worst, flush=True)


def scan_cert(boxes):
    """prop.cert: joins of all boxes exactly, then numerics at edge points."""
    s = "prop.cert"
    for x, z in zip(boxes, boxes[1:]):
        check("joins", x[1] == z[0], "gap or overlap after %r" % x[1])
    check("joins", boxes[0][0] == 0.0 and boxes[-1][1] >= 0.7311, "range ends")
    amax = max(x[1] for x in boxes if x[2] == "A")
    cmin = min(x[0] for x in boxes if x[2] == "C")
    bs = [x for x in boxes if x[2] == "B"]
    check(s, 0 < amax == bs[0][0] and bs[-1][1] == cmin < 0.7311,
          "A, B, C are not three consecutive ranges")
    print("certified ranges: A to mu1=%.6f, B to mu2=%.6f, C beyond" % (amax, cmin), flush=True)
    joins = [x[1] for x in boxes[:-1]]
    pick = set(np.linspace(0, len(joins) - 1, 900).astype(int))
    for i in (0, len(joins) - 1):
        pick.add(i)
    for x, z in zip(range(len(boxes) - 1), boxes[1:]):
        if boxes[x][2] != z[2] or boxes[x][7] != z[7]:
            pick.update({max(x - 1, 0), x, min(x + 1, len(joins) - 1)})
    pts = [(joins[i], i) for i in sorted(pick)]
    pts += [(0.0, None), (1e-12, None), (1e-8, None), (1e-4, None),
            (0.7311, None), (0.731099, None), (0.731, None), (amax, None), (cmin, None)]
    pts += [(float(v), None) for v in log_edge(1e-9, 1e-9, 90, 0.0, 0.7311)]
    for mu, i in sorted(pts, key=lambda t: t[0]):
        b = Ball(float(mu))
        w = lowest(b.op())
        ok = w[0] < 0 and w[1] >= 0.749
        if mu <= amax:
            ok &= b.A < 0
        if amax <= mu <= cmin:
            ok &= b.Bc > 0
        if mu >= cmin:
            ok &= b.C > 0
        ok &= b.h[b.m.free].min() > -1e-9
        if i is not None:                 # both boxes at the join
            for x in (boxes[i], boxes[i + 1]):
                tp, tp1 = 1e-7 * x[3], 1e-6 * abs(x[5]) + 1e-7
                ok &= x[3] - tp <= b.P <= x[4] + tp
                ok &= x[5] - tp1 <= b.P1 <= x[6] + tp1
        check(s, ok, "mu=%r lam=%s A=%g B=%g C=%g" % (mu, w[:2], b.A, b.Bc, b.C))
        note(s, "min second eigenvalue", float(w[1]))
        note(s, "max first eigenvalue", float(w[0]), max)
    print("prop.cert done %.0fs" % (time.time() - T0), flush=True)


def scan_thin():
    s = "prop.thin"
    eps = np.unique(np.r_[np.geomspace(1e-4, 0.019, 1000),
                          0.019 - np.geomspace(1e-9, 1e-3, 40),
                          0.75 - 0.7311, 0.75 - 0.731, 0.019])
    for e in eps[::-1]:
        mu = 0.75 - float(e)
        b = Ball(mu)
        w = mu * lowest(b.op())             # calL = mu * L after scaling
        ratio = 2 * e * b.N1 / b.N
        check(s, w[0] < 0 and w[1] >= 0.45 and ratio >= 1.186,
              "eps=%r lam=%s ratio=%r" % (e, w[:2], ratio))
        note(s, "min 2 eps N'/N", float(ratio))
        note(s, "max 2 eps N'/N", float(ratio), max)
        note(s, "min second eigenvalue", float(w[1]))
    # the two proofs overlap: both must hold on [0.731, 0.7311]
    for mu in np.linspace(0.731, 0.7311, 21):
        b = Ball(float(mu))
        w = lowest(b.op())
        check("handover", w[0] < 0 and w[1] >= 0.749 and mu * w[1] >= 0.45
              and b.C > 0 and 2 * (0.75 - mu) * b.N1 / b.N >= 1.0, "mu=%r" % mu)
    print("prop.thin done %.0fs" % (time.time() - T0), flush=True)


def build_curve():
    mus = np.unique(np.r_[np.geomspace(1e-6, 0.05, 250),
                          np.linspace(0.05, 0.731, 900),
                          0.75 - np.geomspace(1e-4, 0.019, 250)])
    balls = []
    keep = ("mu", "P", "P1", "P2", "B", "a", "A", "Bc", "C", "theta", "N", "N1", "N2")
    for mu in mus:
        b = Ball(float(mu))
        balls.append({k: getattr(b, k) for k in keep})
    c = {k: np.array([b[k] for b in balls]) for k in keep}
    print("curve of %d profiles done %.0fs" % (len(mus), time.time() - T0), flush=True)
    return c


def exact_at(mu):
    b = Ball(float(mu))
    return b


def root(f, lo, hi, it=45):
    flo = f(lo)
    for _ in range(it):
        mid = (lo + hi) / 2
        fm = f(mid)
        if (fm < 0) == (flo < 0):
            lo, flo = mid, fm
        else:
            hi = mid
        if hi - lo < 1e-11:
            break
    return (lo + hi) / 2


def gamma_grid(n=1100):
    return np.unique(np.r_[0.75 + np.geomspace(1e-9, 0.25, n // 2),
                           np.geomspace(1, 1e6, n // 2), 0.75 + 1e-12, 1e12])


def scan_curve(c):
    mu, N, N1, N2 = c["mu"], c["N"], c["N1"], c["N2"]
    # lem.abc on the true curve and on synthetic curves
    i0 = np.nonzero(np.diff(np.sign(N1)))[0]
    check("lem.abc", len(i0) == 1 and N1[0] < 0 < N1[-1], "N' sign changes %d" % len(i0))
    mu0 = root(lambda m: exact_at(m).a, mu[i0[0]], mu[i0[0] + 1])
    b0 = exact_at(mu0)
    check("lem.abc", b0.N2 > 0, "N'' at minimum")
    print("mu0 = %.9f" % mu0, flush=True)
    gam = gamma_grid()
    prev = None
    for g in gam:
        h = 2 * (g - mu) * N1 - N
        ch = np.nonzero(np.diff(np.sign(h)))[0]
        ok = len(ch) == 1 and h[0] < 0 < h[-1]
        muc = None
        if ok:
            i = ch[0]
            muc = mu[i] - h[i] * (mu[i + 1] - mu[i]) / (h[i + 1] - h[i])
            slope = np.interp(muc, mu, 2 * (g - mu) * N2 - 3 * N1)
            ok = slope > 0 and muc > mu0 - 1e-6 and (prev is None or muc <= prev + 1e-12)
            prev = muc
        check("lem.abc", ok, "gamma=%r" % g)
        # theorem thm.turn (1): dQ/domega = -sqrt(gamma) h_gamma, d2Q > 0
        check("thm.turn", ok, "gamma=%r: not one turning point" % g)
    for g in [0.75 + 1e-9, 0.7501, 0.76, 0.8, 0.9, 1, 1.5, 2, 5, 10, 100, 1e4, 1e6]:
        f = lambda m: (lambda b: 2 * (g - m) * b.N1 - b.N)(exact_at(m))
        muc = root(f, mu0 - 1e-7, mu[-1])
        for d in (1e-3, 1e-5, 1e-7):
            check("thm.turn", f(muc * (1 - d)) < 0 < f(muc * (1 + d)), "gamma=%r d=%g" % (g, d))
        # (2): charges. Q = sqrt(gamma) omega N, omega = sqrt(1 - mu/gamma)
        # exact profiles near mu_c: the two balls lie closer to it than the curve spacing
        off = np.geomspace(1e-5, 1e-2, 13)
        extra = np.r_[muc * (1 - off), muc, muc * (1 + off)]
        mq = np.r_[mu, extra]
        nq = np.r_[N, [exact_at(m).N for m in extra]]
        order = np.argsort(mq)
        Q = (np.sqrt(np.maximum(g - mq, 0)) * nq)[order]
        bc = exact_at(muc)
        Qc = np.sqrt(g - muc) * bc.N
        check("thm.turn", Q.min() >= Qc * (1 - 1e-9), "Q below Q(omega_c) gamma=%r" % g)
        for level in Qc * (1 + np.geomspace(1e-7, 0.5 * (min(Q[0], Q[-1]) / Qc - 1), 25)):
            n = int((np.diff(np.sign(Q - level)) != 0).sum())
            check("thm.turn", n == 2, "gamma=%r Q/Qc-1=%g: %d balls" % (g, level / Qc - 1, n))
    for seq in (np.geomspace(1e-2, 1e-6, 15), 0.75 - np.geomspace(1e-2, 1e-4, 15)):
        vals = [np.sqrt(2 - m) * exact_at(m).N for m in seq]
        check("thm.turn", all(x < y for x, y in zip(vals, vals[1:])) and vals[-1] > 10 * vals[0],
              "Q does not grow towards the end %r" % seq[-1])
    # synthetic curves for lem.abc: N = x^-al + k (3/4 - x)^-be
    x = np.r_[np.geomspace(1e-7, 0.01, 200), np.linspace(0.0101, 0.74, 600),
              0.75 - np.geomspace(1e-7, 0.0099, 200)]
    made = tried = 0
    while made < 1000 and tried < 20000:
        tried += 1
        al, be, k = RNG.uniform(.2, 2), RNG.uniform(.6, 4), 10 ** RNG.uniform(-3, 2)
        y = .75 - x
        n0 = x ** -al + k * y ** -be
        n1 = -al * x ** (-al - 1) + k * be * y ** (-be - 1)
        n2 = al * (al + 1) * x ** (-al - 2) + k * be * (be + 1) * y ** (-be - 2)
        bad_a = np.nonzero(~(n1 < 0))[0]
        bad_c = np.nonzero(~(2 * y * n1 > n0))[0]
        cond_b = n0 * n2 - 3 * n1 ** 2 > 0
        if len(bad_a) == 0 or len(bad_c) == 0:
            continue
        ia, ic = bad_a[0] - 1, bad_c[-1] + 1
        if ia < 0 or ic >= len(x) or not np.all(cond_b[ia:ic + 1]):
            continue
        made += 1
        g = .75 if made % 2 else .75 + 10 ** RNG.uniform(-9, 3)
        h = 2 * (g - x) * n1 - n0
        ch = np.nonzero(np.diff(np.sign(h)))[0]
        g2 = g * (1 + 10 ** RNG.uniform(-6, 0))
        h2 = 2 * (g2 - x) * n1 - n0
        ch2 = np.nonzero(np.diff(np.sign(h2)))[0]
        ok = len(np.nonzero(np.diff(np.sign(n1)))[0]) == 1 and len(ch) == 1 and len(ch2) == 1
        ok = ok and h[0] < 0 < h[-1] and ch2[0] <= ch[0]
        check("lem.abc", ok, "al=%g be=%g k=%g g=%g" % (al, be, k, g))
    print("synthetic curves for lem.abc: %d" % made, flush=True)
    # lem.eq and thm.abs
    th = c["theta"]
    abs_prev_mu, abs_prev_w = None, None
    start = []
    for g in gam:
        sel = mu < g
        d = (1 + np.sqrt(1 - mu[sel] / g)) * th[sel] - 1
        i = np.nonzero(np.diff(np.sign(d)))[0]
        start.append((g, mu[i[0]], mu[i[0] + 1]) if len(i) else (g, None, None))
    exact_abs = run_parallel(mu_abs_one, start, {})
    for g, ma in zip(gam, exact_abs):
        sel = mu < g
        m, t = mu[sel], th[sel]
        om = np.sqrt(1 - m / g)
        # gamma (E/Q - 1), written without cancellation at large gamma
        ratio = m / (1 + om) * ((1 + om) * (1 - t) / om - 1)
        d = (1 + om) * t - 1                                 # > 0 iff E < Q
        ch = np.nonzero(np.diff(np.sign(d)))[0]
        ok = len(ch) == 1 and d[0] < 0 < d[-1]
        if ok:
            wa = np.sqrt(1 - ma / g)
            ok = 0.2189411 < ma < 0.2486833 and wa > 0.817570 and ma > mu0
            if abs_prev_mu is not None:
                ok = ok and ma <= abs_prev_mu + 1e-10 and wa >= abs_prev_w - 1e-12
            abs_prev_mu, abs_prev_w = ma, wa
        hh = 2 * (g - m) * N1[sel] - N[sel]
        j = np.nonzero(np.diff(np.sign(hh)))[0]
        ok = ok and len(j) == 1 and m[j[0] + 1] < ma       # omega_abs < omega_c
        check("thm.abs", ok, "gamma=%r" % g)
        # E/Q rises in omega up to omega_c, then falls; mu runs against omega
        if len(j) == 1:
            jj = j[0]
            dr = np.diff(ratio)
            mono = np.all(dr[:jj] > 0) and np.all(dr[jj + 1:] < 0)
            check("lem.eq", mono and ratio[jj] > 0, "gamma=%r" % g)
        else:
            check("lem.eq", False, "gamma=%r" % g)
    # cor.nls: u = g/sqrt2 scaling gives nu = mu/4
    nu0 = mu0 / 4
    check("cor.nls", 0.02554529971 - 1e-9 <= nu0 <= 0.02554530348 + 1e-9, "nu0=%r" % nu0)
    check("cor.nls", b0.N2 > 0, "degenerate")
    nus = log_edge(2.5e-7, 2.5e-5, 1100, 0.0, 0.1875)
    for nu in nus:
        m = 4 * nu
        if m > 0.7499:
            continue
        a = exact_at(float(m)).a
        check("cor.nls", (a < 0) == (nu < nu0), "nu=%r a=%r" % (nu, a))
    for d in (1e-2, 1e-4, 1e-6, 1e-7):
        check("cor.nls", exact_at(mu0 - d).a < 0 < exact_at(mu0 + d).a, "edge %g" % d)
    print("curve statements done %.0fs" % (time.time() - T0), flush=True)
    return mu0


def mu_abs_one(item):
    """Zero of E - Q on exact profiles, inside one interval of the curve."""
    g, lo, hi = item
    if lo is None:
        return float("nan")
    return so.brentq(lambda m: (1 + np.sqrt(1 - m / g)) * exact_at(m).theta - 1,
                     lo, hi, xtol=1e-13)


LAMS = np.geomspace(3e-5, 10, 23)


def grow_one(point):
    g, m = point
    b = Ball(float(m), n=14, derivs=True)
    om = np.sqrt(1 - m / g)
    wp = om / np.sqrt(1 - om * om)
    lp, lm = b.op("plus"), b.op("minus")
    k = len(lp)
    z, one = np.zeros((k, k)), np.eye(k)
    # (lam^2 + L+) a - 2 w lam b = 0,  2 w lam a + (lam^2 + L-) b = 0
    comp = np.block([[z, z, one, z], [z, z, z, one],
                     [-lp, z, z, 2 * wp * one], [z, -lm, -2 * wp * one, z]])
    ev = sl.eigvals(comp, check_finite=False)
    real = ev[(np.abs(ev.imag) < 1e-6) & (ev.real > 2e-3)].real
    top = float(ev.real.max())
    # A real growing mode with rate lam exists exactly when the self-adjoint
    # A_lam = L_+ + lam^2 + 4 w^2 lam^2 (L_- + lam^2)^-1 has a zero eigenvalue.
    # This sees rates far below the round-off floor (2e-3) of the direct solver.
    two = [lowest(lp + x * x * one + 4 * wp * wp * x * x * np.linalg.inv(lm + x * x * one), 2)
           for x in LAMS]
    low, second = np.array([t[0] for t in two]), np.array([t[1] for t in two])
    h_g = 2 * (g - m) * b.N1 - b.N
    if h_g > 0:        # Q' < 0: no growing mode
        ok = top < 2e-3 and low.min() > 0
        check("lem.nogrow", ok, "gamma=%r mu=%r maxRe=%g low=%g" % (g, m, top, low.min()))
    else:              # one simple growing mode
        up = np.nonzero(np.diff(np.sign(low)))[0]
        ok = len(up) == 1 and low[0] < 0 < low[-1] and second.min() > 0
        if ok:
            lo, hi = LAMS[up[0]], LAMS[up[0] + 1]
            note("lem.grow", "smallest growth rate, upper end of its bracket", float(hi), min)
            # the direct solver must agree wherever it can resolve the rate
            if lo > 2e-3:
                ok = len(real) == 1 and lo * (1 - 1e-6) <= real[0] <= hi * (1 + 1e-6)
            else:
                ok = len(real) <= 1 and top <= max(hi, 2e-3) * (1 + 1e-6)
        check("lem.grow", ok, "gamma=%r mu=%r real=%s maxRe=%g low=%s"
              % (g, m, real, top, np.sign(low)))
    check("thm.stab", ok, "linear part gamma=%r mu=%r" % (g, m))


def index_one(point):
    g, m = point
    b = exact_at(m)
    om = np.sqrt(1 - m / g)
    s = 1 - om * om
    wp = om / np.sqrt(s)
    a_plus, a_minus = b.op("plus"), b.op("minus")
    w0 = lowest(a_plus)
    w1 = lowest(b.op("plus", 1), 2)
    w2 = lowest(b.op("plus", 2), 1)
    wm = lowest(a_minus, 2)
    # numerical zeros are below 1e-10; the smallest true second eigenvalue of
    # the points (thin wall, mu = 0.7495) is about 9e-6
    zero = 1e-8
    ok = w0[0] < 0 < w0[1] and abs(w1[0]) < zero and w1[1] > zero and w2[0] > 0
    ok_m = abs(wm[0]) < zero and wm[1] > zero
    check("lem.index", ok and ok_m, "mu=%r l0=%s l1=%s l2=%s L-=%s" % (m, w0, w1, w2, wm))
    note("lem.index", "max |translation eigenvalue|", float(abs(w1[0])), max)
    note("lem.index", "max |phase eigenvalue|", float(abs(wm[0])), max)
    # thm.stab (1): eigenvalues of L_+ are (1-omega^2) times those of L
    rest = min(s * w0[1], s * w1[1], s * w2[0])
    okr = True
    if m <= 0.7311:
        okr &= s * w0[1] >= 0.749 * s
    if m >= 0.731:
        okr &= s * w0[1] >= 9 / (20 * g)
    check("thm.stab", ok and okr and rest > 0, "gamma=%r mu=%r" % (g, m))
    # reduced operator A0 = L_+ + 4 omega^2 Pi_f
    y = b.y
    row = (b.m.w * y) @ b.m.t
    proj = np.outer(y[b.m.free], row) / b.m.integ(y * y)
    ev = lowest(a_plus + 4 * wp * wp * proj, 2)
    h_g = 2 * (g - m) * b.N1 - b.N                     # sign(Q') = -sign(h)
    stable = h_g > 0
    nneg = int((ev < 0).sum())
    check("lem.reduced", nneg == (0 if stable else 1),
          "gamma=%r mu=%r h=%g ev=%s" % (g, m, h_g, ev))


def scan_stab(c, mu0):
    mu, N, N1 = c["mu"], c["N"], c["N1"]

    def muc_of(g):
        h = 2 * (g - mu) * N1 - N
        i = np.nonzero(np.diff(np.sign(h)))[0][0]
        f = lambda m: (lambda b: 2 * (g - m) * b.N1 - b.N)(exact_at(m))
        return root(f, mu[i], mu[i + 1], 30)

    gammas = [0.75 + 1e-9, 0.751, 0.8, 1.0, 1.5, 3.0, 10.0, 100.0, 1e4]
    crit = {g: muc_of(g) for g in gammas}
    # sample points (gamma, mu) on the edges of the hypotheses
    pts = []
    for g in gammas:
        mc = crit[g]
        near = [mc * (1 + s * d) for s in (-1, 1) for d in (1e-2, 1e-3, 1e-4)]
        edge = [1e-5, 1e-4, 1e-3, 1e-2, 0.749, 0.7495, 0.748, 0.74, 0.731, 0.7311,
                0.73105, 0.7312, 0.7309]
        bulk = list(RNG.uniform(1e-3, 0.73, 92))
        for m in near + edge + bulk:
            if m < g and m <= 0.7495:
                pts.append((g, float(m)))
    pts.sort(key=lambda t: t[1])
    run_parallel(index_one, pts, {"max |translation eigenvalue|": max,
                                  "max |phase eigenvalue|": max})
    print("index, reduced, stab(1): %d points %.0fs" % (len(pts), time.time() - T0), flush=True)
    # linearized equation: growing modes, on a coarser grid
    order = RNG.permutation(len(pts))
    far = [pts[i] for i in order if abs(pts[i][1] / crit[pts[i][0]] - 1) > 5e-3
           and 1e-3 <= pts[i][1] <= 0.7311]
    near = [(g, crit[g] * (1 + s * d)) for g in gammas for s in (-1, 1)
            for d in (0.03, 0.01, 0.006)]
    grow_pts = sorted(near + far, key=lambda t: t[1])
    run_parallel(grow_one, grow_pts,
                 {"smallest growth rate, upper end of its bracket": min})
    print("linearized spectrum: %d points %.0fs" % (len(grow_pts), time.time() - T0), flush=True)


def scan_sup():
    """Radial norms. Ratio sup|v| / |(1-Delta)v| must stay below 1/sqrt2."""
    bound = 1 / np.sqrt(2)
    # band limited Green function: ratio^2 = (2/pi) int_0^K k^2/(1+k^2)^2
    for K in np.geomspace(1e-3, 1e8, 700):
        ratio = np.sqrt((np.arctan(K) - K / (1 + K * K)) / np.pi) if K > 1e-2 else \
            np.sqrt(2 / np.pi * K ** 3 / 3)
        check("lem.sup", ratio <= bound * (1 + 1e-15), "K=%g ratio=%r" % (K, ratio))
        note("lem.sup", "largest ratio", float(ratio), max)
    # sums of Gaussians v = sum c exp(-a r^2)
    r = np.linspace(0, 40, 40001)
    dr = r[1] - r[0]
    for _ in range(400):
        k = RNG.integers(1, 5)
        a = 10 ** RNG.uniform(-1, 2, k)
        co = RNG.normal(size=k)
        e = np.exp(-np.outer(r * r, a))
        v = e @ co
        f = e @ (co * (1 + 6 * a)) - (e * (r * r)[:, None]) @ (co * 4 * a * a)
        nf = np.sqrt(np.sum(f * f * r * r) * dr)
        ratio = np.abs(v).max() / nf
        check("lem.sup", ratio <= bound, "gauss a=%s c=%s ratio=%r" % (a, co, ratio))


def scan_gap():
    """Discrete form: y > 0 on two pieces with downward derivative jumps,
    V >= Lambda - 1 + (ry)''/(ry), arbitrary V at the node r1."""
    s = "lem.gap"
    n, R = 400, 20.0
    d = R / (n + 1)
    r = d * np.arange(1, n + 1)
    most = 0
    for trial in range(1100):
        lam = RNG.uniform(0.05, 0.99)
        j = int(RNG.integers(3, n - 3))
        u = np.ones(n)
        for lo, hi in ((0, j), (j + 1, n)):
            x = r[lo:hi]
            a, b, k, ph = RNG.uniform(-.8, .8), RNG.uniform(0, 3), RNG.uniform(.1, 2), RNG.uniform(0, 6)
            val = np.exp(a * np.sin(k * x + ph))
            kink = RNG.choice(x)
            val *= np.exp(-b * np.abs(x - kink))          # derivative jumps down
            u[lo:hi] = val * x
        lapu = np.r_[u[1], u[2:] + u[:-2], u[-2]] - 2 * u
        lapu[0] = u[1] - 2 * u[0]
        lapu[-1] = u[-2] - 2 * u[-1]
        lapu[j - 1] = -2 * u[j - 1] + (u[j - 2] if j > 1 else 0)
        lapu[j + 1] = -2 * u[j + 1] + (u[j + 2] if j + 2 < n else 0)
        V = lam - 1 + lapu / (u * d * d)
        if trial % 2:
            V += RNG.exponential(10 ** RNG.uniform(-6, 0), n) * (RNG.random(n) < .1)
        V[j] = -10 ** RNG.uniform(0, 6) if trial % 3 else RNG.uniform(-5, 5)
        ev = sl.eigvalsh_tridiagonal(2 / d ** 2 + 1 + V, -np.ones(n - 1) / d ** 2,
                                     select="v", select_range=(-1e12, lam - 1e-7))
        most = max(most, len(ev))
        check(s, len(ev) <= 1, "trial %d: %d below Lambda=%g" % (trial, len(ev), lam))
    note(s, "largest number of eigenvalues below Lambda", most, max)


def norm_r(m, y):
    return np.sqrt(m.integ(y * y))


def neg_nk_one(mu):
    near_nk = 0
    mu = float(mu)
    b = exact_at(mu)
    m = b.m
    r = m.r
    rf = m.rf
    h = b.h
    y = b.y
    V = -6 * h ** 2 + 5 * mu * h ** 4
    w_exact = lowest(b.op())
    rwall = max(wall_radius(mu), 0.0)
    for t in range(26):
        k = RNG.uniform(.3, 2.5)
        cen = abs(RNG.normal(rwall, 1.5))
        phi = np.exp(-k * (r - cen) ** 2) + np.exp(-k * (r + cen) ** 2)
        phi /= phi.max()
        # project onto the constraints of the mesh
        yphi = m.full((r * phi)[m.free])
        # lem.neg: size of perturbation from 0 up to the threshold
        for delta in (0.0, 10 ** RNG.uniform(-8, -2), 10 ** RNG.uniform(-2, 0.3)):
            yt = y + delta * yphi
            ht = np.where(r > 0, yt / np.where(r > 0, r, 1), 0)
            ht[0] = m.d1[0] @ yt
            Vt = -6 * ht ** 2 + 5 * mu * ht ** 4
            lap = -(m.d2 @ yt)
            F = lap + yt - 2 * ht ** 2 * yt + mu * ht ** 4 * yt
            rho = norm_r(m, F)
            rho_f = norm_r(m, yt - 2 * ht ** 2 * yt + mu * ht ** 4 * yt)
            psi = m.d1 @ yt - ht               # r h' = y' - h
            psi = np.where(r > 0, psi / np.where(r > 0, r, 1), 0)   # h'
            psi2 = np.sqrt(m.integ(psi ** 2 * r ** 2))
            psi0 = np.sqrt(m.integ(psi ** 2))
            gapn = 2 * psi0 ** 2 - rho * (rho + rho_f)
            a = m.lap.copy()
            a[np.diag_indices_from(a)] += 1 + Vt[m.free]
            w = lowest(a)
            if gapn > 0:
                bnd = -gapn / psi2 ** 2
                check("lem.neg", w[0] <= bnd + 1e-5 * (1 + abs(bnd)),
                      "mu=%r delta=%g lam1=%r bound=%r" % (mu, delta, w[0], bnd))
                note("lem.neg", "smallest slack bound - lam1", float(bnd - w[0]))
        # lem.nk: choose delta so that K l(c) is at or just below 1/2
        lam = min(0.75, abs(w_exact[0]))

        def data(delta):
            yt = y + delta * yphi
            ht = np.where(r > 0, yt / np.where(r > 0, r, 1), 0)
            ht[0] = m.d1[0] @ yt
            Vt = -6 * ht ** 2 + 5 * mu * ht ** 4
            F = -(m.d2 @ yt) + yt - 2 * ht ** 2 * yt + mu * ht ** 4 * yt
            a = m.lap.copy()
            a[np.diag_indices_from(a)] += 1 + Vt[m.free]
            w = lowest(a)
            lamt = min(0.75, abs(w[0]))
            A0 = np.abs(ht).max()
            Vs = np.abs(Vt).max()
            K = 1 + Vs / lamt
            rho = norm_r(m, F)
            s = 2 * K * rho
            cc = s / np.sqrt(2)
            C1 = max(12 * A0, 20 * mu * A0 ** 3)
            C2 = 6 + 30 * mu * A0 ** 2
            ell = C1 * cc + C2 * cc ** 2 + 20 * mu * A0 * cc ** 3 + 5 * mu * cc ** 4
            hyp = w[0] < 0 and w[1] >= 0.75 and K * ell <= 0.5
            return hyp, K * ell, s, cc, ell, rho, lamt, yt, ht, Vt

        hi = 1.0
        while data(hi)[0] and hi < 1e3:
            hi *= 2
        lo = 0.0
        for _ in range(22):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if data(mid)[0] else (lo, mid)
        for delta in (lo, lo * 0.5):
            if delta <= 0:
                continue
            hyp, kl, s, cc, ell, rho, lamt, yt, ht, Vt = data(delta)
            if not hyp:
                continue
            near_nk += kl > 0.45
            dy = y - yt
            v = np.where(r > 0, dy / np.where(r > 0, r, 1), 0)
            v[0] = m.d1[0] @ dy
            n1 = norm_r(m, dy - m.d2 @ dy)
            slack = 1 + 1e-7
            ok = (n1 <= s * slack and np.abs(v).max() <= cc * slack
                  and norm_r(m, dy) <= rho / (lamt - ell) * slack
                  and np.abs(V - Vt).max() <= ell * slack)
            # uniqueness: Newton from another point of the ball returns h
            start = yt + 0.5 * (s / max(n1, 1e-300)) * RNG.uniform(-1, 1) * dy
            z = newton(m, mu, start[m.free])
            ok = ok and z is not None and np.abs(m.full(z) - y).max() < 1e-7 * (1 + np.abs(y).max())
            check("lem.nk", ok, "mu=%r delta=%g Kl=%g n1/s=%g" % (mu, delta, kl, n1 / s))
            note("lem.nk", "largest K ell(c) tested", float(kl), max)
            note("lem.nk", "largest ||(1-Lap)v||/s", float(n1 / s), max)
    return near_nk


def scan_neg_nk():
    mus = np.r_[0.0, 1e-4, np.linspace(0.02, 0.72, 40), 0.731, 0.7311]
    near_nk = sum(run_parallel(neg_nk_one, sorted(mus), {
        "smallest slack bound - lam1": min, "largest K ell(c) tested": max,
        "largest ||(1-Lap)v||/s": max}))
    print("lem.neg, lem.nk done, %d points with K l > 0.45, %.0fs" % (near_nk, time.time() - T0), flush=True)


def scan_curve_and_stab():
    c = build_curve()
    scan_stab(c, scan_curve(c))


PARTS = {
    "engine": lambda boxes: scan_engine(),
    "sup": lambda boxes: scan_sup(),
    "gap": lambda boxes: scan_gap(),
    "negnk": lambda boxes: scan_neg_nk(),
    "cert": scan_cert,
    "thin": lambda boxes: scan_thin(),
    "curve": lambda boxes: scan_curve_and_stab(),
}


def main():
    res = sys.argv[1]
    boxes = read_sweeps(res)
    print("boxes read: %d" % len(boxes), flush=True)
    parts = sys.argv[2:] or list(PARTS)
    assert set(parts) <= set(PARTS), parts
    for p in PARTS:
        if p in parts:
            PARTS[p](boxes)
    print()
    print("statement        points  failures")
    for k in sorted(COUNT):
        print("%-15s %7d %9d" % (k, COUNT[k], len(FAILS.get(k, []))))
    print()
    for k in sorted(EDGE):
        for q, v in sorted(EDGE[k].items()):
            print("%s: %s = %.10g" % (k, q, v))
    for k in sorted(FAILS):
        for f in FAILS[k][:12]:
            print("FAIL %s %s" % (k, f))
    total = sum(COUNT.values())
    bad = sum(len(v) for v in FAILS.values())
    print()
    print("total %d checks, %d failures, %.0f s" % (total, bad, time.time() - T0))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
