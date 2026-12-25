#!/usr/bin/env python3
"""Figures. Usage: python3 make_figures.py   (writes PNGs beside this file and in ../intro)

Curves use the enclosures of the sweep files in ../results; the open circles are the certified
brackets of ../results/brackets.txt. The profiles, and the integral that gives E/Q along the
curves, are ordinary double precision numerics and are drawn as illustrations.
"""
import os, re, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
sys.path.insert(0, os.path.join(ROOT, "code"))
import mpcheck
BLUE, ORANGE, AQUA, INK, INK2, GRID = "#257de0", "#f47230", "#00b894", "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 11, "axes.edgecolor": INK2, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": .8, "axes.axisbelow": True, "lines.linewidth": 2,
    "mathtext.fontset": "cm"})

def sweep():
    """P and P' are enclosed on each box; use midpoints at the box centre."""
    pat = re.compile(r"box \d+ \[(\S+?),(\S+?)\] mu=\S+ (\w) .* P=\[(\S+?),(\S+?)\] P1=\[(\S+?),(\S+?)\]")
    rows = []
    for k in (1, 2, 3):
        for ln in open(os.path.join(RES, "sweep_%d.txt" % k)):
            m = pat.match(ln)
            if m:
                v = [float.fromhex(m.group(i)) for i in (1, 2, 4, 5, 6, 7)]
                rows.append((.5 * (v[0] + v[1]), .5 * (v[2] + v[3]), .5 * (v[4] + v[5]), "ABC".index(m.group(3))))
    return np.array(rows).T

def brackets():
    out = {}
    for ln in open(os.path.join(RES, "brackets.txt")):
        m = re.match(r"bracket (\w+) gamma=(\d+)/(\d+) .* omega=\[(\S+?),(\S+?)\]", ln)
        if m and m.group(3) != "0":
            out[m.group(1), int(m.group(2)) / int(m.group(3))] = .5 * sum(float.fromhex(m.group(i)) for i in (4, 5))
    return out

mu, P, P1, reg = sweep()
a = mu * P1 - P / 2
N, dN = P / mu ** .5, a / mu ** 1.5
# G = int |grad g|^2 satisfies G' = 3N/2, G(0) = 0; substitute mu = x^2
x = mu ** .5
G = np.concatenate([[3 * P[0] * x[0]], 3 * P[0] * x[0] + np.cumsum(1.5 * (P[1:] + P[:-1]) * np.diff(x))])
beta = 1 - G / (3 * mu * N)
BR = brackets()
WC1, WA1 = BR["crit", 1.0], BR["abs", 1.0]

def save(fig, name, where=HERE):
    fig.savefig(os.path.join(where, name), dpi=200, bbox_inches="tight", facecolor="white", metadata={"Software": None})
    plt.close(fig)

def curve(gam):
    w = np.sqrt(1 - mu / gam)
    return w, w * gam ** .5 * N * 4 * np.pi, w + mu / gam * (1 - beta) / w

def phase():
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    g = np.linspace(.75, 3, 600)
    wmin = np.sqrt(1 - .75 / g)
    ok = a > 0
    gc = mu[ok] + mu[ok] * P[ok] / (2 * a[ok]); wc = np.sqrt(1 - mu[ok] / gc)
    o = np.argsort(gc); WC = np.interp(g, gc[o], wc[o])
    ok = beta > .5
    ga = mu[ok] * beta[ok] ** 2 / (2 * beta[ok] - 1); wa = np.sqrt(np.maximum(0, 1 - mu[ok] / ga))
    o = np.argsort(ga); WA = np.interp(g, ga[o], wa[o])
    ax.fill_between(g, 0, wmin, color="#f3f3f3", lw=0)
    ax.fill_between(g, wmin, WA, color=AQUA, alpha=.22, lw=0)
    ax.fill_between(g, WA, WC, color=BLUE, alpha=.22, lw=0)
    ax.fill_between(g, WC, 1, color=ORANGE, alpha=.28, lw=0)
    ax.plot(g, wmin, color=INK2, label=r"$\omega_{\min}$"); ax.plot(g, WA, color=AQUA, label=r"$\omega_{\mathrm{abs}}$")
    ax.plot(g, WC, color=BLUE, label=r"$\omega_{\mathrm{c}}$")
    for (k, gg), w in BR.items():
        if gg <= 3: ax.plot(gg, w, "o", mfc="white", mec=INK, ms=5, zorder=5, clip_on=False)
    ax.text(1.6, .25, "no Q-balls", color=INK2)
    ax.text(1.35, .77, "stable, $E<Q$"); ax.annotate("stable, $E>Q$", xy=(1.72, .945), xytext=(1.85, 1.045), ha="center", arrowprops=dict(arrowstyle="-", color=INK2))
    ax.annotate("unstable", xy=(1.05, .975), xytext=(1.0, 1.045), ha="center", arrowprops=dict(arrowstyle="-", color=INK2))
    ax.set(xlim=(.75, 3), ylim=(0, 1.08), xlabel=r"$\gamma$", ylabel=r"$\omega$"); ax.legend(frameon=False, loc="lower right")
    save(fig, "fig1_phase.png")

def charge():
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.8))
    for k, c, l in ((0, ORANGE, "(A)"), (1, INK, "(B)"), (2, AQUA, "(C)")):
        ax[0].plot(mu[reg == k], 4 * np.pi * N[reg == k], color=c, label=l)
    ax[0].set(yscale="log", xlabel=r"$\mu$", ylabel=r"$N(\mu)$", xlim=(0, .75), ylim=(20, 1e5))
    ax[0].legend(frameon=False, title="inequality used")
    w, Q, eq = curve(1.0)
    for lo, hi, c, l in ((0, WA1, AQUA, "stable, $E<Q$"), (WA1, WC1, BLUE, "stable, $E>Q$"), (WC1, 1, ORANGE, "unstable")):
        s = (w >= lo) & (w <= hi); ax[1].plot(Q[s], eq[s], color=c, label=l)
    ax[1].axhline(1, color=INK2, lw=1, ls="--")
    ax[1].set(xlabel=r"$Q$", ylabel=r"$E/Q$", xlim=(20, 90), ylim=(.94, 1.03)); ax[1].legend(frameon=False)
    fig.tight_layout(); save(fig, "fig2_charge.png")

def profile(m, X=30.):
    """h on (0, X): shooting, continued by the decaying solution A exp(-r)/r."""
    def rhs(r, y): return [y[1], -2 * y[1] / r + y[0] - 2 * y[0] ** 3 + m * y[0] ** 5]
    h0 = mpcheck.guess(m); r0 = 1e-3; c = (h0 - 2 * h0 ** 3 + m * h0 ** 5) / 6
    e1 = lambda r, y: y[0]; e2 = lambda r, y: y[1]
    e1.terminal = e2.terminal = True; e2.direction = 1
    s = solve_ivp(rhs, (r0, X), [h0 + c * r0 ** 2, 2 * c * r0], events=(e1, e2), rtol=1e-11, atol=1e-13, dense_output=True)
    e = max(.6 * s.t[-1], s.t[-1] - 8); he = s.sol(e)[0]; print("profile mu=%.4f h(0)=%.6f matched at %.2f, h=%.1e" % (m, h0, e, he))
    return lambda r: np.where(r < e, s.sol(np.minimum(r, e))[0], he * e / r * np.exp(e - r))

def profiles():
    fig, ax = plt.subplots(figsize=(6.6, 3.9))
    for w, c, l in ((.97, ORANGE, "unstable"), (WC1, INK, r"$\omega_{\mathrm{c}}$"), (WA1, BLUE, r"$\omega_{\mathrm{abs}}$"), (.6, AQUA, "stable, $E<Q$")):
        m = 1 - w * w; h = profile(m)
        r = np.linspace(1e-3, 30 * m ** .5, 1500); ax.plot(r / m ** .5, m ** .5 * h(r), color=c, label=r"$\omega=%.3f$, %s" % (w, l))
    ax.set(xlim=(0, 14), ylim=(0, 1.75), xlabel=r"$r$", ylabel=r"$f(r)$"); ax.legend(frameon=False, loc="upper right", ncol=2, fontsize=10)
    save(fig, "fig3_profiles.png")

def intro():
    fig, ax = plt.subplots(figsize=(7, 4)); w, Q, eq = curve(1.0)
    for lo, hi, c, l in ((0, WA1, AQUA, "stable, cheaper than free particles"), (WA1, WC1, BLUE, "stable, but dearer than free particles"), (WC1, 1, ORANGE, "unstable")):
        s = (w >= lo) & (w <= hi); ax.plot(w[s], Q[s], color=c, lw=3, label=l)
    k = np.argmin(Q); ax.plot(w[k], Q[k], "o", color=INK, ms=7); ax.annotate("least charge:\nthe turning point", (w[k], Q[k]), (.93, 75), ha="center", arrowprops=dict(arrowstyle="-", color=INK2))
    ax.set(xlabel=r"turning speed $\omega$", ylabel="charge $Q$", xlim=(.75, 1), ylim=(0, 140)); ax.legend(frameon=False, loc="upper center")
    save(fig, "fig_turning.png", os.path.join(ROOT, "intro"))
    print("gamma=1: min Q near omega=%.5f, Q=%.3f; beta(0.5)=%.6f" % (w[k], Q[k], np.interp(.5, mu, beta)))

phase(); charge(); profiles(); intro()
