"""Draws the figures of the folder figures/ from the tables of data/. Run:  python figures.py"""

import pathlib

import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline

import horseshoe as H
from plotstyle import *

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "figures"
LOG3, LOG2 = np.log(3), np.log(2)
ROOT = 0.70379035220889


def table(name):
    return pd.read_csv(HERE / "data" / f"{name}.csv")


def finish(fig, name):
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / f"{name}.png")
    plt.close(fig)


def cantor():
    fig = plt.figure(figsize=(10.6, 4.3))
    a, b = axes(fig, 0.6, 1.1, 2.8, 2.8), axes(fig, 4.3, 1.1, 5.1, 2.8)
    x = np.linspace(0, 5 / 12, 200)
    a.plot(x, -2 + np.sqrt(4 + 12 * x), color=SKY, lw=2.4)
    a.plot([2 / 3, 1], [0, 1], color=SKY, lw=2.4)
    a.plot([0, 1], [0, 1], color=GRAY, lw=0.8)
    x1 = 46 - 2088**0.5
    x2 = (2 + x1) / 3
    a.plot([x1, x1, x2, x2, x1], [x1, x2, x2, x1, x1], color=CORAL, lw=1.5)
    a.plot([x1, x2], [x2, x1], "o", color=CORAL, ms=7, mec="white", mew=1, zorder=5)
    a.plot([0, 1], [0, 1], "o", color=LEAF, ms=7, mec="white", mew=1, zorder=5, clip_on=False)
    a.set(xlim=(0, 1), ylim=(0, 1), aspect="equal", xticks=[0, 0.5, 1], yticks=[0, 0.5, 1], xlabel="$x$", ylabel="$T(x)$", title="(a) the map $T$")
    lo, hi = H.smallest_exponent(), LOG3
    for n in range(1, 9):
        for p, q in H.pieces(n):
            rate = -np.log(q - p) / n
            b.fill([p, q, q, p], [-n - 0.4, -n - 0.4, -n + 0.4, -n + 0.4], fc=LIGHTMAP(np.clip((rate - 0.92) / (hi - 0.92), 0, 1)), ec="none")
    b.set(xlim=(-0.01, 1.01), ylim=(-8.6, -0.4), yticks=range(-8, 0), yticklabels=range(8, 0, -1), xlabel="$x$", ylabel="level $n$", title="(b) the construction of the Cantor set $C$")
    b.grid(False)
    color_bar(fig, (9.65, 1.1, 0.16, 2.8), LIGHTMAP, 0.92, hi, "exponent", ticks=[0.95, 1.0, 1.05])
    key(fig, [line(SKY, "graph of $T$", 2.4), line(CORAL, "orbit of period 2, smallest exponent 0.9360", 1.5), dots(LEAF, r"fixed points, largest exponent $\log 3$", 7)], 3, 5.3, 0.4)
    finish(fig, "cookie_cutter")


def spectrum():
    p, s, t = table("pressure"), table("lyapunov_spectrum"), table("lyapunov_table")
    fig = plt.figure(figsize=(10.6, 4.2))
    a, b = axes(fig, 0.7, 1.1, 3.6, 2.7), axes(fig, 5.5, 1.1, 4.75, 2.7)
    a.axhline(0, color=GRAY, lw=0.8)
    a.plot(p.tau, p.p, color=SKY, lw=2.2)
    a.plot(0, LOG2, "o", color=LEAF, ms=8, mec="white", mew=1, zorder=5)
    a.plot(ROOT, 0, "o", color=CORAL, ms=8, mec="white", mew=1, zorder=5)
    a.set(xlim=(-1, 2), ylim=(-1.4, 1.8), xlabel=r"$\tau$", ylabel=r"$p(\tau)$", title=r"(a) pressure of $-\tau\log T'$")
    lo, hi = H.smallest_exponent(), LOG3
    for v in (lo, hi):
        b.axvline(v, color=LILAC, ls=DASH, lw=1.5)
    A, hh, D = (np.r_[end0, s[k][::-1], end1] for k, end0, end1 in (("a", lo, hi), ("h", 0, 0), ("D", 0, 0)))
    b.plot(A, hh, color=LEAF, lw=2.2)
    b.plot(A, D, color=SKY, lw=2.2)
    b.plot(t.a, t.D, "o", color=SKY, ms=4.5, mew=0)
    b.plot(t.a, t.h, "o", color=LEAF, ms=4.5, mew=0)
    b.plot(0.98297267, ROOT, "o", color=CORAL, ms=8, mec="white", mew=1, zorder=5)
    b.set(xlim=(0.925, 1.11), ylim=(0, 0.78), xlabel="Lyapunov exponent $a$", title="(b) Lyapunov spectrum")
    key(fig, [line(SKY, r"pressure; dimension $D(a)$", 2.2), line(LEAF, "entropy $h(a)$", 2.2), dots(CORAL, "dimension of $C$, 0.70379", 8), dots(LEAF, r"entropy $\log 2$", 8), line(LILAC, "extreme exponents", 1.5, DASH)], 5, 5.3, 0.38, columnspacing=1.4)
    finish(fig, "lyapunov_spectrum")


def convergence():
    c, p = table("collocation_errors"), table("periodic_point_errors")
    fig = plt.figure(figsize=(10.6, 4.1))
    a, b = axes(fig, 0.85, 1.1, 5.0, 2.65), axes(fig, 7.05, 1.1, 3.2, 2.65)
    a.axhline(2.0**-52, color=LIGHT, lw=5)
    for name, color in (("error_t=-4", CORAL), ("error_t=t_u", SKY), ("error_t=1", LEAF)):
        a.semilogy(c.N, c[name], "-o", color=color, ms=5, mew=0)
    a.set(xlim=(2, 42), ylim=(1e-62, 10), yticks=[1e-60, 1e-45, 1e-30, 1e-15, 1], xlabel="number $N$ of the Chebyshev points", ylabel="error of the pressure", title="(a) collocation method")
    b.semilogy(p.largest_period, p.error_of_t_u, "-o", color=LILAC, ms=5.5, mew=0)
    b.set(xlim=(1.5, 10.5), ylim=(1e-26, 10), xticks=[2, 4, 6, 8, 10], yticks=[1e-24, 1e-16, 1e-8, 1], xlabel="largest period", ylabel="error of the dimension", title="(b) periodic points")
    key(fig, [line(CORAL, "$t=-4$", marker="o", ms=5, mew=0), line(SKY, "$t=t_u$", marker="o", ms=5, mew=0), line(LEAF, "$t=1$", marker="o", ms=5, mew=0), line(LIGHT, "double precision", 5), line(LILAC, "determinant of the transfer operator", marker="o", ms=5.5, mew=0)], 5, 5.3, 0.38)
    finish(fig, "convergence")


def measures():
    m, c = table("equilibrium_measures"), table("cylinder_masses")
    fig = plt.figure(figsize=(10.6, 4.2))
    a, b, d = axes(fig, 0.65, 1.1, 2.6, 2.7), axes(fig, 4.15, 1.1, 2.75, 2.7), axes(fig, 7.5, 1.1, 2.15, 2.7)
    x = np.stack([m.left_end, m.right_end], 1).ravel()
    F0 = np.stack([np.cumsum(m.maximal_entropy) - m.maximal_entropy, np.cumsum(m.maximal_entropy)], 1).ravel()
    a.fill_between(x, F0, color="#DCEFFA", lw=0)
    a.plot(x, F0, color=SKY, lw=2)
    a.set(xlim=(0, 1), ylim=(0, 1), xticks=[0, 0.5, 1], yticks=[0, 0.5, 1], xlabel="$x$", title=r"(a) distribution function of $\mu_0$")
    b.axhline(0, color=GRAY, lw=0.8)
    for name, color in (("full_dimension", LEAF), ("equilibrium_state_phi_u", CORAL)):
        v = m[name]
        b.plot(x, np.stack([np.cumsum(v) - v, np.cumsum(v)], 1).ravel() - F0, color=color, lw=1.6)
    b.set(xlim=(0, 1), ylim=(-0.027, 0.027), xticks=[0, 0.5, 1], xlabel="$x$", title="(b) differences of two others")
    cmap = LinearSegmentedColormap.from_list("two", ["#F28C6A", "#FBDACC", "#FFFFFF", "#CBE7F8", "#56B4E9"])
    top = c["log2_of_2^n_mass"].abs().max()
    for n, f in c.groupby("n"):
        v = f["log2_of_2^n_mass"].values
        d.imshow(v[None, :], extent=(0, 1, -n - 0.42, -n + 0.42), cmap=cmap, vmin=-top, vmax=top, aspect="auto", interpolation="nearest")
    d.set(xlim=(0, 1), ylim=(-7.6, -0.4), yticks=range(-7, 0), yticklabels=range(7, 0, -1), xticks=[0, 0.5, 1], xlabel=r"$\mu_0$-measure", title="(c) masses, level $n$")
    d.grid(False)
    color_bar(fig, (9.82, 1.1, 0.14, 2.7), cmap, -top, top, r"$\log_2$", ticks=[-1, -0.5, 0, 0.5, 1] if top > 1 else [-0.8, -0.4, 0, 0.4, 0.8])
    key(fig, [line(SKY, r"measure of maximal entropy $\mu_0$", 2), line(LEAF, "measure of full dimension", 1.6), line(CORAL, r"equilibrium state of $\varphi^u$", 1.6)], 3, 5.3, 0.38)
    finish(fig, "equilibrium_measures")


def sub_action():
    s = table("sub_action")
    fig = plt.figure(figsize=(10.6, 4.1))
    a, b = axes(fig, 0.75, 1.05, 4.2, 2.65), axes(fig, 6.05, 1.05, 4.2, 2.65)
    for p, q in ((0, 5 / 12), (2 / 3, 1)):
        a.axvspan(p, q, color="#F5F7F8", lw=0)
        i = (s.y >= p) & (s.y <= q)
        a.plot(s.y[i], np.minimum(s.W1, s.W2)[i], color=LIGHT, lw=7)
    a.plot(s.y, s.W1, color=SKY, lw=2)
    a.plot(s.y, s.W2, color=CORAL, lw=2)
    a.set(xlim=(0, 1), ylim=(-0.13, 0.34), xlabel="$y$", title=r"(a) the functions $W_1$, $W_2$ and $V=\min(W_1,W_2)$")
    beta = H.smallest_exponent()
    V = lambda y: np.minimum(*H.sub_action(y))
    for j in (0, 1):
        for k in (0, 1):
            y = np.linspace(0, 1, 80)
            z = H.g[k](y)
            x = H.g[j](z)
            left = -np.log(H.dg[j](z))
            right = beta + V(z) - V(x)
            b.axvspan(x[0], x[-1], color="#F5F7F8", lw=0)
            b.fill_between(x, right, left, color="#FDF2DA", lw=0)
            b.plot(x, left, color=SKY, lw=2.6)
            b.plot(x, right, color=CORAL, lw=1.8, ls=DASH)
    b.axhline(beta, color=LILAC, lw=1.5, ls=(0, (1.5, 2)))
    b.set(xlim=(0, 1), ylim=(0.68, 1.13), xlabel="$x$", title=r"(b) $\log T'$ and $\chi_-+V\circ T-V$")
    key(fig, [line(SKY, "$W_1$; $\\log T'$", 2.2), line(CORAL, r"$W_2$; $\chi_-+V\circ T-V$", 2.0), line(LIGHT, "$V$", 7), area("#FDF2DA", "positive difference"), line(LILAC, r"$\chi_-=0.9360$", 1.5, (0, (1.5, 2)))], 5, 5.3, 0.38)
    finish(fig, "sub_action")


def multifractal():
    s, f = table("bernoulli_spectrum"), table("four_branches")
    fig = plt.figure(figsize=(10.6, 7.2))
    a, b = axes(fig, 0.75, 4.55, 4.2, 2.3), axes(fig, 6.05, 4.55, 4.2, 2.3)
    c, d = axes(fig, 0.75, 1.0, 4.2, 2.3), axes(fig, 6.05, 1.0, 4.2, 2.3)
    w = np.array([1.0])
    for _ in range(9):
        w = np.concatenate([0.7 * w, 0.3 * w])
    left = np.array([0.0])
    for k in range(1, 10):
        left = np.sort(np.concatenate([left, left + 2 * 3.0**-k]))
    a.vlines(left, 0, np.log10(w) + 5, color=LIGHTMAP((np.log10(w) + 4.8) / 4.8), lw=1.3)
    a.set(xlim=(-0.01, 1.01), ylim=(0, 4.2), yticks=[0, 1, 2, 3, 4], yticklabels=["$10^{-5}$", "$10^{-4}$", "$10^{-3}$", "$10^{-2}$", "$10^{-1}$"], xlabel="$x$", title="(a) masses of a Bernoulli measure (0.7, 0.3)")
    tu = LOG2 / LOG3
    x = np.linspace(0, 1.2, 200)
    b.plot(x, np.minimum(x, tu), color=LIGHT, lw=6)
    b.plot(s.alpha, s.dimension, color=SKY, lw=2.2)
    i = (s.q - 1).abs().idxmin()
    b.plot(s.alpha[i], s.dimension[i], "o", color=CORAL, ms=8, mec="white", mew=1, zorder=5)
    b.set(xlim=(0.25, 1.17), ylim=(0, 0.7), xlabel="local dimension", title="(b) its dimension spectrum")
    Q = np.linspace(-6, 6, 241)
    shade = LinearSegmentedColormap.from_list("s", [CORAL, SAND, LEAF, SKY, LILAC])
    values = (0.0, 0.1, 0.25, 0.37, 0.55, 0.8, 1.0)
    for v in values:
        T = H.four_branches(v, Q)
        c.plot(Q, T, color=shade(v), lw=1.8)
        k = (f.a - v).abs().idxmin()
        if 0 < v < 1:
            c.plot(f.q_a[k], H.four_branches(v, f.q_a[k]), "o", color=shade(v), ms=6.5, mec="white", mew=0.8, zorder=5)
            d.plot(v, f.D[k], "o", color=shade(v), ms=8, mec="white", mew=1, zorder=5)
    c.set(xlim=(-6, 6), ylim=(0, 2.0), xlabel="$q$", title="(c) $T_a(q)$ for seven values of $a$")
    d.plot(f.a, f.D, color=GRAY, lw=1.8, zorder=2)
    d.set(xlim=(-0.05, 1.05), ylim=(0, 1.1), xlabel="$a$", title="(d) dimension of the level sets, four branches")
    key(fig, [line(SKY, "dimension spectrum", 2.2), line(LIGHT, "upper bound", 6), dots(CORAL, "dimension of the measure, 0.5560", 8)], 3, 5.3, 3.98)
    key(fig, [line(shade(v), f"$a={v}$", 1.8) for v in values] + [line(GRAY, "$D(a)=\\min_q T_a(q)$", 1.8)], 8, 5.3, 0.38, columnspacing=1.1, handlelength=1.5)
    finish(fig, "multifractal_spectra")


def fluctuation():
    p = table("volume_contraction_pressure")
    fig = plt.figure(figsize=(10.6, 4.2))
    a, b = axes(fig, 0.7, 1.1, 4.5, 2.7), axes(fig, 6.2, 1.1, 4.05, 2.7)
    s, P = p.s.values, p.P_plus.values
    f = CubicSpline(s, P)
    x = np.linspace(-2, 1, 301)
    a.axhline(0, color=GRAY, lw=0.8)
    a.axvline(-0.5, color=LILAC, lw=1.5, ls=DASH)
    a.plot(x, f(x) + f(-1 - x), color=LILAC, lw=2.4)
    a.plot(x, f(x), color=SKY, lw=2)
    a.plot(x, f(x - 1), color=CORAL, lw=2)
    for v in (-1, 0):
        a.plot(v, 0, "o", color=LILAC, ms=7, mec="white", mew=1, zorder=5)
    a.set(xlim=(-2, 1), ylim=(-0.13, 0.9), xlabel="$s$", title="(a) growth rates of $e^{sS_n\\varsigma}$")
    t = np.linspace(-2.9, 1.9, 2001)
    m, I = f(t, 1), t * f(t, 1) - f(t)
    b.plot(m, I, color=SKY, lw=2)
    b.plot(m, I + m, color=CORAL, lw=2)
    y = np.arange(0.05, 0.47, 0.05)
    plus = np.interp(y, m, I)
    minus = np.interp(y, m, I + m)
    b.plot([0, 0.52], [0, 0.52], color=GRAY, lw=1, ls=(0, (1.5, 2)))
    b.plot(y, minus - plus, "o", color=GRAY, ms=5, mew=0, zorder=4)
    for v, color in ((0.2195, SKY), (-0.1819, CORAL)):
        b.plot(v, 0, "o", color=color, ms=8, mec="white", mew=1, zorder=5, clip_on=False)
    b.set(xlim=(-0.45, 0.62), ylim=(0, 0.52), xlabel="$a$", title="(b) rate functions of the averages")
    key(fig, [line(SKY, "$P_g^+$; $I_g^+$", 2), line(CORAL, "$P_g^-$; $I_g^-$", 2), line(LILAC, r"$P_F^+$ for $F=g\times g^{-1}$, symmetric", 2.4), line(GRAY, "difference $I_g^-(a)-I_g^+(a)=a$", 1, (0, (1.5, 2)), marker="o", ms=5, mew=0)], 4, 5.3, 0.38)
    finish(fig, "fluctuation_theorem")


def relation():
    h, r = table("entropy_production_histogram"), table("relative_variance")
    fig = plt.figure(figsize=(10.6, 4.2))
    a, b, c = axes(fig, 0.75, 1.1, 2.9, 2.7), axes(fig, 4.45, 1.1, 2.55, 2.7), axes(fig, 7.85, 1.1, 2.4, 2.7)
    b.plot([0, 9], [0, 9], color=LIGHT, lw=6)
    for n, color in ((4, SAND), (8, LEAF), (16, SKY)):
        e = h[h.n == n].set_index("sum")
        shown = e[e["count"] >= 10]
        a.semilogy(shown.index, shown.density, color=color, lw=1.8)
        t = np.array([v for v in e.index if v > 0 and -v in e.index and min(e["count"][v], e["count"][-v]) >= 40])
        up, down = e["count"][t].values, e["count"][-t].values
        b.errorbar(t, np.log(up / down), 2 * np.sqrt(1 / up + 1 / down), fmt="o", color=color, ms=4.5, mew=0, elinewidth=1)
    a.axvline(0, color=GRAY, lw=0.8)
    a.set(xlim=(-9, 17), ylim=(1e-6, 1), yticks=[1e-6, 1e-4, 1e-2, 1], xlabel=r"$t=S_n\varsigma_F$", ylabel="density", title=r"(a) distribution of $S_n\varsigma_F$")
    b.set(xlim=(0, 9), ylim=(0, 9), xticks=[0, 3, 6, 9], yticks=[0, 3, 6, 9], xlabel="$t$", ylabel="$\\log$ of the quotient", title="(b) densities at $t$ and $-t$")
    x = np.linspace(0.05, 7, 200)
    c.plot(x, 2 * x / np.expm1(x), color=LILAC, ls=DASH)
    c.axhline(2, color=GRAY, ls=(0, (1.5, 2)), lw=1.5)
    c.plot(r.Sigma_n, r.Sigma_n_times_relative_variance, "-o", color=CORAL, ms=5, mew=0)
    c.set(xlim=(0, 6.6), ylim=(0, 2.3), xlabel=r"mean $\Sigma_n$", title=r"(c) $\Sigma_n\times$ relative variance")
    key(fig, [line(SAND, "$n=4$", 1.8), line(LEAF, "$n=8$", 1.8), line(SKY, "$n=16$", 1.8), line(LIGHT, "slope 1", 6), line(CORAL, "exact, $n=1,\\ldots,16$", marker="o", ms=5, mew=0), line(LILAC, r"lower bound $2\Sigma/(e^\Sigma-1)$", style=DASH), line(GRAY, "2", 1.5, (0, (1.5, 2)))], 7, 5.3, 0.38, columnspacing=1.1, handlelength=1.6)
    finish(fig, "fluctuation_relation")


if __name__ == "__main__":
    for picture in (cantor, spectrum, convergence, measures, sub_action, multifractal, fluctuation, relation):
        picture()
        print("drawn:", picture.__name__)
