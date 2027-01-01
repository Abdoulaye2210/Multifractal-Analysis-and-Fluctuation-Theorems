"""Bowen's equation, Lyapunov spectrum and multifractal analysis of a horseshoe: the computations of Section 7 of [1].

The map T has the two inverse branches g1(x) = x/3 + x^2/12 and g2(x) = (2 + x)/3 on [0, 1], and C is its invariant Cantor set.
p(t) is the pressure of -t log T' on C: exp(p(t)) is the largest eigenvalue of L_t h(x) = g1'(x)^t h(g1(x)) + g2'(x)^t h(g2(x)).

[1] A. Thiam, Livšic Rigidity, Dimension and Multifractal Analysis, Conditional Measures, and Fluctuation Theorems with the
    Gallavotti-Cohen Symmetry for Axiom A Diffeomorphisms, 2026. Part VI of a series.

Run:  python horseshoe.py
"""

import mpmath as mp
import numpy as np
from numpy.polynomial import chebyshev as cheb
from scipy.optimize import brentq

LOG3 = np.log(3)
g = (lambda x: x / 3 + x * x / 12, lambda x: (2 + x) / 3)
dg = (lambda x: 1 / 3 + x / 6, lambda x: 0 * x + 1 / 3)


# ------------------------------------------------------------- collocation at Chebyshev points, double precision
class Collocation:
    def __init__(self, N=32):
        self.N = N
        self.y = (1 + np.cos(np.pi * (np.arange(N) + 0.5) / N)) / 2
        self.inv = np.linalg.inv(cheb.chebvander(2 * self.y - 1, N - 1))
        self.at = [cheb.chebvander(2 * f(self.y) - 1, N - 1) @ self.inv for f in g]
        self.log = [np.log(f(self.y)) for f in dg]

    def eigen(self, t):
        """p(t), -p'(t), eigenfunction h (values at the nodes) and eigenmeasure nu (weights), with nu(h) = 1."""
        L = sum(np.exp(t * l)[:, None] * A for l, A in zip(self.log, self.at))
        w, v = np.linalg.eig(L)
        i = w.real.argmax()
        h = v[:, i].real
        w2, u = np.linalg.eig(L.T)
        nu = u[:, w2.real.argmax()].real
        nu = nu / nu.sum()
        h = h / (nu @ h)
        slope = nu @ (sum((l * np.exp(t * l))[:, None] * A for l, A in zip(self.log, self.at)) @ h) / w[i].real
        return np.log(w[i].real), -slope, h, nu

    def pressure(self, t):
        return self.eigen(t)[0]

    def root(self):
        return brentq(self.pressure, 0.6, 0.8, xtol=1e-15, rtol=1e-15)

    def measures(self, t, n):
        """Masses of the 2^n pieces g_w([0, 1]) for the equilibrium state of -t log T', from left to right."""
        p, _, h, nu = self.eigen(t)
        x, weight = self.y[None, :].copy(), np.zeros((1, self.N))
        for _ in range(n):                                                        # from the last symbol of the word to the first one
            x, weight = (np.concatenate([f(x) for f in g]), np.concatenate([weight + t * np.log(d(x)) for d in dg]))
        H = cheb.chebvander(2 * x.ravel() - 1, self.N - 1) @ (self.inv @ h)
        return (np.exp(weight - n * p) * H.reshape(x.shape)) @ nu


def pieces(n):
    """Ends of the 2^n intervals g_w([0, 1]), from left to right."""
    a = np.array([[0.0, 1.0]])
    for _ in range(n):
        a = np.concatenate([f(a) for f in g])
    return a


def smallest_exponent():
    """chi_- = exponent of the orbit of period 2 (Proposition 7.2)."""
    x1 = 46 - 2088**0.5
    x2 = (2 + x1) / 3
    return 0.5 * LOG3 - 0.5 * np.log(1 / 3 + x2 / 6)


def sub_action(y, terms=40):
    """The functions W1 and W2 of the proof of Proposition 7.2."""
    x1 = 46 - 2088**0.5
    x2 = (2 + x1) / 3
    c1, beta = (lambda v: -np.log(1 / 3 + v / 6)), smallest_exponent()

    def W1(v):
        out = 0.0
        for _ in range(terms):
            out, v = out + c1(v) - c1(x2), g[1](g[0](v))
        return out
    return W1(y), LOG3 - beta + W1(g[1](y))


# ------------------------------------------------------------- the same with many digits
def eigen_mp(t, N):
    """Largest eigenvalue of the collocation matrix and the Chebyshev coefficients of its eigenfunction (mpmath)."""
    y = [(1 + mp.cos(mp.pi * (2 * k + 1) / (2 * N))) / 2 for k in range(N)]

    def values(c, x):
        """Chebyshev series of the coefficients c at the point x of [0, 1] (Clenshaw's formula)."""
        z, a, b = 2 * x - 1, mp.mpf(0), mp.mpf(0)
        for v in reversed(c[1:]):
            a, b = 2 * z * a - b + v, a
        return z * a - b + c[0]
    G = [(v / 3 + v * v / 12, (2 + v) / 3) for v in y]
    W = [((mp.mpf(1) / 3 + v / 6) ** t, mp.mpf(3) ** -t) for v in y]
    D = [[mp.cos(mp.pi * j * (2 * k + 1) / (2 * N)) for k in range(N)] for j in range(N)]
    h, lam = [mp.mpf(1)] * N, mp.mpf(0)
    for _ in range(400):
        c = [(2 if j else 1) * mp.fsum(D[j][k] * h[k] for k in range(N)) / N for j in range(N)]
        new = [W[k][0] * values(c, G[k][0]) + W[k][1] * values(c, G[k][1]) for k in range(N)]
        top = new[0] / h[0]
        h = [v / new[0] for v in new]
        if abs(top - lam) < mp.mpf(10) ** (-mp.mp.dps + 4):
            break
        lam = top
    return top, [v for v in c]


def enclose(t, N=56, M=96, rho=4):
    """Enclosure of exp(p(t)) in interval arithmetic (Lemma 7.1 and Appendix E). t is a string of decimals."""
    iv = mp.iv
    iv.dps = mp.mp.dps + 5
    lam, c = eigen_mp(mp.mpf(t), N)
    T, C, LAM = iv.mpf(t), [iv.mpf(v) for v in c], iv.mpf(lam)
    third = iv.mpf(1) / 3

    def series(x):
        z, a, b = 2 * x - 1, iv.mpf(0), iv.mpf(0)
        for v in reversed(C[1:]):
            a, b = 2 * z * a - b + v, a
        return z * a - b + C[0]
    size = [abs(v) for v in C]
    low = (C[0] - sum(size[1:], iv.mpf(0))).a                                     # h >= low on [0, 1]
    assert low > 0
    residual = []
    for j in range(M + 1):
        x = (1 + iv.cos(iv.pi * j / M)) / 2
        x = iv.mpf([max(x.a, 0), min(x.b, 1)])
        residual.append(iv.exp(T * iv.log(third + x / 6)) * series(x / 3 + x * x / 12) + iv.exp(-T * iv.log(iv.mpf(3))) * series((2 + x) / 3) - LAM * series(x))
    total = iv.mpf(0)                                                             # coefficients of the interpolation polynomial
    for k in range(M + 1):
        s = sum((residual[j] * iv.cos(iv.pi * ((k * j) % (2 * M)) / M) * (0.5 if j in (0, M) else 1) for j in range(M + 1)), iv.mpf(0))
        total += abs(s) * 2 / M * (0.5 if k in (0, M) else 1)
    # |e| on the Bernstein ellipse with the parameter rho: |x| <= 25/16 there, and g1, g2 map it into the ellipse with the parameter 5
    bound = lambda r: sum((s * iv.mpf(r) ** k for k, s in enumerate(size)), iv.mpf(0))
    big = (third + iv.mpf(25) / 96) ** T * bound(5) + iv.mpf(3) ** (-T) * bound(5) + LAM * bound(rho)
    error = (total + 4 * big * iv.mpf(rho) ** (-M) / (rho - 1)).b
    return iv.mpf([(LAM - iv.mpf(error) / low).a, (LAM + iv.mpf(error) / low).b])


def prove_root(lower="0.7037903522088950222433196", upper="0.7037903522088950222433197"):
    """p(lower) > 0 > p(upper), proved in interval arithmetic; since p is decreasing, the root lies between the two numbers."""
    a, b = enclose(lower), enclose(upper)
    return a.a > 1 and b.b < 1, a, b


def periodic_root(n_max):
    """Root of the determinant of L_t, truncated after the terms of the periodic points of period at most n_max."""
    words = {1: [(0,), (1,)]}
    for n in range(2, n_max + 1):
        words[n] = [w + (a,) for w in words[n - 1] for a in (0, 1)]
    multipliers = {}
    for n, ws in words.items():
        multipliers[n] = []
        for w in ws:
            x = mp.mpf(1) / 2
            for _ in range(int(mp.mp.dps * 2.2 / n) + 3):
                for a in reversed(w):
                    x = x / 3 + x * x / 12 if a == 0 else (2 + x) / 3
            d = mp.mpf(1)
            for a in reversed(w):
                d *= (mp.mpf(1) / 3 + x / 6) if a == 0 else mp.mpf(1) / 3
                x = x / 3 + x * x / 12 if a == 0 else (2 + x) / 3
            multipliers[n].append(d)

    def determinant(t):
        trace = {n: mp.fsum(d**t / (1 - d) for d in ds) for n, ds in multipliers.items()}
        a = [mp.mpf(1)]
        for n in range(1, n_max + 1):
            a.append(-mp.fsum(trace[k] * a[n - k] for k in range(1, n + 1)) / n)
        return mp.fsum(a)
    return mp.findroot(determinant, (mp.mpf("0.70"), mp.mpf("0.71")), solver="anderson", tol=mp.mpf(10) ** (-2 * mp.mp.dps + 20))


# ------------------------------------------------------------- linear horseshoes: closed formulas
def bernoulli_spectrum(q, w=0.7):
    """T(q), local dimension -T'(q) and dimension spectrum for the Bernoulli measure (w, 1 - w) on the linear horseshoe."""
    a, b = w**q, (1 - w) ** q
    T = np.log(a + b) / LOG3
    alpha = -(a * np.log(w) + b * np.log(1 - w)) / (a + b) / LOG3
    return T, alpha, T + q * alpha


def four_branches(a, q, r=(0.34, 0.26, 0.16, 0.10), G=(0, 0, 1, 1)):
    """T_a(q): the solution T of sum exp(q (G_i - a)) r_i^T = 1 (Figure 3)."""
    return np.array([brentq(lambda T: sum(np.exp(v * (x - a)) * s**T for x, s in zip(G, r)) - 1, -60, 60) for v in np.atleast_1d(q)])


if __name__ == "__main__":
    c = Collocation()
    t = c.root()
    print(f"dimension of C: {t:.14f}   chi_- = {smallest_exponent():.14f}")
    for name, s in (("measure of full dimension", t), ("maximal entropy", 0.0), ("equilibrium state of phi^u", 1.0)):
        p, chi = c.eigen(s)[:2]
        print(f"  {name:28s} exponent {chi:.12f}   entropy {p + s * chi:.12f}   dimension {(p + s * chi) / chi:.12f}")
    mp.mp.dps = 55
    good, a, b = prove_root()
    print("\ninterval arithmetic: p(0.7037903522088950222433196) > 0 > p(0.7037903522088950222433197) proved:", bool(good))
    print("  exp(p) - 1 in", mp.nstr(mp.mpf(a.a) - 1, 8), "...", mp.nstr(mp.mpf(a.b) - 1, 8), "and in", mp.nstr(mp.mpf(b.a) - 1, 8), "...", mp.nstr(mp.mpf(b.b) - 1, 8))
    mp.mp.dps = 40
    for n in (6, 8, 10):
        print(f"  periodic points of period at most {n:2d}: difference {mp.nstr(abs(periodic_root(n) - mp.mpf('0.70379035220889502224331965')), 3)}")
