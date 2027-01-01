"""Fluctuations of the contraction of volume for the maps f_d(x1, x2) = (2 x1 + x2 + d sin(2 pi x1) / (2 pi), x1 + x2) of the torus.

s_g = -log |det Dg| for g = f_d; P(s) is the growth rate of the integral of exp(s S_n s_g) over the torus (Section 6 of [1]).
F = g x g^(-1) is a reversible map, for which the fluctuation theorem of Gallavotti and Cohen holds.

Run:  python fluctuation.py
"""

import numpy as np
from scipy.special import jv

TWO_PI = 2 * np.pi


class Operator:
    """h -> exp(s s_g) h(g) in the Fourier basis, for the frequencies of modulus at most `top` in each coordinate."""
    def __init__(self, d=0.8, top=36, margin=24):
        self.d, self.top, self.margin = d, top, margin
        k = np.arange(-top, top + 1)
        self.k, self.K = k, len(k)
        self.l = np.arange(-top - margin, top + margin + 1)
        m1, m2 = (a.ravel() for a in np.meshgrid(k, k, indexing="ij"))
        self.row = m1 + m2
        self.keep = np.abs(self.row) <= top
        # h(g): the frequency (m1, m2) goes to (2 m1 + m2 + j, m1 + m2) with the weight J_j(m1 d)
        self.J = jv(self.l[:, None] - (2 * m1 + m2), m1 * d)[:, self.keep]
        self.target = self.row[self.keep] + top

    def weight(self, s, n=1024):
        """Fourier coefficients of (1 + d cos(2 pi x))^(-s), as the matrix of the multiplication."""
        x = np.arange(n) / n
        c = np.fft.fft((1 + self.d * np.cos(TWO_PI * x)) ** (-s)).real / n
        return c[(self.k[:, None] - self.l) % n]

    def apply(self, E, v):
        B = np.zeros((self.K, len(self.l)))                                       # one row for each second frequency
        np.add.at(B, self.target, (self.J * v[self.keep]).T)
        return (B @ E.T).T.ravel()

    def start(self):
        v = np.zeros(self.K * self.K)
        v[v.size // 2] = 1.0
        return v

    def pressure(self, s, steps=3000):
        E, v, old = self.weight(s), self.start(), 0.0
        v += 1e-3 * np.exp(-np.hypot(*np.meshgrid(self.k, self.k)).ravel())
        for step in range(steps):
            w = self.apply(E, v)
            lam = w[v.size // 2] / v[v.size // 2]
            v = w / np.abs(w).max()
            if step > 60 and abs(lam - old) < 1e-14 * abs(lam):
                break
            old = lam
        return np.log(lam)

    def finite(self, s, n_max):
        """log of the integral of exp(s S_n s_g) over the torus, n = 1, ..., n_max."""
        E, v, out = self.weight(s), self.start(), []
        for _ in range(n_max):
            v = self.apply(E, v)
            out.append(np.log(v[v.size // 2]))
        return np.array(out)


def derivative(f, x, h=0.02):
    a, b, c, d = (f(x + k * h) for k in (-2, -1, 1, 2))
    return (a - 8 * b + 8 * c - d) / (12 * h)


def second(f, x, h=0.02):
    a, b, m, c, d = (f(x + k * h) for k in (-2, -1, 0, 1, 2))
    return (-a + 16 * b - 30 * m + 16 * c - d) / (12 * h * h)


def relative_variance(op, n_max=16, h=0.02):
    """Mean of S_n s_F with respect to the volume and mean times relative variance, n = 1, ..., n_max (Figure 8)."""
    K = {k: op.finite(k * h, n_max) + op.finite(-1 - k * h, n_max) for k in range(-2, 3)}
    mean = (K[-2] - 8 * K[-1] + 8 * K[1] - K[2]) / (12 * h)
    var = (-K[-2] + 16 * K[-1] - 30 * K[0] + 16 * K[1] - K[2]) / (12 * h * h)
    return mean, var / mean


def simulate(n_values, d=0.8, points=400000, rounds=12, seed=7):
    """Sums S_n s_F along independent orbits of g and of its inverse, after 50 steps: the SRB measure of F = g x g^(-1)."""
    rng = np.random.default_rng(seed)
    N, out = max(n_values), {n: [] for n in n_values}
    for _ in range(rounds):
        x, y = rng.random((2, points)), rng.random((2, points))
        S = np.zeros(points)
        for k in range(-50, N):
            if k >= 0:
                S -= np.log1p(d * np.cos(TWO_PI * x[0]))
            x = np.array([(2 * x[0] + x[1] + d / TWO_PI * np.sin(TWO_PI * x[0])) % 1.0, (x[0] + x[1]) % 1.0])
            v = y[0] - y[1]                                                       # inverse map for the second factor
            z = v - d / TWO_PI * np.sin(TWO_PI * v)
            for _ in range(7):
                z = z - (z + d / TWO_PI * np.sin(TWO_PI * z) - v) / (1 + d * np.cos(TWO_PI * z))
            bad = np.abs(z + d / TWO_PI * np.sin(TWO_PI * z) - v) > 1e-9
            if bad.any():
                lo, hi = v[bad] - 1, v[bad] + 1
                for _ in range(50):
                    mid = (lo + hi) / 2
                    up = mid + d / TWO_PI * np.sin(TWO_PI * mid) < v[bad]
                    lo, hi = np.where(up, mid, lo), np.where(up, hi, mid)
                z[bad] = (lo + hi) / 2
            y = np.array([z % 1.0, (y[1] - z) % 1.0])
            if k >= 0:
                S += np.log1p(d * np.cos(TWO_PI * y[0]))                          # - s_g(g^(-1) y)
                if k + 1 in out:
                    out[k + 1].append(S.copy())
    return {n: np.concatenate(v) for n, v in out.items()}


if __name__ == "__main__":
    op = Operator()
    print("P(0), P(-1), P(1), P(-2):", *(f"{op.pressure(s):.6f}" for s in (0.0, -1.0, 1.0, -2.0)))
    e_plus, e_minus = derivative(op.pressure, 0.0), derivative(op.pressure, -1.0)
    print(f"means of s_g: {e_plus:.4f} and {e_minus:.4f}; mean of s_F: {e_plus - e_minus:.4f}")
    mean, r = relative_variance(op)
    print("Sigma_1 =", round(mean[0], 6), "  Sigma_n times the relative variance:", np.round(r, 4))
    var = second(op.pressure, 0.0) + second(op.pressure, -1.0)
    print(f"asymptotic variance / mean^2 for the SRB measure of F: {var / (e_plus - e_minus) ** 2:.3f}")
