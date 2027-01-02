"""Part VI: the points of the curves of six figures.

 1. Section 5.3: the function T(q) and the dimension spectrum of a Bernoulli measure on the linear horseshoe.
 2. Section 6.4: the functions P^+, P^- and I^+, I^- for the diffeomorphism f_delta of Part IV, Section 5.4, delta = 0.8,
    and P^+ for the reversible diffeomorphism F = f_delta x f_delta^{-1} of Example 6.9.
 3. Section 6.5: the correction to the fluctuation relation for F and its Sinai-Ruelle-Bowen measure, n = 8, 16, 32.
 4. Section 6.7: the relative variance of S_n(epsilon) for F with respect to the volume, and the lower bound of Proposition 6.13.
 5. Section 7.3: distribution functions of three equilibrium states of the horseshoe.
 6. Section 7.4: the functions W_1, W_2 and V of the proof of Proposition 7.2.
Run: python p6_graphs.py    (numpy, scipy; about half a minute)
"""
import math
import os
import sys

import numpy as np
from numpy.polynomial import chebyshev as cheb
from scipy.sparse import csr_matrix
from scipy.special import jv

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from graphs import Figure, finish, ok, typed  # noqa: E402

TWO = 2 * math.pi

# ---------------------------------------------------------------- 1. dimension spectrum of a Bernoulli measure
WP, L3 = (0.7, 0.3), math.log(3)
Tq = lambda q: math.log(sum(w ** q for w in WP)) / L3
al = lambda q: -sum(w ** q * math.log(w) for w in WP) / sum(w ** q for w in WP) / L3        # -T'(q)
TU, DU = math.log(2) / L3, -sum(w * math.log(w) for w in WP) / L3
AM, AP = -math.log(0.7) / L3, -math.log(0.3) / L3
ok('T(0) = log 2/log 3, T(1) = 0 and -T\'(1) = d^u', abs(Tq(0) - TU) < 1e-15 and abs(Tq(1)) < 1e-15 and abs(al(1) - DU) < 1e-15, f'{TU:.4f}, d^u = {DU:.4f}, a_* = {al(0):.4f}, ends {AM:.4f}, {AP:.4f}')
qs = [math.tan(x) * 3 for x in np.linspace(-1.36, 1.36, 121)]
spec = [(AP, 0.0)] + [(al(q), Tq(q) + q * al(q)) for q in qs] + [(AM, 0.0)]
ok('the spectrum is at most min(alpha, t_u), with equality at d^u and at a_*', all(d <= min(a, TU) + 1e-12 for a, d in spec) and abs(Tq(1) + al(1) - DU) < 1e-15)
Figure(6, 'fig:dimension_spectrum').add('T', [(q, Tq(q)) for q in np.linspace(-1.2, 3.2, 45)], 3, 4).add('D', spec, 4, 4).done()

# ---------------------------------------------------------------- 2. a dissipative Anosov diffeomorphism
# f(x) = (2 x_1 + x_2 + (delta/2 pi) sin 2 pi x_1, x_1 + x_2), |det Df| = 1 + delta cos 2 pi x_1, eps = -log|det Df|.  In the basis
# e_l = exp(2 pi i l.x) the operator h -> e^{s eps} (h o f) maps e_l to the sum of J_j(delta l_1) c_m(s) e_{(2 l_1 + l_2 + j + m, l_1 + l_2)},
# where c_m(s) are the Fourier coefficients of (1 + delta cos)^{-s}; it is truncated to |l_1|, |l_2| <= R.
DEL = 0.8


class Operator:
    def __init__(self, R):
        self.R, self.w = R, 2 * R + 1
        l1, l2 = (x.ravel() for x in np.meshgrid(np.arange(-R, R + 1), np.arange(-R, R + 1), indexing='ij'))
        rows, cols, vals = [], [], []
        for j in range(-80, 81):
            k1, k2 = 2 * l1 + l2 + j, l1 + l2
            v = jv(j, DEL * l1)
            g = (np.abs(k1) <= R) & (np.abs(k2) <= R) & (np.abs(v) > 1e-17)
            rows.append((k1[g] + R) * self.w + k2[g] + R)
            cols.append(np.where(g)[0])
            vals.append(v[g])
        self.C = csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(self.w ** 2,) * 2)
        self.o = self.w ** 2 // 2                            # the place of e_0

    def factor(self, z):
        """Matrices of the multiplication by (1 + delta cos 2 pi x_1)^{-z}, z an array of real or complex numbers."""
        z = np.atleast_1d(z)
        th = TWO * np.arange(1024) / 1024
        c = np.fft.fft(np.exp(-z[:, None] * np.log(1 + DEL * np.cos(th))[None, :]), axis=1) / 1024
        d = (np.arange(self.w)[:, None] - np.arange(self.w)[None, :]) % 1024
        T = c[:, d]
        return T if np.iscomplexobj(z) else T.real

    def apply(self, T, v):
        """One step for a block v of shape (dimension, number of parameters)."""
        n = v.shape[1]
        u = (self.C @ v).T.reshape(n, self.w, self.w)
        return np.matmul(T, u).reshape(n, -1).T

    def start(self, n, like=float):
        v = np.zeros((self.w ** 2, n), dtype=like)
        v[self.o] = 1.0
        return v

    def pressure(self, s, steps=60):
        T, v = self.factor(np.asarray(s, float)), self.start(len(np.atleast_1d(s)))
        for _ in range(steps):
            u = self.apply(T, v)
            lam = u[self.o] / v[self.o]
            v = u / np.abs(u).max(axis=0)
        return np.log(lam)


K = Operator(36)
LO, HI, NN = -3.6, 2.2, 45
nodes = (LO + HI) / 2 + (HI - LO) / 2 * np.cos(math.pi * (np.arange(NN) + 0.5) / NN)
PN = K.pressure(nodes)
co = cheb.chebfit((2 * nodes - LO - HI) / (HI - LO), PN, NN - 1)
dco, ddco = cheb.chebder(co) * 2 / (HI - LO), cheb.chebder(co, 2) * 4 / (HI - LO) ** 2
var = lambda s: (2 * np.asarray(s, float) - LO - HI) / (HI - LO)
P = lambda s: cheb.chebval(var(s), co)
dP = lambda s: cheb.chebval(var(s), dco)
ddP = lambda s: cheb.chebval(var(s), ddco)
test = np.linspace(-3.5, 2.1, 15)
tr = np.abs(Operator(24).pressure(test) - P(test)).max()
ok('P^+(0) = P^+(-1) = 0', abs(P(0)) < 1e-9 and abs(P(-1)) < 1e-9 and tr < 1e-8, f'{P(0):.0e}, {P(-1):.0e}; truncation at 24 and 36: {tr:.0e}')
EP, EM = float(dP(0)), float(dP(-1))


def long_average(n=400000):
    """Averages of eps along an orbit of f and along an orbit of its inverse."""
    x, y, a = 0.1, 0.2, 0.0
    for k in range(n + 100):
        if k >= 100:
            a -= math.log(1 + DEL * math.cos(TWO * x))
        x, y = (2 * x + y + DEL / TWO * math.sin(TWO * x)) % 1.0, (x + y) % 1.0
    return a / n


ok('e(mu^+) = (P^+)\'(0) and e(mu^-) = (P^+)\'(-1); average along an orbit', abs(long_average() - EP) < 0.01, f'{EP:.4f}, {EM:.4f}; {long_average():.3f}')
s1 = np.linspace(-2.6, 2.1, 95)
s2 = np.linspace(-2.6, 2.1, 95)
PF = lambda s: P(s) + P(-1 - np.asarray(s, float))
s3 = np.linspace(-2.6, 1.6, 85)                           # symmetric with respect to -1/2
curve = lambda s: [(a, b) for a, b in zip(dP(s), s * dP(s) - P(s))]
ip = curve(np.linspace(-2.9, 1.9, 97))
im = [(a, b + a) for a, b in ip]
ok('P^+ is convex; averages and rates at the ends', bool(np.all(np.diff(dP(np.linspace(-3, 2, 201))) > 0)), f'({ip[0][0]:.3f}, {ip[0][1]:.3f}), ({ip[-1][0]:.3f}, {ip[-1][1]:.3f})')
fig = Figure(6, 'fig:forward_backward')
fig.add('Pplus', zip(s1, P(s1)), 3, 4).add('Pminus', zip(s2, P(s2 - 1)), 3, 4).add('PF', zip(s3, PF(s3)), 3, 4)
fig.add('Iplus', ip, 4, 4).add('Iminus', im, 4, 4).done()
ok('I^-(a) = I^+(a) + a computed from P^-', max(abs((s + 1) * dP(s) - P(s) - (s * dP(s) - P(s)) - dP(s)) for s in (-2, -0.3, 1.2)) < 1e-12)
EF, VF = EP - EM, float(ddP(0) + ddP(-1))
ok('mean and asymptotic variance of eps for F', abs(EF - 0.4014) < 5e-5, f'{EF:.4f}, {VF:.4f}; variance divided by the square of the mean {VF / EF ** 2:.4f}, 2/e = {2 / EF:.4f}, 2/(exp(e) - 1) = {2 / (math.exp(EF) - 1):.4f}')

# ---------------------------------------------------------------- 3. the correction to the fluctuation relation
# mu^+(e_l) is the left eigenvector of h -> h o f; mu^-(e_l) = coefficient of e_0 in K_{-1}^n (e_l), n large.
nu = np.zeros(K.w ** 2)
nu[K.o] = 1.0
Ct = K.C.T.tocsr()
for _ in range(80):
    nu = Ct @ nu
ok('mu^+ has total mass 1', abs(nu[K.o] - 1) < 1e-14)
Tm = K.factor(np.array([-1.0]))
hm = K.start(1)
for _ in range(80):
    hm = K.apply(Tm, hm)
ok('the integral of |det Df^n| for the Lebesgue measure is 1', abs(hm[K.o, 0] - 1) < 1e-9, f'{hm[K.o, 0] - 1:.0e}')


def generating(z, n):
    """E[exp(z S_n eps_F)] for the Sinai-Ruelle-Bowen measure mu^+ x mu^- of F."""
    z = np.atleast_1d(z)
    T1, T2 = K.factor(z), K.factor(-1 - z)
    v, u = K.start(len(z), z.dtype), np.repeat(hm, len(z), axis=1).astype(z.dtype)
    for _ in range(n):
        v, u = K.apply(T1, v), K.apply(T2, u)
    return (nu @ v) * u[K.o]


fig = Figure(6, 'fig:finite_fluctuation')
AMAX = 0.8
for n, dx, m in ((8, 0.2, 100), (16, 0.12, 70), (32, 0.06, 70)):
    xi = dx * (np.arange(m) + 0.5)                           # midpoint rule
    M = generating(-0.5 + 1j * xi, n)
    tilted = lambda t: float((np.exp(-1j * xi * t) * M).real.sum() * dx / math.pi)       # density of S_n eps_F at t, multiplied by exp(-t/2)
    R = [(a, math.log(tilted(a * n) / tilted(-a * n))) for a in np.linspace(0, AMAX, 97)]
    fig.add(f'n{n}', R, 4, 4)
    pos = min(tilted(a * n) for a in np.linspace(-AMAX, AMAX, 49)) / tilted(0)
    ok(f'n = {n}: the density is positive, the integrand is small at the end of the interval', pos > 1e-6 and abs(M[-5:]).max() / abs(M[0]) < 0.01 * pos,
       f'smallest quotient {pos:.0e}, integrand {abs(M[-5:]).max() / abs(M[0]):.0e}; corrections {R[16][1]:.4f}, {R[48][1]:.4f}, {R[96][1]:.4f}')
sr = np.linspace(-0.5, 0.8, 53)
M = np.log(generating(np.concatenate([sr, -1 - sr]), 40))
limit = [(float(dP(s) - dP(-1 - s)), float(M[k] - M[k + len(sr)])) for k, s in enumerate(sr)]
lo, hi = 0.0, 0.8                                         # the parameter s for which the slope is 0.8, the end of the curves
for _ in range(50):
    m = (lo + hi) / 2
    lo, hi = (m, hi) if float(dP(m) - dP(-1 - m)) < AMAX else (lo, m)
Me = np.log(generating(np.array([lo, -1 - lo]), 40))
limit = [(a, r) for a, r in limit if a < AMAX] + [(AMAX, float(Me[0] - Me[1]))]
fig.add('limit', limit, 4, 4).done()
ok('the limit vanishes at a = 0', abs(limit[0][0]) < 1e-9 and abs(limit[0][1]) < 1e-9, f'largest value {max(abs(r) for a, r in limit):.4f}, a up to {limit[-1][0]:.3f}')

# ---------------------------------------------------------------- 4. the uncertainty relation for the volume
h = 1e-2
z = np.array([k * h for k in (-3, -2, -1, 0, 1, 2, 3)] + [-1 + k * h for k in (-3, -2, -1, 0, 1, 2, 3)])
T, v = K.factor(z), K.start(len(z))
d1, d2 = np.array([-1, 9, -45, 0, 45, -9, 1]) / (60 * h), np.array([2, -27, 270, -490, 270, -27, 2]) / (180 * h * h)
pts = []
for n in range(1, 17):
    v = K.apply(T, v)
    L0, L1 = np.log(v[K.o, :7]), np.log(v[K.o, 7:])          # log of the integral of exp(s S_n eps) for the Lebesgue measure, s near 0 and -1
    pts.append((float(d1 @ L0 - d1 @ L1), float(d2 @ L0 + d2 @ L1)))
ok('Sigma_1 = 1 - (1 - delta^2)^(1/2)', abs(pts[0][0] - 1 + math.sqrt(1 - DEL ** 2)) < 1e-9, f'{pts[0][0]:.4f}')
rel = [(S, V / S ** 2) for S, V in pts]
ok('the lower bound 2/(exp(Sigma_n) - 1)', all(r >= 2 / (math.exp(S) - 1) for S, r in rel), f'n = 1: {rel[0][1]:.3f} and {2 / (math.exp(rel[0][0]) - 1):.3f}; n = 16: Sigma = {rel[-1][0]:.3f}, {rel[-1][1]:.4f} and {2 / (math.exp(rel[-1][0]) - 1):.1e}')
ok('product of Sigma_n and the relative variance', True, ', '.join(f'{S * r:.3f}' for S, r in rel))
Figure(6, 'fig:uncertainty').add('Sigma_n times the relative variance', [(S, S * r) for S, r in rel], 4, 4).done()

# ---------------------------------------------------------------- 5. equilibrium states of the horseshoe
g1, g2 = (lambda x: x / 3 + x * x / 12), (lambda x: (2 + x) / 3)
dg1, dg2 = (lambda x: 1 / 3 + x / 6), (lambda x: 1 / 3 + 0 * x)
NC = 24
xc = 0.5 + 0.5 * np.cos(math.pi * (2 * np.arange(NC) + 1) / (2 * NC))
VI = np.linalg.inv(cheb.chebvander(2 * xc - 1, NC - 1))


def eigen(t):
    """Largest eigenvalue of the collocation matrix of L_t, with the values of the eigenfunction and the weights of the eigenmeasure."""
    A = sum((dg(xc) ** t)[:, None] * (cheb.chebvander(2 * g(xc) - 1, NC - 1) @ VI) for g, dg in ((g1, dg1), (g2, dg2)))
    w, V = np.linalg.eig(A)
    k = int(np.argmax(w.real))
    hh = V[:, k].real
    wl, U = np.linalg.eig(A.T)
    om = U[:, int(np.argmax(wl.real))].real
    return w[k].real, hh / (om @ hh), om


def cylinders(t, n):
    """End points of the intervals g_w([0,1]), in their order, and the measures of the cylinders for the equilibrium state of t phi^u."""
    lam, hh, om = eigen(t)
    c = VI @ hh
    Y = [(xc, np.ones(NC), 0.0, 1.0)]
    for _ in range(n):                                       # g_w = g_{w_0} o ... o g_{w_{n-1}}
        Y = [(g(x), d * dg(x), g(a), g(b)) for g, dg in ((g1, dg1), (g2, dg2)) for x, d, a, b in Y]
    return [(a, b, float(om @ (d ** t * cheb.chebval(2 * x - 1, c))) / lam ** n) for x, d, a, b in Y]


tu = 0.7037903522088950
ok('p(t_u) = 0', abs(math.log(eigen(tu)[0])) < 1e-13)
LV = 7
C0, CU, C1 = cylinders(0.0, LV), cylinders(tu, LV), cylinders(1.0, LV)
ok('the measures have total mass 1, and mu_0 gives the mass 2^(-n) to each cylinder', all(abs(sum(c[2] for c in C) - 1) < 1e-12 for C in (C0, CU, C1)) and max(abs(c[2] - 2 ** -LV) for c in C0) < 1e-13)
ok('the intervals are in their order', all(p[1] < q[0] for p, q in zip(C0, C0[1:])))
stair, dif_u, dif_1, F0, FU, F1 = [], [], [], 0.0, 0.0, 0.0
for c, u, e in zip(C0, CU, C1):
    stair.append((c[0], F0))
    dif_u.append((c[0], FU - F0))
    dif_1.append((c[0], F1 - F0))
    F0, FU, F1 = F0 + c[2], FU + u[2], F1 + e[2]
    stair.append((c[1], F0))
    dif_u.append((c[1], FU - F0))
    dif_1.append((c[1], F1 - F0))
Figure(6, 'fig:horseshoe_measures').add('stair', stair, 4, 5).add('full', dif_u, 4, 5).add('srb', dif_1, 4, 5).done()
fine = [np.cumsum([c[2] for c in cylinders(t, 11)]) for t in (0.0, tu, 1.0)]
ok('largest differences of the distribution functions, level 7 and level 11: at most 0.018 and 0.024', abs(fine[1] - fine[0]).max() < 0.018 and abs(fine[2] - fine[0]).max() < 0.024,
   f'{max(abs(d) for x, d in dif_u):.5f}, {max(abs(d) for x, d in dif_1):.5f}; {abs(fine[1] - fine[0]).max():.5f}, {abs(fine[2] - fine[0]).max():.5f}')

# ---------------------------------------------------------------- 6. the sub-action
x1 = 46 - math.sqrt(2088)
x2 = (2 + x1) / 3
c1, c2 = (lambda y: -math.log(1 / 3 + y / 6)), math.log(3)
beta = (c1(x2) + c2) / 2


def W1(y):
    s = 0.0
    for _ in range(40):
        s += c1(y) - c1(x2)
        y = g2(g1(y))
    return s


W2 = lambda y: c2 - beta + W1(g2(y))
ok('beta = 0.93604139..., (W_1 - W_2)(5/12) = 0.010862..., (W_1 - W_2)(2/3) = -0.067895...', abs(beta - 0.936041396363898) < 1e-14 and abs(W1(5 / 12) - W2(5 / 12) - 0.010862) < 1e-6 and abs(W1(2 / 3) - W2(2 / 3) + 0.067895) < 1e-6)
ok('the relation (7.7)', max(abs(W1(y) - c1(y) + beta - W2(g1(y))) for y in np.linspace(0, 1, 21)) < 1e-14)
Vm = lambda y: min(W1(y), W2(y))
grid = np.linspace(0, 1, 41)
fig = Figure(6, 'fig:subaction')
fig.add('W1', [(y, W1(y)) for y in grid], 4, 4).add('W2', [(y, W2(y)) for y in grid], 4, 4)
fig.add('Vleft', [(y, Vm(y)) for y in np.linspace(0, 5 / 12, 18)], 4, 4).add('Vright', [(y, Vm(y)) for y in np.linspace(2 / 3, 1, 15)], 4, 4)
gap = {}
for j, (gj, cj) in enumerate(((g1, c1), (g2, lambda y: c2)), 1):
    for k, (lo, hi) in enumerate(((0, 5 / 12), (2 / 3, 1)), 1):
        ys = np.linspace(lo, hi, 13)
        fig.add(f'log{j}{k}', [(gj(y), cj(y)) for y in ys], 4, 4)
        fig.add(f'low{j}{k}', [(gj(y), beta + Vm(y) - Vm(gj(y))) for y in ys], 4, 4)
        gap[j, k] = [cj(y) - beta - Vm(y) + Vm(gj(y)) for y in np.linspace(lo, hi, 201)]
fig.done()
ok('equality on the intervals where the branch changes, strict inequality on the others', max(map(abs, gap[1, 2] + gap[2, 1])) < 1e-14 and min(gap[1, 1]) > 0.0108 and min(gap[2, 2]) > 0.0678, f'smallest differences {min(gap[1, 1]):.4f}, {min(gap[2, 2]):.4f}')
typed(6, [('1.112065', 2 * DU), ('-1.056462', -1.9 * DU), ('0.556033', DU), ('0.63093', TU), ('0.71028', al(0)), ('0.416667', 5 / 12), ('0.666667', 2 / 3)])
finish()
