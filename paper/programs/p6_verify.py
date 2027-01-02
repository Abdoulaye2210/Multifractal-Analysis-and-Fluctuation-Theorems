"""Part VI, Section 7: the horseshoe with nonlinear expansion (Bowen's equation, Tables 2 and 3, Figures 1, 3, 5, 9, 11 and 12).

1. Collocation of the transfer operator L_t at N Chebyshev points in 40-digit arithmetic (mpmath),
   with the leading eigenvalue by power iteration and its derivative by the formula
   p'(t) = <u, L_t' v> / (lambda <u, v>) with the left and right eigenvectors: the agreement of
   N = 16, 24, 32, 48, the iteration of Newton of Table 2, the values chi^u, h_mu, d^u, P(phi^u),
   e^{P(phi^u)}, every entry of Table 3 (N = 48 and N = 64), and t_u to 30 digits.
2. A validated enclosure of p(t) in interval arithmetic (mpmath.iv), which encloses all rounding
   errors: for the polynomial h of degree N - 1 given by the collocation eigenvector and the
   computed eigenvalue lam, the residual e = L_t h - lam h is analytic in a Bernstein ellipse;
   its Chebyshev interpolant at 97 points (computed in interval arithmetic) and the bound
   4 M rho^{-n}/(rho - 1) of the interpolation error give sup |e| on [0,1]; with min h on [0,1],
   Lemma 7.1 gives lam - delta <= e^{p(t)} <= lam + delta, delta = sup|e| / min h.
   This proves the bounds of Section 7.3 for t = 0.7037903522 and 0.7037903523, the fourteen
   printed decimals of t_u, and a 25-digit enclosure of t_u.
3. Double precision checks (numpy): the bounds 0.6309 < t_u < 0.7879 from h = 1, the periodic
   orbits of period at most 12, whose smallest exponent is chi_-, and the 61 points of Figure 11(a).
   The points of Figure 11(b), Table 4 and Proposition 7.2 are checked by p6_sharp.py.
Run: python p6_verify.py   (writes p6_results.json and p6_results.md; under a minute)
"""
import os
import re
import sys

import numpy as np
from mpmath import mp, mpf, iv, log, exp, nstr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from checks import check, check_true, report, RESULTS, tex_source, tikz_coordinates, ivstr  # noqa: E402

mp.dps = 40
P = 'VI'


# ---------------------------------------------------------------- collocation in multiple precision
class Collocation:
    """Collocation matrix of L_t at the N Chebyshev points x_j = (1 + cos theta_j)/2 of [0,1]."""

    def __init__(self, N, linear=False):
        self.N = N
        self.th = [(2 * j + 1) * mp.pi / (2 * N) for j in range(N)]
        self.xs = [(1 + mp.cos(a)) / 2 for a in self.th]
        self.ws = [(-1) ** j * mp.sin(a) for j, a in enumerate(self.th)]
        g1 = (lambda x: x / 3) if linear else (lambda x: x / 3 + x * x / 12)
        self.R1 = [self.row(g1(x)) for x in self.xs]
        self.R2 = [self.row((2 + x) / 3) for x in self.xs]
        self.lw1 = [-log(3) if linear else log(mpf(1) / 3 + x / 6) for x in self.xs]   # log g_1'(x)

    def row(self, y):
        d = [y - x for x in self.xs]
        for k, dk in enumerate(d):
            if dk == 0:
                return [mpf(1) if i == k else mpf(0) for i in range(self.N)]
        terms = [w / dk for w, dk in zip(self.ws, d)]
        S = mp.fsum(terms)
        return [tm / S for tm in terms]

    def matrices(self, t):
        t = mpf(t)
        N, l3 = self.N, log(3)
        w1 = [exp(t * l) for l in self.lw1]
        w2 = exp(-t * l3)
        A = [[w1[i] * self.R1[i][k] + w2 * self.R2[i][k] for k in range(N)] for i in range(N)]
        dA = [[self.lw1[i] * w1[i] * self.R1[i][k] - l3 * w2 * self.R2[i][k] for k in range(N)] for i in range(N)]
        return A, dA


def power(A, maxit=600):
    n = len(A)
    v = [mpf(1)] * n
    lam_old, extra = mpf(0), 0
    tol = mpf(10) ** (-(mp.dps - 4))
    for _ in range(maxit):
        w = [mp.fdot(A[i], v) for i in range(n)]
        m = max(w, key=abs)
        v = [x / m for x in w]
        if abs(m - lam_old) < tol * abs(m):
            extra += 1
            if extra > 12:
                break
        lam_old = m
    return m, v


def pressure(coll, t, derivative=True):
    """p(t) = log of the leading eigenvalue, and p'(t), from the collocation matrix."""
    A, dA = coll.matrices(t)
    lam, v = power(A)
    if not derivative:
        return log(lam), None, lam, v
    AT = [list(r) for r in zip(*A)]
    _, u = power(AT)
    dAv = [mp.fdot(dA[i], v) for i in range(len(v))]
    dp = mp.fdot(u, dAv) / (lam * mp.fdot(u, v))
    return log(lam), dp, lam, v


C16, C24, C32, C48 = (Collocation(N) for N in (16, 24, 32, 48))
ok, worst = True, mpf(0)
for tt in ['0', '0.25', '0.5', '0.75', '1']:
    vals = [pressure(c, mpf(tt), derivative=False)[0] for c in (C16, C24, C32, C48)]
    worst = max(worst, max(vals) - min(vals))
check_true(P, 'Sec. 7.2', 'log rho_N(t) for N = 16, 24, 32, 48 agree to 14 decimals for t in {0, 1/4, 1/2, 3/4, 1}', worst < mpf('5e-15'),
           f'max spread {nstr(worst, 3)}')
lin = Collocation(16, linear=True)
check_true(P, 'Sec. 7.2', 'for the linear Cantor set the collocation gives log 2 - t log 3', all(abs(pressure(lin, mpf(tt), False)[0] - (log(2) - mpf(tt) * log(3))) < mpf(10) ** -30
           for tt in ['0', '0.5', '1']), '40 digits')

# Newton's method (Table 2)
t0 = log(2) / log(3)
check(P, 'Sec. 7.1 and Table 2', 't_0 = log2/log3', '0.6309...', t0)
tk = mpf(t0)
rows = []
for k in range(4):
    pk, dpk, _, _ = pressure(C48, tk)
    rows.append((tk, pk))
    tk = tk - pk / dpk
printed_t = ['0.630929753571', '0.703776223173', '0.703790352208', '0.703790352209']
printed_p = ['7.16\\cdot10^{-2}', '1.39\\cdot10^{-5}', '5.2\\cdot10^{-13}', None]
for k, ((tv, pv), ptv, ppv) in enumerate(zip(rows, printed_t, printed_p)):
    check(P, 'Table 2', f'k = {k}: t_k', ptv, tv)
    if ppv:
        check(P, 'Table 2', f'k = {k}: p(t_k)', ppv, pv)
    else:
        check_true(P, 'Table 2', 'k = 3: |p(t_3)| < 10^{-14}', abs(pv) < mpf('1e-14'), f'p(t_3) = {nstr(pv, 3)}')

# t_u to 30 digits (N = 64, Newton to convergence) and the values quoted in Section 7.3
C64 = Collocation(64)
tu = rows[-1][0]
for _ in range(3):
    pk, dpk, _, _ = pressure(C64, tu)
    tu = tu - pk / dpk
check(P, 'Sec. 7.3, (7.4)', 't_u', '0.70379035220889...', tu)
check(P, 'Sec. 7.3, (7.4)', 'dim_H Lambda = t_u + 1/2', '1.20379035220889...', tu + mpf(1) / 2)
vals = {}
for name, tau in [('t_u', tu), ('0', mpf(0)), ('1', mpf(1))]:
    p_, dp_, _, _ = pressure(C48, tau)
    a_ = -dp_
    h_ = p_ + tau * a_
    vals[name] = (p_, a_, h_, h_ / a_)
for name, (cp, ch, cd) in {'t_u': ('0.982972674195...', '0.691806684583...', '0.703790352208...'),
                            '0': ('0.986863405695...', '0.693147180559...', '0.702373982619...'),
                            '1': ('0.981474807843...', '0.690532582224...', '0.703566282808...')}.items():
    _, a_, h_, d_ = vals[name]
    check(P, 'Sec. 7.3, (7.5)', f'tau = {name}: chi^u', cp, a_)
    check(P, 'Sec. 7.3, (7.5)', f'tau = {name}: h_mu', ch, h_)
    check(P, 'Sec. 7.3, (7.5)', f'tau = {name}: d^u', cd, d_)
check_true(P, 'Sec. 7.3', 'd^u(mu_0) and d^u(mu_{phi^u}) are smaller than t_u by amounts of order 10^{-3} and 10^{-4}',
           mpf('1e-3') <= tu - vals['0'][3] < mpf('1e-2') and mpf('1e-4') <= tu - vals['1'][3] < mpf('1e-3'),
           f'differences {nstr(tu - vals["0"][3], 4)} and {nstr(tu - vals["1"][3], 4)}')
check(P, 'Sec. 7.3', 'P(phi^u) = p(1)', '-0.29094222561874...', vals['1'][0])
check(P, 'Sec. 7.3', 'e^{P(phi^u)}', '0.747558866521...', exp(vals['1'][0]))
check(P, 'Sec. 7.3', 'volume rate (0.7475...)^n', '0.7475...', exp(vals['1'][0]))
check(P, 'Sec. 7.3', 'a_* (exponent of the measure of full dimension)', '0.98297267', vals['t_u'][1])
check(P, 'Sec. 7.3', 'exponent of the measure of maximal entropy', '0.98686341', vals['0'][1])

# Table 3 with N = 48 and N = 64
table2 = {'-8': ('8.87871147', '1.06711494', '0.34179197', '0.32029537'), '-4': ('4.70096827', '1.02071209', '0.61811989', '0.60557712'),
          '-2': ('2.68018924', '1.00101954', '0.67815016', '0.67745947'), '-1': ('1.68313729', '0.99331048', '0.68982680', '0.69447249'),
          '0': ('0.69314718', '0.98686341', '0.69314718', '0.70237398'), 't_u': ('0.00000000', '0.98297267', '0.69180668', '0.70379035'),
          '1': ('-0.29094223', '0.98147481', '0.69053258', '0.70356628'), '2': ('-1.27008964', '0.97694883', '0.68380801', '0.69994251'),
          '4': ('-3.21651038', '0.96984436', '0.66286705', '0.68347776'), '8': ('-7.07556738', '0.96049370', '0.60838224', '0.63340576'),
          '16': ('-14.71479988', '0.95052115', '0.49353851', '0.51922938')}
spread = mpf(0)
a_tab = {}
for key, pr in table2.items():
    tau = tu if key == 't_u' else mpf(key)
    out = []
    for coll in (C48, C64):
        p_, dp_, _, _ = pressure(coll, tau)
        a_ = -dp_
        out.append((p_, a_, p_ + tau * a_, (p_ + tau * a_) / a_))
    spread = max(spread, max(abs(x - y) for x, y in zip(out[0], out[1])))
    a_tab[key] = out[1][1]
    for nm, prv, val in zip(['p(tau)', 'a', 'h(a)', 'D(a)'], pr, out[1]):
        if key == 't_u' and nm == 'p(tau)':
            check_true(P, 'Table 3', 'tau = t_u: p(tau) = 0.00000000', abs(val) < mpf('5e-9'), nstr(val, 3))
        else:
            check(P, 'Table 3', f'tau = {key}: {nm}', prv, val)
check_true(P, 'Table 3', 'N = 48 and N = 64 agree for every entry', spread < mpf('1e-20'), f'max difference {nstr(spread, 3)}')

# ---------------------------------------------------------------- validated enclosure of p(t)
iv.dps = 70


def clenshaw_iv(a, xi):
    b1 = b2 = iv.mpf(0)
    for ak in reversed(a[1:]):
        b1, b2 = ak + 2 * xi * b1 - b2, b1
    return a[0] + xi * b1 - b2


def validated_p(t_str, N=56, n=96, rho=4, n_sub=2000):
    with mp.workdps(55):
        coll = Collocation(N)
        _, _, lam, v = pressure(coll, mpf(t_str), derivative=False)
        # Chebyshev coefficients of the interpolant h of the eigenvector (variable xi = 2x - 1)
        a = []
        for k in range(N):
            s = mp.fsum(v[j] * mp.cos(k * coll.th[j]) for j in range(N))
            a.append(s / N if k == 0 else 2 * s / N)
    A = [iv.mpf(x) for x in a]                 # h is now this exact polynomial
    lam_i = iv.mpf(lam)
    t = iv.mpf(t_str)
    l3 = iv.log(3)
    w2 = iv.exp(-t * l3)
    # lower bound for h on [0,1]: values at the centres of n_sub intervals minus |h'| w / 2
    absA = [abs(x) for x in A]
    dmax = 2 * sum((k * k) * absA[k] for k in range(N))          # |dh/dx| <= 2 sum k^2 |a_k|
    w = iv.mpf(1) / n_sub
    hmin = None
    for m in range(n_sub):
        c = (m + iv.mpf('0.5')) * w
        hv = clenshaw_iv(A, 2 * c - 1)
        hmin = hv.a if hmin is None or hv.a < hmin else hmin
    hmin_i = iv.mpf(hmin) - dmax * w / 2
    assert hmin_i.a > 0, 'h is not positive'
    # residual at the n + 1 Chebyshev-Lobatto points
    e = []
    for j in range(n + 1):
        xi = iv.cos(iv.pi * j / n)
        x = (1 + xi) / 2
        y1 = x / 3 + x * x / 12
        y2 = (2 + x) / 3
        w1 = iv.exp(t * iv.log(iv.mpf(1) / 3 + x / 6))
        e.append(w1 * clenshaw_iv(A, 2 * y1 - 1) + w2 * clenshaw_iv(A, 2 * y2 - 1) - lam_i * clenshaw_iv(A, xi))
    S = iv.mpf(0)
    for k in range(n + 1):
        s = iv.mpf(0)
        for j in range(n + 1):
            term = e[j] * iv.cos(iv.pi * j * k / n)
            s += term / 2 if j in (0, n) else term
        ck = 2 * s / n
        S += abs(ck)
    # bound of |e| on the Bernstein ellipse E_rho (in xi), through bounds of |h| on ellipses
    r = iv.mpf(rho)
    a_r = (r + 1 / r) / 2
    zmax = (1 + a_r) / 2                                           # |z| on E_rho, z = (1 + xi)/2
    R1 = 2 * (zmax / 3 + zmax * zmax / 12) + 1                     # |2 g_1(z) - 1|
    R2 = (1 + 2 * zmax) / 3                                        # |2 g_2(z) - 1|
    r1 = R1 + iv.sqrt(R1 * R1 + 1)
    r2 = R2 + iv.sqrt(R2 * R2 + 1)

    def hbound(rr):
        return sum(absA[k] * (rr ** k + rr ** (-k)) / 2 for k in range(N))

    assert ((1 - a_r) / 2).a > -2, 'weight not analytic'        # Re z >= (1 - a_rho)/2 > -2 on E_rho
    Mr = (iv.mpf(1) / 3 + zmax / 6) ** t * hbound(r1) + w2 * hbound(r2) + lam_i * hbound(r)
    Rem = 4 * Mr * r ** (-n) / (r - 1)
    delta = (S + Rem) / hmin_i
    lo, hi = lam_i - delta, lam_i + delta
    return iv.log(iv.mpf([lo.a, hi.b])), {'sup_e': (S + Rem).b, 'hmin': hmin_i.a, 'M_rho': Mr.b, 'remainder': Rem.b, 'lam': lam,
                                         'length': (hi.b - lo.a)}


encl = {}
for ts in ['0.7037903522', '0.7037903523', '0.70379035220889', '0.70379035220890', '1']:
    encl[ts] = validated_p(ts)
p_lo, d_lo = encl['0.7037903522']
p_hi, d_hi = encl['0.7037903523']
check_true(P, 'Sec. 7.3', 'p(0.7037903522) lies in (8.66e-12, 8.82e-12) (validated)', p_lo.a > mpf('8.66e-12') and p_lo.b < mpf('8.82e-12'),
           f'interval {ivstr(p_lo, 8)}, sup|e| = {nstr(mpf(d_lo["sup_e"]), 2)}, min h = {nstr(mpf(d_lo["hmin"]), 4)}')
check_true(P, 'Sec. 7.3', 'p(0.7037903523) lies in (-8.97e-11, -8.94e-11) (validated)', p_hi.a > mpf('-8.97e-11') and p_hi.b < mpf('-8.94e-11'),
           f'interval {ivstr(p_hi, 8)}')
check_true(P, 'Sec. 7.3 and Introduction', '0.7037903522 < t_u < 0.7037903523 (validated, rounding errors enclosed)', p_lo.a > 0 and p_hi.b < 0, 'p is decreasing')
check(P, 'Sec. 7.3', 'p(0.7037903522), validated enclosure', '8.7435\\ldots\\cdot10^{-12}', p_lo)
check(P, 'Sec. 7.3', 'p(0.7037903523), validated enclosure', '-8.9553\\ldots\\cdot10^{-11}', p_hi)
pa, _ = encl['0.70379035220889']
pb, _ = encl['0.70379035220890']
check_true(P, 'Sec. 7.3, (7.4)', 'the fourteen printed decimals of t_u are correct: p(0.70379035220889) > 0 > p(0.70379035220890) (validated)', pa.a > 0 and pb.b < 0,
           f'{ivstr(pa, 6)} and {ivstr(pb, 6)}')
p1, _ = encl['1']
check_true(P, 'Sec. 7.3', 'P(phi^u) = -0.29094222561874... (validated)', p1.a >= mpf('-0.29094222561875') and p1.b < mpf('-0.29094222561874'), ivstr(p1, 20))
# 25-digit enclosure of t_u
with mp.workdps(40):
    ta = mp.floor(tu * mpf(10) ** 25) / mpf(10) ** 25
tas = mp.nstr(ta, 25)
tbs = mp.nstr(ta + mpf(10) ** -25, 25)
pa25, d25a = validated_p(tas)
pb25, d25b = validated_p(tbs)
check_true(P, 'Sec. 7.3 (strengthening)', f'validated 25-digit enclosure {tas} < t_u < {tbs}', pa25.a > 0 and pb25.b < 0, f'{ivstr(pa25, 4)} and {ivstr(pb25, 4)}')
longest = max([mpf(d['length']) for _, d in encl.values()] + [mpf(d25a['length']), mpf(d25b['length'])])
check_true(P, 'Sec. 7.2', 'every validated enclosure of e^{p(t)} has length less than 10^{-52}', longest < mpf(10) ** -52,
           f'longest of {len(encl) + 2} enclosures: {nstr(longest, 3)}')
SRC6 = open(tex_source(6), encoding='utf-8').read()
check_true(P, 'Sec. 7.3', 'the printed 25-digit enclosure is the validated one', f'{tas} < t_u < {tbs}' in SRC6,
           f'{tas} < t_u < {tbs}')

# ---------------------------------------------------------------- double precision checks
from scipy.optimize import brentq  # noqa: E402

troot = brentq(lambda s: 2.0 ** -s + 3.0 ** -s - 1, 0.5, 1.0)
check_true(P, 'Sec. 7.2', 'h = 1 gives 0.6309 < t_u < 0.7879 (root of 2^{-t} + 3^{-t} = 1 is 0.78788...)', 0.6309 < float(t0) and troot < 0.7879,
           f'log2/log3 = {float(t0):.6f}, root = {troot:.6f}')
# periodic orbits of period <= 12
best = (10.0, None)
for n in range(1, 13):
    words = np.array(np.meshgrid(*[[1, 2]] * n, indexing='ij')).reshape(n, -1).T
    x = np.full(len(words), 0.5)
    for _ in range(80):
        y = x.copy()
        for k in range(n - 1, -1, -1):
            y = np.where(words[:, k] == 1, y / 3 + y * y / 12, (2 + y) / 3)
        x = y
    # orbit x_0 = x, x_{k} = g_{w_k}(x_{k+1}); exponent (1/n) sum -log g_{w_k}'(x_{k+1})
    pts = [x]
    y = x.copy()
    orbit = [None] * (n + 1)
    orbit[n] = x
    for k in range(n - 1, -1, -1):
        orbit[k] = np.where(words[:, k] == 1, orbit[k + 1] / 3 + orbit[k + 1] ** 2 / 12, (2 + orbit[k + 1]) / 3)
    expo = np.zeros(len(words))
    for k in range(n):
        expo += np.where(words[:, k] == 1, -np.log(1 / 3 + orbit[k + 1] / 6), np.log(3))
    expo /= n
    i = int(np.argmin(expo))
    if expo[i] < best[0] - 1e-13:
        best = (expo[i], ''.join(str(c) for c in words[i]))
x1 = 46 - np.sqrt(2088)
x2 = (2 + x1) / 3
e2 = 0.5 * np.log(3) - 0.5 * np.log(1 / 3 + x2 / 6)
check(P, 'Sec. 7.3 and Prop. 7.2', 'exponent of the orbit of period 2, x_1 = 46 - sqrt(2088)', '0.93604139...', mpf(e2))
check_true(P, 'Sec. 7.3', 'x_1 = g_1(x_2) and x_2 = g_2(x_1) for x_1 = 46 - sqrt(2088)', abs(x1 - (x2 / 3 + x2 ** 2 / 12)) < 1e-14 and 0 < x1 < 5 / 12 < 2 / 3 < x2 < 1,
           f'x_1 = {x1:.6f}, x_2 = {x2:.6f}')
check_true(P, 'Prop. 7.2 (independent check)', 'the orbit of period 2 has the smallest exponent among the periodic orbits of period <= 12', abs(best[0] - e2) < 1e-12 and set(best[1]) == {'1', '2'},
           f'minimum {best[0]:.6f} at itinerary ({best[1]})^infinity')
check(P, 'Sec. 7.3', 'chi_+ = log 3', '1.0986...', log(3))

# Figure 11(a), from a double precision collocation with N = 40 (as in the caption)
Nn = 40
th = (2 * np.arange(Nn) + 1) * np.pi / (2 * Nn)
xs = (1 + np.cos(th)) / 2
wb = (-1) ** np.arange(Nn) * np.sin(th)


def lagrange_rows(ys):
    D = ys[:, None] - xs[None, :]
    T = wb[None, :] / D
    return T / T.sum(axis=1, keepdims=True)


R1n = lagrange_rows(xs / 3 + xs ** 2 / 12)
R2n = lagrange_rows((2 + xs) / 3)
lw1 = np.log(1 / 3 + xs / 6)


def p_np(tau):
    w1 = np.exp(tau * lw1)
    w2 = 3.0 ** -tau
    A = w1[:, None] * R1n + w2 * R2n
    dA = (lw1 * w1)[:, None] * R1n - np.log(3) * w2 * R2n
    ev, V = np.linalg.eig(A)
    i = np.argmax(ev.real)
    lam, v = ev[i].real, V[:, i].real
    evl, U = np.linalg.eig(A.T)
    u = U[:, np.argmax(evl.real)].real
    return np.log(lam), (u @ dA @ v) / (lam * (u @ v))


src = open(tex_source(6)).read()
fig = src[src.rindex('\\begin{figure}', 0, src.index('\\label{fig:spectrum}')):src.index('\\label{fig:spectrum}')]
pl = [tikz_coordinates(p_) for p_ in re.findall(r'coordinates \{([^}]*)\}', fig)]
pa_pts = [l_ for l_ in pl if len(l_) > 20][0]
da = max(abs(p_np(X)[0] - Y) for X, Y in pa_pts)
check_true(P, 'Figure 11(a)', f'p(tau) for -1 <= tau <= 2 ({len(pa_pts)} points)', da < 0.501e-4 and len(pa_pts) == 61, f'max deviation {da:.6f} (4 decimals printed)')
check(P, 'Figure 11', 'marks: the exponent a_* = -p\'(t_u)', '0.982973', mpf(-p_np(float(tu))[1]))
check(P, 'Figure 11', 'marks: t_u', '0.703790', mpf(float(tu)))
check(P, 'Figure 11', 'marks: chi_-', '0.936041', mpf(e2))
check(P, 'Figure 11', 'marks: log 3', '1.098612', log(3))
check(P, 'Figure 11', 'marks: log 2', '0.693147', log(2))
check_true(P, 'Figure 11', 'these numbers are the coordinates of the marks', '{(0,0.693147) (0.703790,0)}' in fig and '{(0.936041,0) (0.982973,0.703790) (1.098612,0)}' in fig, 'found in the drawing')

# ---------------------------------------------------------------- Figures 1, 5, 9 and 12
# Section 3.1: the bounds lambda^{min(j, n-j)} and the sums of their alpha-th powers
i_l = SRC6.index('\\label{fig:closing}')
fig1 = SRC6[SRC6.rfind('\\begin{figure}', 0, i_l):i_l]
lists1 = [tikz_coordinates(p_) for p_ in re.findall(r'coordinates \{([^}]*)\}', fig1)]
sums1 = [1.7 + x_ / 0.5 for x_, _ in [l_ for l_ in lists1 if len(l_) == 20][0]]                                   # 0.5 cm for one unit, the axis begins at 1.7
check_true(P, 'Figure 1(e)', 'the curve for n = 1, ..., 20 passes through the sums of lambda^{min(j, n-j)} over 0 <= j <= n for lambda = 1/2',
           len(sums1) == 20 and all(abs(b_ - sum(0.5 ** min(j_, n_ - j_) for j_ in range(n_ + 1))) < 2.1e-4 for n_, b_ in enumerate(sums1, 1)), f'{len(sums1)} values')
curve_b = [l_ for l_ in lists1 if len(l_) == 13 and l_[0][0] > 4][0]                                                # 2.6 cm for one unit
check_true(P, 'Figure 1(b)', 'the curve passes through the numbers lambda^{min(j, 12-j)}, j = 0, ..., 12, for lambda = 1/2',
           all(abs(y_ / 2.6 - 0.5 ** min(j_, 12 - j_)) < 1e-5 and abs(x_ - 4.725 - 0.34 * j_) < 1e-9 for j_, (x_, y_) in enumerate(curve_b)), '13 values')
# (c) f = f_C with C = (2 1; 1 1), f^12(p) = p, y = p + s(v^s + lam^12 v^u): f^j(y) - f^j(p) = s(lam^j v^s + lam^(12-j) v^u), z - y = s(1 - lam^12)(v^u - v^s)
lamC = (3 - mp.sqrt(5)) / 2
bound, dist_ = [l_ for l_ in lists1 if len(l_) == 13 and l_[0][0] == 0]
check_true(P, 'Figure 1(c)', 'the quotients d(f^j y, f^j p)/d(y, z) and the bounds 12 lambda^{min(j, 12-j)}/(1 - lambda), lambda = (3 - sqrt5)/2, j = 0, ..., 12',
           [x_ for x_, _ in bound] == [x_ for x_, _ in dist_] == list(range(13))
           and all(abs(y_ - mp.sqrt(lamC ** (2 * j_) + lamC ** (24 - 2 * j_)) / (mp.sqrt(2) * (1 - lamC ** 12))) < 1.1e-6 for j_, (_, y_) in enumerate(dist_))
           and all(abs(y_ - 12 / (1 - lamC) * lamC ** min(j_, 12 - j_)) < 1.1e-5 for j_, (_, y_) in enumerate(bound))
           and all(a_[1] < b_[1] for a_, b_ in zip(dist_, bound)), '13 + 13 values')
ok = True
for lam_ in (0.3, 0.5, 0.9):
    for al in (0.2, 0.5, 1.0):
        for n_ in range(1, 200):
            ok &= sum(lam_ ** (al * min(j_, n_ - j_)) for j_ in range(n_)) <= 2 / (1 - lam_ ** al) + 1e-12
check_true(P, 'App. A, proof of Main Theorem 3.1', 'sum_{j<n} lambda^{alpha min(j, n-j)} <= 2/(1 - lambda^alpha) for every n',
           ok and 'the sum of the $\\alpha$-th powers of the bounds' in SRC6, 'lambda in {0.3, 0.5, 0.9}, alpha in {0.2, 0.5, 1}, n < 200')

# Section 6.3: the sketch with P^+(s) = log cosh(2s+1) - log cosh 1 and its conjugate
Pp = lambda s_: log(mp.cosh(2 * s_ + 1)) - log(mp.cosh(1))
Ip = lambda a_: (1 + a_ / 2) / 2 * log(1 + a_ / 2) + (1 - a_ / 2) / 2 * log(1 - a_ / 2) - a_ / 2 + log(mp.cosh(1))
ok = abs(Pp(0)) < mpf(10) ** -40 and abs(Pp(-1)) < mpf(10) ** -40
ok &= all(abs(Pp(mpf(s_)) - Pp(-1 - mpf(s_))) < mpf(10) ** -35 for s_ in ('-2.3', '-0.7', '0.4', '1.2'))
for a_ in ('-1.9', '-1', '-0.3', '0.5', '1.5231883', '1.8'):
    a_ = mpf(a_)
    s_star = (mp.atanh(a_ / 2) - 1) / 2                     # P^+'(s) = 2 tanh(2s + 1) = a
    ok &= abs(s_star * a_ - Pp(s_star) - Ip(a_)) < mpf(10) ** -35
    ok &= all(s_ * a_ - Pp(s_) <= Ip(a_) + mpf(10) ** -35 for s_ in (s_star - 1, s_star - mpf('0.01'), s_star + mpf('0.01'), s_star + 1))
    ok &= abs(Ip(-a_) - Ip(a_) - a_) < mpf(10) ** -35
check_true(P, 'Figure 5', 'P^+(0) = P^+(-1) = 0, P^+(s) = P^+(-1-s), I^+ is the conjugate of P^+ (formula of the picture), and I^+(-a) = I^+(a) + a',
           ok, 'mpmath at six values of a')
e_mean = mp.diff(Pp, 0)
check(P, 'Figure 5', 'the mean e = P^+\'(0) = 2 tanh 1', '1.523...', e_mean)
check(P, 'Figure 5', 'the slope drawn at s = 0', '1.5231883', 2 * mp.tanh(1))
check_true(P, 'Figure 5', 'I^+(e) = 0 and I^+(-e) = e', abs(Ip(e_mean)) < mpf(10) ** -30 and abs(Ip(-e_mean) - e_mean) < mpf(10) ** -30, nstr(Ip(e_mean), 3))

# Section 7.1: the map T and the intervals of the first nine levels
g1f = lambda y_: y_ / 3 + y_ * y_ / 12
g2f = lambda y_: (2 + y_) / 3
I_lo, I_hi = mpf(-1) / 10, mpf(11) / 10
i_c = SRC6.index('\\label{fig:cookie_cutter}')
pic = SRC6[SRC6.rfind('\\begin{figure}', 0, i_c):i_c]
Tp = lambda x_: 6 / mp.sqrt(4 + 12 * x_)
check_true(P, 'Figure 9(a)', 'the first branch -2 + (4 + 12x)^{1/2} inverts g_1, and its slope at the ends of I_1 is 60/19 and 60/31',
           all(abs(-2 + mp.sqrt(4 + 12 * g1f(mpf(y_))) - mpf(y_)) < mpf(10) ** -40 for y_ in ('-0.1', '0.3', '1.1'))
           and abs(Tp(g1f(I_lo)) - mpf(60) / 19) < mpf(10) ** -40 and abs(Tp(g1f(I_hi)) - mpf(60) / 31) < mpf(10) ** -40,
           'three points, to 40 digits')


def level_table():
    """The table cantor_levels.csv of p6_figures.py: the word, the ends of g_w(I), and (1/n) log(|I|/|g_w(I)|)."""
    here_ = os.path.dirname(os.path.abspath(__file__))
    for d_ in (os.path.join(here_, '..', 'Figures', 'data', 'P6'), os.path.join(here_, '..', '..', 'fig', 'data', 'P6')):
        f_ = os.path.join(d_, 'cantor_levels.csv')
        if os.path.exists(f_):
            return [l_.strip().split(',') for l_ in list(open(f_, encoding='utf-8'))[1:]]
    return None


LEVELS = level_table()
if LEVELS is None:
    print('     the table cantor_levels.csv was not found; the intervals of Figure 9 are not compared')
else:
    worst, seen = mpf(0), set()
    for n_, w_, a_, b_, r_ in LEVELS:
        lo_, hi_ = I_lo, I_hi
        for c_ in reversed(w_):
            lo_, hi_ = (g1f(lo_), g1f(hi_)) if c_ == '1' else (g2f(lo_), g2f(hi_))
        worst = max(worst, abs(mpf(a_) - lo_), abs(mpf(b_) - hi_), abs(mpf(r_) - log((I_hi - I_lo) / (hi_ - lo_)) / len(w_)))
        seen.add(w_)
    check_true(P, 'Figure 9', 'the 1022 intervals g_w(I) of the levels 1 to 9 and the numbers (1/n) log(|I|/|g_w(I)|)',
               len(seen) == len(LEVELS) == 1022 and worst < mpf('1.1e-9'), f'largest difference {nstr(worst, 3)}')

# Figure 12: convergence of the collocation method (70 significant digits, reference N = 72)
i_f = SRC6.index('\\label{fig:collocation}')
fig2 = SRC6[SRC6.rfind('\\begin{figure}', 0, i_f):i_f]
lists = [re.findall(r'\(\s*(\d+)\s*,\s*([0-9.eE+-]+)\s*\)', m_) for m_ in re.findall(r'coordinates \{([^}]*)\}', fig2)]
lists = [l_ for l_ in lists if len(l_) > 2]                # without the line for the accuracy of double precision
tvals = ['-4', '0.7037903522088950222433196', '1']
with mp.workdps(75):
    cols = {N_: Collocation(N_) for N_ in sorted({int(x_) for l_ in lists for x_, _ in l_} | {16, 72})}
    ref = {tv: pressure(cols[72], mpf(tv), derivative=False)[0] for tv in tvals}
    diffs = {tv: {N_: abs(pressure(cols[N_], mpf(tv), derivative=False)[0] - ref[tv]) for N_ in cols if N_ != 72} for tv in tvals}
for tv, lst, name in zip(tvals, lists, ['t = -4', 't = t_u', 't = 1']):
    for x_, y_ in lst:
        check(P, 'Figure 12', f'{name}, N = {x_}: |log rho_N(t) - p(t)|', y_, diffs[tv][int(x_)])
for tv, pr, name in zip(tvals, ['1.9\\cdot10^{-14}', '3.4\\cdot10^{-21}', '3.2\\cdot10^{-25}'], ['t = -4', 't = t_u', 't = 1']):
    check(P, 'Sec. 7.3 (Figure 12)', f'{name}, N = 16: |log rho_16(t) - p(t)|', pr, diffs[tv][16])
check_true(P, 'Sec. 7.3 (Figure 12)', 'the differences are smaller for t = 1 than for t = -4 at every N of the figure',
           all(diffs['1'][N_] < diffs['-4'][N_] for N_ in diffs['1']) and [len(l_) for l_ in lists] == [12, 12, 12], str([len(l_) for l_ in lists]))
p1v, _ = encl['1']
check_true(P, 'Sec. 7.3 (Figure 12)', 'the reference value of p(1) (N = 72) lies in the validated enclosure of p(1), whose length is about 10^{-53}',
           p1v.a <= ref['1'] <= p1v.b and mpf('0.5e-53') < p1v.b - p1v.a < mpf('5e-53'), f'enclosure length {nstr(mpf(p1v.b - p1v.a), 3)}')


if __name__ == '__main__':
    here = os.getcwd()
    n_ok, n_all = report(os.path.join(here, 'p6_results.json'), os.path.join(here, 'p6_results.md'),
                         'Part VI: verification of the numerical values')
    print(f'Part VI: {n_all} checks, {n_ok} OK')
    for r_ in RESULTS:
        if r_['verdict'] != 'OK':
            print('  ', r_)
    print('validated diagnostics:', {k: {kk: nstr(mpf(vv), 4) for kk, vv in d.items()} for k, (_, d) in encl.items()})
