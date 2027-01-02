# Enclosure of the root t_u of Bowen's equation for the horseshoe of Part VI, Section 7.
# The bounds are rigorous for the truncation of Taylor's formula and for the discretization;
# the evaluations are made in long double arithmetic, and the rounding errors are covered by an
# allowance of 1e-15 added to the bounds, not enclosed by interval arithmetic.
# Lemma (Collatz bound): for every positive continuous h on [0,1],
#   min (L_t h)/h <= e^{p(t)} <= max (L_t h)/h,
#   (L_t h)(x) = (1/3 + x/6)^t h(x/3 + x^2/12) + 3^{-t} h((2+x)/3).
# h is a polynomial given by its Chebyshev coefficients on [0,1] (exact long double numbers).
# min/max of r = L_t h / h over [0,1] are bounded rigorously by Taylor's formula on subintervals:
#   |r(x) - r(c)| <= |r'(c)| w/2 + M2 w^2/8 on [c - w/2, c + w/2],  M2 >= sup |r''| on [0,1],
# where M2 is obtained from a priori bounds for h, h', h'' (Chebyshev coefficients) and min h.
import sys
import numpy as np
from numpy.polynomial import chebyshev as C
from mpmath import mp, mpf, matrix, eig, cos, pi, sin, log

mp.dps = 50
LD = np.longdouble
N = 48

def g1(x): return x/3 + x*x/12
def g2(x): return (2+x)/3

nodes = [(1 - cos(pi*(2*k+1)/(2*N)))/2 for k in range(N)]
bw = [(-1)**k * sin(pi*(2*k+1)/(2*N)) for k in range(N)]

def interp_row(p):
    for k in range(N):
        if abs(p - nodes[k]) < mpf(10)**(-45):
            row = [mpf(0)]*N; row[k] = mpf(1); return row
    terms = [bw[k]/(p - nodes[k]) for k in range(N)]
    s = sum(terms)
    return [tk/s for tk in terms]

E1 = [interp_row(g1(x)) for x in nodes]
E2 = [interp_row(g2(x)) for x in nodes]

def eigvec(t):
    t = mpf(t)
    A = matrix(N, N)
    for i, x in enumerate(nodes):
        a1 = (mpf(1)/3 + x/6)**t; a2 = mpf(3)**(-t)
        for k in range(N):
            A[i, k] = a1*E1[i][k] + a2*E2[i][k]
    ev, V = eig(A)
    j = max(range(N), key=lambda i: ev[i].real)
    v = [V[i, j].real for i in range(N)]
    if v[0] < 0: v = [-z for z in v]
    m = max(v); v = [z/m for z in v]
    return ev[j].real, v

def cheb_coeffs(vals):
    # values at nodes x_k = (1 - cos(pi(2k+1)/(2N)))/2, i.e. s_k = 2x_k - 1 = -cos(theta_k)
    # interpolant sum_j c_j T_j(s);  T_j(-cos th) = (-1)^j cos(j th)
    c = []
    for j in range(N):
        s = sum(vals[k]*cos(j*pi*(2*k+1)/(2*N)) for k in range(N))
        cj = (2 if j > 0 else 1) * s / N * (-1)**j
        c.append(cj)
    return c

def sup_bounds(c):
    # rigorous bounds for sup |h^(i)| on [0,1], i = 0,1,2, where h(x) = sum c_k T_k(2x-1)
    k = np.arange(len(c), dtype=LD)
    a = np.abs(c)
    b0 = a.sum()
    b1 = 2*(a*k**2).sum()
    b2 = 4*(a*k**2*(k**2-1)/3).sum()
    return b0, b1, b2

def certify(t_str, nsub=1_000_000, chunk=250_000):
    lam, v = eigvec(t_str)
    cm = cheb_coeffs(v)
    c = np.array([LD(str(z)) for z in cm], dtype=LD)   # exact coefficients defining h
    dc = C.chebder(c) * LD(2)        # d/dx with s = 2x - 1
    d2c = C.chebder(dc) * LD(2)
    t = LD(t_str)
    a2 = LD(3)**(-t)
    b0, b1, b2 = sup_bounds(c)
    # rigorous lower bound for min h on [0,1]: grid of 10^6+1 points, Lipschitz constant b1
    xs = np.linspace(LD(0), LD(1), 1_000_001, dtype=LD)
    hmin_grid = C.chebval(2*xs-1, c).min()
    m = hmin_grid - b1*LD(0.5e-6)
    assert m > 0, 'positivity of h not established'
    # bounds for the weight w1 = (1/3+x/6)^t and its derivatives, 0 < t < 1
    W0 = LD(0.5)**t if t >= 0 else LD(1/3)**t
    W1 = abs(t)/6 * LD(3)**(1-t)
    W2 = abs(t*(t-1))/36 * LD(3)**(2-t)
    H1_0, H1_1, H1_2 = b0, b1/2, b2/4 + b1/6
    H2_0, H2_1, H2_2 = b0, b1/3, b2/9
    F0 = W0*H1_0 + a2*H2_0
    F1 = W1*H1_0 + W0*H1_1 + a2*H2_1
    F2 = W2*H1_0 + 2*W1*H1_1 + W0*H1_2 + a2*H2_2
    M2 = F2/m + 2*F1*b1/m**2 + F0*b2/m**2 + 2*F0*b1**2/m**3
    w = LD(1)/nsub
    lo, hi = None, None
    for s0 in range(0, nsub, chunk):
        j = np.arange(s0, min(s0+chunk, nsub), dtype=LD)
        x = (j + LD(0.5))*w
        G1 = x/3 + x*x/12; G2 = (2+x)/3
        bb = LD(1)/3 + x/6
        w1 = bb**t; w1p = t/6*bb**(t-1)
        h = C.chebval(2*x-1, c); hp = C.chebval(2*x-1, dc)
        hg1 = C.chebval(2*G1-1, c); hpg1 = C.chebval(2*G1-1, dc)
        hg2 = C.chebval(2*G2-1, c); hpg2 = C.chebval(2*G2-1, dc)
        F = w1*hg1 + a2*hg2
        Fp = w1p*hg1 + w1*hpg1*bb + a2*hpg2/3
        r = F/h
        rp = (Fp*h - F*hp)/(h*h)
        lo_c = (r - np.abs(rp)*w/2).min(); hi_c = (r + np.abs(rp)*w/2).max()
        lo = lo_c if lo is None else min(lo, lo_c)
        hi = hi_c if hi is None else max(hi, hi_c)
    eps_round = LD(1e-15)   # allowance for rounding in long double evaluation (estimated, not enclosed)
    L = lo - M2*w*w/8 - eps_round
    U = hi + M2*w*w/8 + eps_round
    return dict(t=t_str, lam=lam, m=m, M2=M2, L=L, U=U, logL=np.log(L), logU=np.log(U))

if __name__ == '__main__':
    # without arguments: the two values of t in Section 7.3
    for ts in sys.argv[1:] or ['0.7037903522', '0.7037903523']:
        res = certify(ts)
        print(ts, 'collocation rho =', mp.nstr(res['lam'], 20))
        print('   min h >=', float(res['m']), '  M2 <=', float(res['M2']))
        print('   e^p in [%.18Lf, %.18Lf]' % (res['L'], res['U']))
        print('   p   in [%.3Le, %.3Le]' % (res['logL'], res['logU']))
        sys.stdout.flush()
