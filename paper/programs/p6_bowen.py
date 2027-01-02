#!/usr/bin/env python3
"""Part VI, Section 7: pressure function p(t) = P(t phi^u) of the horseshoe whose
expanding direction is the cookie-cutter with inverse branches
   g1(x) = x/3 + x^2/12,   g2(x) = (2+x)/3   on [0,1].
p(t) = log of the leading eigenvalue of (L_t h)(x) = g1'(x)^t h(g1 x) + g2'(x)^t h(g2 x).
Method: Chebyshev collocation (Lagrange interpolation at Chebyshev points of [0,1]),
checked by the Collatz-Wielandt bounds  min L_t h/h <= e^{p(t)} <= max L_t h/h."""
import numpy as np
from numpy.polynomial import chebyshev as C
from scipy.optimize import brentq

def branches(kind):
    if kind == 'cookie':
        g1  = lambda x: x/3 + x*x/12
        dg1 = lambda x: 1/3 + x/6
    else:  # linear middle-third Cantor set, for validation
        g1  = lambda x: x/3
        dg1 = lambda x: 1/3 + 0*x
    g2  = lambda x: (2+x)/3
    dg2 = lambda x: 1/3 + 0*x
    return (g1, dg1), (g2, dg2)

def cheb_nodes(N):
    k = np.arange(N)
    return 0.5 + 0.5*np.cos(np.pi*(2*k+1)/(2*N))     # Chebyshev points of the first kind in (0,1)

def interp_matrix(nodes, pts):
    """M[i,k] = l_k(pts[i]), l_k the Lagrange polynomials of the nodes (via Chebyshev Vandermonde)."""
    N = len(nodes)
    V  = C.chebvander(2*nodes-1, N-1)
    Vp = C.chebvander(2*pts-1,  N-1)
    return Vp @ np.linalg.inv(V)

def operator(t, N, kind='cookie'):
    x = cheb_nodes(N)
    M = np.zeros((N, N))
    for g, dg in branches(kind):
        M += (dg(x)**t)[:, None] * interp_matrix(x, g(x))
    return x, M

def leading(t, N, kind='cookie'):
    x, M = operator(t, N, kind)
    w, v = np.linalg.eig(M)
    i = np.argmax(w.real)
    h = v[:, i].real
    if h.sum() < 0: h = -h
    return w[i].real, x, h

def p(t, N=32, kind='cookie'):
    return np.log(leading(t, N, kind)[0])

def cw_bounds(t, N=32, kind='cookie', grid=4001):
    """Collatz-Wielandt bounds with the computed eigenfunction (polynomial through the nodal values)."""
    lam, x, h = leading(t, N, kind)
    coef = np.linalg.solve(C.chebvander(2*x-1, N-1), h)
    H = lambda y: C.chebval(2*y-1, coef)
    y = np.linspace(0, 1, grid)
    Lh = 0*y
    for g, dg in branches(kind):
        Lh += dg(y)**t * H(g(y))
    r = Lh / H(y)
    return np.log(r.min()), np.log(r.max()), H(y).min()

if __name__ == '__main__':
    np.set_printoptions(precision=12)
    print('validation (linear case): p(t) = log 2 - t log 3')
    for t in (0.0, 0.5, 1.0, 2.0):
        print('  t=%.1f  computed %.14f  exact %.14f' % (t, p(t, 24, 'linear'), np.log(2)-t*np.log(3)))
    print('convergence in N at t = 0.6, 1.0:')
    for N in (8, 12, 16, 24, 32, 48):
        print('  N=%2d  p(0.6)=%.15f  p(1)=%.15f' % (N, p(0.6, N), p(1.0, N)))
    tu = brentq(lambda t: p(t, 32), 0.5, 0.9, xtol=1e-15)
    print('t_u = %.14f' % tu, ' (N=48: %.14f)' % brentq(lambda t: p(t, 48), 0.5, 0.9, xtol=1e-15))
    print('Collatz-Wielandt bounds for p at t_u:', cw_bounds(tu))
    for dt in (1e-9, 1e-10):
        print('  p(t_u -+ %g) bounds:' % dt, cw_bounds(tu-dt)[:2], cw_bounds(tu+dt)[:2])
    print('elementary bounds: log2/log3 = %.6f, root of 2^-t+3^-t=1: %.6f' % (np.log(2)/np.log(3), brentq(lambda t: 2**-t+3**-t-1, 0.5, 1)))
    # Newton iterates for Bowen's equation starting from t = log2/log3
    def dp(t, e=1e-6): return (p(t+e)-p(t-e))/(2*e)
    def d2p(t, e=1e-4): return (p(t+e)-2*p(t)+p(t-e))/e**2
    t = np.log(2)/np.log(3)
    print('Newton iteration:')
    for k in range(6):
        print('  k=%d  t=%.14f  p(t)=% .3e' % (k, t, p(t)))
        t = t - p(t)/dp(t)
    print('p(0)=%.12f (log 2=%.12f)  p(1)=%.12f  exp p(1)=%.12f' % (p(0.0), np.log(2), p(1.0), np.exp(p(1.0))))
    chi = -dp(tu); print('measure of full dimension: chi=%.10f  h=%.10f  h/chi=%.10f  var=%.6f' % (chi, tu*chi, tu, d2p(tu)))
    chi0 = -dp(0.0); print('measure of maximal entropy: chi=%.10f  h=log2  d=%.10f' % (chi0, np.log(2)/chi0))
    chi1 = -dp(1.0); h1 = p(1.0)+chi1; print('equilibrium state of phi^u: chi=%.10f h=%.10f d=%.10f' % (chi1, h1, h1/chi1))
    print('Lyapunov spectrum: tau, a=-p\'(tau), h(a)=p+tau a, D(a)=h/a')
    for tau in (-40, -20, -10, -6, -4, -2, -1, 0, tu, 1, 2, 4, 6, 10, 20, 40):
        a = -dp(tau); hh = p(tau)+tau*a
        print('  tau=%7.3f  a=%.8f  h=%.8f  D=%.8f' % (tau, a, hh, hh/a))
    print('log 3 = %.10f, log 2 = %.10f, (log 6)/2 = %.10f' % (np.log(3), np.log(2), np.log(6)/2))
    # exponent of the periodic orbit of period 2: x = g1(g2(x))
    x = brentq(lambda x: (2+x)/3/3 + ((2+x)/3)**2/12 - x, 0, 1)
    y = (2+x)/3
    a2 = 0.5*(-np.log(1/3 + y/6) + np.log(3))
    print('period-2 orbit: x=%.10f y=%.10f exponent=%.10f' % (x, y, a2))
    for tau in (50, 100, 200, 400):
        print('  -p(tau)/tau at tau=%d: %.8f' % (tau, -p(tau, 48)/tau))

# ---------------------------------------------------------------------------
# second part: derivatives of p from the eigenvectors (no finite differences)
def p_dp(t, N=40, kind='cookie'):
    x = cheb_nodes(N)
    M = np.zeros((N, N)); dM = np.zeros((N, N))
    for g, dg in branches(kind):
        I = interp_matrix(x, g(x))
        M  += (dg(x)**t)[:, None] * I
        dM += (np.log(dg(x))*dg(x)**t)[:, None] * I
    w, vr = np.linalg.eig(M);  i = np.argmax(w.real);  r = vr[:, i].real
    wl, vl = np.linalg.eig(M.T); j = np.argmax(wl.real); l = vl[:, j].real
    lam = w[i].real
    return np.log(lam), (l @ dM @ r)/(l @ r)/lam

def table(N):
    rows = []
    tu = brentq(lambda t: p_dp(t, N)[0], 0.5, 0.9, xtol=1e-15)
    for tau in (-8, -4, -2, -1, 0, tu, 1, 2, 4, 8, 16):
        pt, d = p_dp(tau, N)
        a = -d; h = pt + tau*a
        rows.append((tau, pt, a, h, h/a))
    return rows

if __name__ == '__main__':
    print('\nTABLE (N=40 | N=56): tau, p(tau), a=-p\'(tau), h(a), D(a)=h/a')
    for r40, r56 in zip(table(40), table(56)):
        print('  tau=%8.5f p=% .8f a=%.8f h=%.8f D=%.8f | p=% .8f a=%.8f h=%.8f D=%.8f' % (r40 + r56[1:]))
    # variance of -phi^u w.r.t. the measure of full dimension = p''(t_u)
    tu = brentq(lambda t: p_dp(t, 40)[0], 0.5, 0.9, xtol=1e-15)
    e = 1e-5
    print('p\'\'(t_u) = %.8f' % ((p_dp(tu+e)[1]-p_dp(tu-e)[1])/(2*e)))
    print('p\'\'(0)  = %.8f,  p\'\'(1) = %.8f' % ((p_dp(e)[1]-p_dp(-e)[1])/(2*e), (p_dp(1+e)[1]-p_dp(1-e)[1])/(2*e)))

# ---------------------------------------------------------------------------
# third part: the bounds of Lemma 7.1 at the values quoted in Section 7
if __name__ == '__main__':
    print('\nBounds of Lemma 7.1 (min and max of log(L_t h_t/h_t) on a grid of 4001 points):')
    for t in (0.703790351, 0.703790353):
        lo, hi, hmin = cw_bounds(t, N=32)
        print('  t=%.9f   %.6e <= p(t) <= %.6e' % (t, lo, hi))
    for t in (-8, -4, 0.0, 1.0, 4, 8, 16):
        lo, hi, hmin = cw_bounds(t, N=48)
        print('  t=%5.1f   p(t) in [%.12f, %.12f], width %.1e' % (t, lo, hi, hi-lo))
