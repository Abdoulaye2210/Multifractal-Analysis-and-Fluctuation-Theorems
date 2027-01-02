"""Part VI, Sections 7.2 and 7.3: validated enclosures of the pressure p(t) of the nonlinear horseshoe and of the
root t_u of Bowen's equation p(t) = 0, with every rounding error enclosed by interval arithmetic.

The horseshoe of Section 7 has the inverse branches g_1(x) = x/3 + x^2/12 and g_2(x) = (2 + x)/3 on [0, 1],
and the transfer operator (L_t h)(x) = g_1'(x)^t h(g_1(x)) + g_2'(x)^t h(g_2(x)) with g_1'(x) = 1/3 + x/6 and
g_2' = 1/3; p(t) is the logarithm of its leading eigenvalue. For each value of t:

1. the collocation matrix of L_t at N = 56 Chebyshev points is formed with 55 significant digits, and the
   power iteration gives an approximate eigenvalue lam and eigenvector; h is the polynomial of degree 55
   which interpolates the eigenvector, written in the Chebyshev basis (this h is then an exact polynomial
   with the computed coefficients, so that no error of the collocation enters below);
2. in interval arithmetic (mpmath.iv, 70 digits, outward rounding) the residual e = L_t h - lam h is
   enclosed at the 97 Chebyshev-Lobatto points (1 + cos(j pi/96))/2, j = 0, ..., 96; the sum of the moduli
   of the coefficients of its interpolation polynomial, plus the bound 4 M rho^(-96)/(rho - 1) for the
   interpolation error (Trefethen, Approximation Theory and Approximation Practice, Theorem 8.2), where M
   bounds |e| on the Bernstein ellipse with parameter rho = 4, bounds |e| on [0, 1]; the residual is
   holomorphic on that ellipse because the weight (1/3 + x/6)^t is holomorphic for Re x > -2;
3. a lower bound of h on [0, 1] is obtained from its values at the centres of 2000 subintervals and the
   bound 2 sum k^2 |a_k| for its derivative;
4. Lemma 7.1 of Part VI gives lam - delta <= exp(p(t)) <= lam + delta with delta = sup|e| / min h.

Since p is decreasing, p(a) > 0 > p(b) proves a < t_u < b. The default values of t reproduce the
statements of Section 7.3: 0.7037903522 < t_u < 0.7037903523, the fourteen printed decimals of t_u, and
the 25-digit enclosure 0.7037903522088950222433196 < t_u < 0.7037903522088950222433197.

Usage:  python p6_validated_bowen.py            (the values of t of Section 7.3; about 15 seconds)
        python p6_validated_bowen.py t1 t2 ...  (any values of t, given as decimal strings)
Requires mpmath.
"""
import sys

from mpmath import mp, mpf, iv, log, exp, nstr

mp.dps = 40
iv.dps = 70


class Collocation:
    """Collocation matrix of L_t at the N Chebyshev points x_j = (1 + cos theta_j)/2 of [0, 1]."""

    def __init__(self, N):
        self.N = N
        self.th = [(2 * j + 1) * mp.pi / (2 * N) for j in range(N)]
        self.xs = [(1 + mp.cos(a)) / 2 for a in self.th]
        self.ws = [(-1) ** j * mp.sin(a) for j, a in enumerate(self.th)]
        self.R1 = [self.row(x / 3 + x * x / 12) for x in self.xs]
        self.R2 = [self.row((2 + x) / 3) for x in self.xs]
        self.lw1 = [log(mpf(1) / 3 + x / 6) for x in self.xs]        # log g_1'(x)

    def row(self, y):
        """Barycentric weights of the value at y of the interpolant at the points xs."""
        d = [y - x for x in self.xs]
        for k, dk in enumerate(d):
            if dk == 0:
                return [mpf(1) if i == k else mpf(0) for i in range(self.N)]
        terms = [w / dk for w, dk in zip(self.ws, d)]
        S = mp.fsum(terms)
        return [tm / S for tm in terms]

    def matrix(self, t):
        t = mpf(t)
        w1 = [exp(t * l) for l in self.lw1]
        w2 = exp(-t * log(3))
        return [[w1[i] * self.R1[i][k] + w2 * self.R2[i][k] for k in range(self.N)] for i in range(self.N)]


def power(A, maxit=600):
    """Leading eigenvalue and eigenvector of a positive matrix by the power iteration."""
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


def clenshaw_iv(a, xi):
    """Value of sum a_k T_k(xi) in interval arithmetic."""
    b1 = b2 = iv.mpf(0)
    for ak in reversed(a[1:]):
        b1, b2 = ak + 2 * xi * b1 - b2, b1
    return a[0] + xi * b1 - b2


def validated_p(t_str, N=56, n=96, rho=4, n_sub=2000):
    """Interval which contains p(t), and the quantities of the bound."""
    with mp.workdps(55):
        coll = Collocation(N)
        lam, v = power(coll.matrix(mpf(t_str)))
        a = []
        for k in range(N):
            s = mp.fsum(v[j] * mp.cos(k * coll.th[j]) for j in range(N))
            a.append(s / N if k == 0 else 2 * s / N)
    A = [iv.mpf(x) for x in a]                 # h is now this exact polynomial in xi = 2x - 1
    lam_i = iv.mpf(lam)
    t = iv.mpf(t_str)
    w2 = iv.exp(-t * iv.log(3))
    # lower bound for h on [0, 1]
    absA = [abs(x) for x in A]
    dmax = 2 * sum((k * k) * absA[k] for k in range(N))           # |dh/dx| <= 2 sum k^2 |a_k|
    w = iv.mpf(1) / n_sub
    hmin = None
    for m in range(n_sub):
        c = (m + iv.mpf('0.5')) * w
        hv = clenshaw_iv(A, 2 * c - 1)
        hmin = hv.a if hmin is None or hv.a < hmin else hmin
    hmin_i = iv.mpf(hmin) - dmax * w / 2
    if not hmin_i.a > 0:
        raise ArithmeticError('the lower bound of h is not positive')
    # residual e = L_t h - lam h at the n + 1 Chebyshev-Lobatto points
    e = []
    for j in range(n + 1):
        xi = iv.cos(iv.pi * j / n)
        x = (1 + xi) / 2
        y1 = x / 3 + x * x / 12
        y2 = (2 + x) / 3
        w1 = iv.exp(t * iv.log(iv.mpf(1) / 3 + x / 6))
        e.append(w1 * clenshaw_iv(A, 2 * y1 - 1) + w2 * clenshaw_iv(A, 2 * y2 - 1) - lam_i * clenshaw_iv(A, xi))
    # coefficients of the interpolation polynomial of e, and the sum of their moduli
    S = iv.mpf(0)
    for k in range(n + 1):
        s = iv.mpf(0)
        for j in range(n + 1):
            term = e[j] * iv.cos(iv.pi * j * k / n)
            s += term / 2 if j in (0, n) else term
        S += abs(2 * s / n)
    # bound of |e| on the Bernstein ellipse E_rho (variable xi), through bounds of |h| on larger ellipses
    r = iv.mpf(rho)
    a_r = (r + 1 / r) / 2                                          # semi-major axis of E_rho
    if not ((1 - a_r) / 2).a > -2:
        raise ArithmeticError('the weight is not holomorphic on the ellipse')
    zmax = (1 + a_r) / 2                                           # max |x| on the image of E_rho, x = (1 + xi)/2
    R1 = 2 * (zmax / 3 + zmax * zmax / 12) + 1                     # bound of |2 g_1(x) - 1|
    R2 = (1 + 2 * zmax) / 3                                        # bound of |2 g_2(x) - 1|
    r1 = R1 + iv.sqrt(R1 * R1 + 1)                                 # ellipse which contains the disc of radius R1
    r2 = R2 + iv.sqrt(R2 * R2 + 1)

    def hbound(rr):                                                # |T_k| <= (rr^k + rr^-k)/2 on E_rr
        return sum(absA[k] * (rr ** k + rr ** (-k)) / 2 for k in range(N))

    # |1/3 + x/6| lies between 1/3 + (1 - a_r)/12 and 1/3 + zmax/6 on the image of E_rho
    wsup = (iv.mpf(1) / 3 + zmax / 6) ** t if t.a >= 0 else (iv.mpf(1) / 3 + (1 - a_r) / 12) ** t
    Mr = wsup * hbound(r1) + w2 * hbound(r2) + lam_i * hbound(r)
    Rem = 4 * Mr * r ** (-n) / (r - 1)
    delta = (S + Rem) / hmin_i
    lo, hi = lam_i - delta, lam_i + delta
    if not lo.a > 0:
        raise ArithmeticError('the enclosure of the eigenvalue contains 0')
    return iv.log(iv.mpf([lo.a, hi.b])), {'sup|e|': (S + Rem).b, 'min h': hmin_i.a, 'M_rho': Mr.b,
                                         'interpolation remainder': Rem.b, 'length': hi.b - lo.a}


def show(t_str):
    pt, d = validated_p(t_str)
    sign = '> 0' if pt.a > 0 else ('< 0' if pt.b < 0 else 'sign not decided')
    print(f't = {t_str}')
    print(f'   p(t) in [{nstr(mpf(pt.a), 12)}, {nstr(mpf(pt.b), 12)}]   ({sign})')
    print(f'   sup|e| <= {nstr(mpf(d["sup|e|"]), 3)}, min h >= {nstr(mpf(d["min h"]), 6)}, '
          f'length of the enclosure of exp(p(t)) {nstr(mpf(d["length"]), 3)}')
    return pt


def main(argv):
    if argv:
        for ts in argv:
            show(ts)
        return
    pairs = [('0.7037903522', '0.7037903523'), ('0.70379035220889', '0.70379035220890'),
             ('0.7037903522088950222433196', '0.7037903522088950222433197')]
    for a, b in pairs:
        pa, pb = show(a), show(b)
        if pa.a > 0 and pb.b < 0:
            print(f'=> proved: {a} < t_u < {b}\n')
        else:
            print(f'=> the enclosure {a} < t_u < {b} is not proved\n')
    show('1')


if __name__ == '__main__':
    main(sys.argv[1:])
