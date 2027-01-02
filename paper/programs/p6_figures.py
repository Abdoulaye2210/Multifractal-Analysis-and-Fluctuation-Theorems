"""Part VI: the picture files of Figures 1, 3, 9 and 10.

python p6_figures.py [names]    writes them to ../Part6/figures and coordinate lists to data  (numpy, Pillow, cairocffi)"""
import itertools
import math
import os
import sys

import numpy as np
from numpy.polynomial import chebyshev as cheb

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figtools as ft  # noqa: E402
from figtools import grey  # noqa: E402

F = ft.Part(6)
# the horseshoe of Section 7: inverse branches of T, contractions of the second coordinate
G = {1: lambda x: x / 3 + x * x / 12, 2: lambda x: (2 + x) / 3}
DG = {1: lambda x: 1 / 3 + x / 6, 2: lambda x: 1 / 3 + 0 * x}
B = {1: lambda y: y / 4, 2: lambda y: (y + 3) / 4}


def interval(w, lo=0., hi=1., maps=G):
    """the interval g_{w_0} o ... o g_{w_{n-1}}([lo,hi])"""
    for j in reversed(w):
        lo, hi = maps[j](lo), maps[j](hi)
    return lo, hi


words = lambda n: itertools.product((1, 2), repeat=n)


# ---------------------------------------------------------------- Figure 1
def tone(t, n):
    """shade of the band between the two orbits: dark in the first half, light in the second half, pale in the middle"""
    return grey((38 if t < n / 2 else 18) * (.40 + .60 * .5 ** min(t, n - t)))


def closing_orbits():
    """(a): angle = time j, clockwise from the top; distance from the circle: 0.52 (lambda^j - lambda^(n-j)), lambda = 1/2, n = 12"""
    n, r0, a = 12, 1.72, .52
    P = lambda t, r: (r * math.sin(2 * math.pi * t / n), r * math.cos(2 * math.pi * t / n))
    ry = lambda t: r0 + a * (.5 ** t - .5 ** (n - t))
    v = ft.Vector(F.out, 'closing_orbits.pdf', 4.9, 4.9, -2.45, 2.45, -2.45, 2.45)
    T = np.linspace(0, n, 361)
    for i in range(0, 360, 2):
        s = T[i:min(i + 4, 361)]
        v.poly([P(t, r0) for t in s] + [P(t, ry(t)) for t in s[::-1]], tone(T[i + 1], n))
    v.poly([P(t, ry(t)) for t in T], None, grey(100), 2.0, 1, close=False)
    v.poly([P(t, r0) for t in T], None, grey(60), 1.7, 1, close=False, dash=[4.6, 2.6])
    v.close()


def closing_torus():
    """(d): the orbits of a point p of period 8 and of y for the matrix (2 1; 1 1), on the square [0.17,1.17] x [-0.42,0.58]"""
    lam, n, k = (3 - math.sqrt(5)) / 2, 8, 5.6
    C = np.array([[2., 1.], [1., 1.]])
    w, V = np.linalg.eigh(C)
    ES, EU = V[:, 0], V[:, 1]
    ES, EU = ES * np.sign(ES[0]), EU * np.sign(EU[0])
    p = np.linalg.solve(np.linalg.matrix_power(C.astype(np.int64), n) - np.eye(2), np.array([1313., 700.])) % 1.
    orb = [p]
    for _ in range(n):
        orb.append((C @ orb[-1]) % 1.)
    orb, a, o = np.array(orb), .095, np.array([.17, -.42])
    dy = lambda t: a * (lam ** t * ES + lam ** (n - t) * EU)
    pw = lambda x, t: (x @ EU) * lam ** -t * EU + (x @ ES) * lam ** t * ES
    d = [np.linalg.norm(dy(j)) for j in range(n + 1)]
    ft.check('figure 1: p has the period 8, and the distances decrease up to j = 4 and increase after it',
             np.abs((orb[n] - orb[0] + .5) % 1 - .5).max() < 1e-9 and all(d[j] > d[j + 1] for j in range(4)) and all(d[j] < d[j + 1] for j in range(4, 8)))
    v = ft.Vector(F.out, 'closing_torus.pdf', k, k, o[0], o[0] + 1, o[1], o[1] + 1)
    W, M = (1., 1., 1.), 240
    T = np.linspace(0, 1, M + 1)
    arcs = []
    for j in range(n):
        X = np.array([pw(orb[j], t) for t in T])
        Y = X + np.array([dy(j + t) for t in T])
        lo, hi = np.floor(np.minimum(X.min(0), Y.min(0)) - o).astype(int), np.floor(np.maximum(X.max(0), Y.max(0)) - o).astype(int)
        L = []
        for q0 in range(lo[0], hi[0] + 1):
            for q1 in range(lo[1], hi[1] + 1):
                A, B_ = X - np.array([q0, q1]), Y - np.array([q0, q1])
                if (((np.minimum(A, B_) < o + 1.03).all(1)) & ((np.maximum(A, B_) > o - .03).all(1))).any():
                    L.append((A, B_))
        arcs.append(L)

    def part(A, s):
        """the curve without its first and last s cm: the white edge does not touch the points"""
        l = np.r_[0, np.cumsum(np.linalg.norm(np.diff(A, axis=0), axis=1))] * k
        return A[(l > s) & (l < l[-1] - s)]
    for j in sorted(range(n), key=lambda j: -min(j, n - 1 - j) * 10 - (j >= n / 2)):
        for A, B_ in arcs[j]:
            v.poly(part(B_, .16), None, W, 3.2, 1, close=False)
            v.poly(part(A, .16), None, W, 2.9, 1, close=False)
            for i in range(0, M, 4):
                e = min(i + 6, M)
                c = np.concatenate([A[i:e + 1], B_[i:e + 1][::-1]])
                if not ((c.max(0) < o).any() or (c.min(0) > o + 1).any()):
                    v.poly(c, tone(j + (i + 2) / M, n))
            v.poly(B_, None, grey(100), 2.0, 1, close=False)
            v.poly(A, None, grey(60), 1.7, 1, close=False, dash=[4.6, 2.6])
    v.close()
    y = np.array([orb[j] + dy(j) for j in range(n + 1)])
    fold = lambda q: k * ((q - o) % 1.)
    print('     p:', ' '.join('(%.3f,%.3f)' % tuple(fold(q)) for q in orb[:n]))
    print('     y:', ' '.join('(%.3f,%.3f)' % tuple(fold(q)) for q in y))


def closing_bounds():
    """(e): row n: the numbers lambda^min(j,n-j), j = 0, ..., n, for lambda = 1/2; their sums, and the scale of the shades"""
    hb, wb, N = .262, .222, 20
    w_ = lambda v: .14 + .68 * (v ** .30 - 2. ** -3) / (1 - 2. ** -3)
    g = ft.Vector(F.out, 'closing_bounds.pdf', wb * (N + 1), hb * N, 0, wb * (N + 1), -hb * N, 0)
    out = []
    for m in range(1, N + 1):
        s = [0., 0., 0.]
        for j in range(m + 1):
            q = .5 ** min(j, m - j)
            i = 0 if 2 * j < m else 2 if 2 * j > m else 1
            s[i] += q
            c = wb * ((N + 1) / 2 + j - m / 2 - .5)
            g.rect(c + .010, -hb * m + .014, c + wb - .010, -hb * (m - 1) - .014, grey(76 * w_(q)))
        if sum(s) >= 4:
            ft.check(f'figure 1: sum of row {m} below 2/(1 - lambda) = 4', False)
        out.append('%d %.6f %.6f %.6f' % (m, *s))
    g.close()
    with open(F.data('part6_figure1_sums.txt'), 'w') as f:
        f.write('\n'.join(out) + '\n')
    v = ft.Vector(F.out, 'closing_scale.pdf', .62, 11 * .17, 0, .62, -11 * .17, 0)
    for i in range(11):
        v.rect(0, -.17 * (i + 1) + .01, .62, -.17 * i - .01, grey(76 * w_(2. ** -i)))
    v.close()


# ---------------------------------------------------------------- Figure 3
def spectrum():
    """(b): the functions T_a for a horseshoe with four linear branches; (c): the function D_G; shade: a"""
    r, c = np.array([.34, .26, .16, .10]), np.array([0, 0, 1, 1.])
    X = -np.log(r)

    def solve(f, lo, hi):
        for _ in range(200):
            m = (lo + hi) / 2
            lo, hi = (m, hi) if f(m) > 0 else (lo, m)
        return (lo + hi) / 2
    Ta = lambda a, q: solve(lambda T: np.sum(np.exp(q * (c - a)) * r ** T) - 1, -5, 30)
    side = lambda T, k: np.sum(r[c == k] ** T)
    xl = lambda t: t * math.log(t) if t > 0 else 0.

    def D(a):
        if a in (0, 1):
            return solve(lambda T: side(T, a) - 1, 0, 30)
        return solve(lambda T: (1 - a) * math.log(side(T, 0)) + a * math.log(side(T, 1)) - xl(a) - xl(1 - a), 0, 30)
    qa = lambda a: math.log(side(D(a), 0) / (1 - a)) / a
    weights = lambda a: np.exp(qa(a) * (c - a)) * r ** D(a)
    tu = solve(lambda T: np.sum(r ** T) - 1, 0, 30)
    as_ = float(np.sum(r[2:] ** tu))
    A = [0, .06, .17, as_, .55, .8, 1]
    ft.check('figure 3: all functions T_a have the value t_u at q = 0', max(abs(Ta(a, 0.) - tu) for a in A) < 1e-9, f't_u = {tu:.4f}, a_* = {as_:.4f}')
    ft.check('figure 3: the minimum of T_a is D_G(a) and is attained at q_a', all(abs(Ta(a, qa(a)) - D(a)) < 1e-9 and Ta(a, qa(a) + .1) > D(a) and Ta(a, qa(a) - .1) > D(a) for a in A[1:-1]))
    ft.check('figure 3: the slope of D_G at a = 0.8 is -q_a/chi(mu_a)', abs((D(.8 + 1e-5) - D(.8 - 1e-5)) / 2e-5 + qa(.8) / float(np.sum(weights(.8) * X))) < 1e-4)
    col = lambda a: np.full(3, float(np.interp(a, A, np.linspace(ft.INK, .68, 7))))
    w1, w2, h, q0, q1, a0, a1, y0, y1 = 5.9, 6.4, 4.9, -8., 8., -.16, 1.16, 0., 1.35
    v = ft.Vector(F.out, 'spectrum_minima.pdf', w1, h, q0, q1, y0, y1)
    for a in A:
        L = [(x, Ta(a, x)) for x in np.linspace(q0, q1, 241)]
        v.poly([p for p in L if p[1] < y1 + .05], None, col(a), 1.9, 1, close=False, dash=[5.2, 2.6] if a in (0, 1) else None)
    v.close()
    t = (1 - np.cos(np.pi * np.linspace(0, 1, 201))) / 2
    L = [(a, D(a)) for a in t]
    v = ft.Vector(F.out, 'spectrum_curve.pdf', w2, h, a0, a1, y0, y1)
    v.graded(L, [col((p[0] + s[0]) / 2) for p, s in zip(L, L[1:])], 3.2)
    v.close()
    print('     a, D_G(a), q_a:', '  '.join('%.4f %.4f %s' % (a, D(a), '%.4f' % qa(a) if a not in (0, 1) else '-') for a in A))


# ---------------------------------------------------------------- Figure 9
def cookie_cutter():
    """(a) the map T and the intervals of the levels 1 to 8, (b) the rectangles which contain Lambda, (c) the rates of the words"""
    I = (-.1, 1.1)
    X, Y = 5.0, 3.0
    c0, c1 = .65, 1.11
    col = lambda e: np.full(3, .30 + .40 * (float(e) - c0) / (c1 - c0))
    rate = lambda w, q: math.log((I[1] - I[0]) / (q[1] - q[0])) / len(w)
    T1 = lambda x: -2 + np.sqrt(4 + 12 * np.asarray(x))
    dT1 = lambda x: 6 / np.sqrt(4 + 12 * np.asarray(x))
    (a1, b1), (a2, b2) = interval((1,), *I), interval((2,), *I)
    ft.check('figure 9: T maps I_1 and I_2 onto I', abs(T1(a1) - I[0]) + abs(T1(b1) - I[1]) + abs(3 * a2 - 2 - I[0]) + abs(3 * b2 - 2 - I[1]) < 1e-14)
    v = ft.Vector(F.out, 'cookie_cutter_map.pdf', 1.2 * X, 1.2 * Y, *I, *I)
    x1 = np.linspace(a1, b1, 161)
    v.graded([(x, float(T1(x))) for x in x1], [col(math.log(dT1((p + q) / 2))) for p, q in zip(x1, x1[1:])], 3.8)
    v.graded([(a2, I[0]), (b2, I[1])], [col(math.log(3))], 3.8)
    v.close()
    N, dy, hb = 8, .13, .098
    R = []
    s = ft.Vector(F.out, 'cantor_levels.pdf', 1.2 * X, N * dy * Y, *I, -N * dy, 0)
    for n in range(1, N + 1):
        for w in words(n):
            q = interval(w, *I)
            e = rate(w, q)
            R.append((n, e))
            s.rect(q[0], -(n - 1) * dy - hb, q[1], -(n - 1) * dy, col(e))
    s.close()
    ft.check('figure 9: the rates lie in the range of log T\'', all(math.log(60 / 31) < q[1] < math.log(60 / 19) for q in R), f'{min(q[1] for q in R):.3f} to {max(q[1] for q in R):.3f}')
    k = 4.0
    s = ft.Vector(F.out, 'horseshoe_set.pdf', k, k, *I, *I)
    for j in (1, 2):
        a, b = interval((j,), *I)
        s.rect(a, I[0], b, I[1], grey(24))
    for j in (1, 2):
        a, b = interval((j,), *I, maps=B)
        s.rect(I[0], a, I[1], b, grey(100), alpha=.10)
    for w in words(4):
        for u in words(3):
            p, q = interval(w), interval(u, maps=B)
            s.rect(p[0], q[0], p[1], q[1], grey(100))
    s.close()
    x1_ = 46 - math.sqrt(2088)                                       # chi_-: average of log T' on the orbit of period 2
    chi = -(math.log(1 / 3 + (2 + x1_) / 18) + math.log(1 / 3)) / 2
    ft.check('figure 9: chi_- = 0.936041', abs(chi - .936041396) < 1e-8)
    s = ft.Vector(F.out, 'cantor_rates.pdf', k, 2.6, .4, 8.6, .84, 1.13)
    for n, e in R:                                                   # a short line for each word
        s.poly([(n - .30, e), (n + .30, e)], None, grey(100), .8, 1, close=False)
    s.close()
    F.out.bar('bar_rates_v.png', np.array([col(e) for e in np.linspace(c0, c1, 256)]))


# ---------------------------------------------------------------- Figure 10
NC = 24
XC = .5 + .5 * np.cos(math.pi * (2 * np.arange(NC) + 1) / (2 * NC))
VI = np.linalg.inv(cheb.chebvander(2 * XC - 1, NC - 1))


def eigen(t):
    """largest eigenvalue of the collocation matrix of L_t, values of the eigenfunction, weights of the eigenmeasure"""
    A = sum((DG[j](XC) ** t)[:, None] * (cheb.chebvander(2 * G[j](XC) - 1, NC - 1) @ VI) for j in (1, 2))
    w, V = np.linalg.eig(A)
    k = int(np.argmax(w.real))
    h = V[:, k].real
    wl, U = np.linalg.eig(A.T)
    om = U[:, int(np.argmax(wl.real))].real
    return w[k].real, h / (om @ h), om


def masses(t, n):
    """measures of the cylinders of length n, in the order of the intervals, for the equilibrium state of t phi^u"""
    lam, h, om = eigen(t)
    c = VI @ h
    Y = [(XC, np.ones(NC))]
    for _ in range(n):
        Y = [(G[j](x), d * DG[j](x)) for j in (1, 2) for x, d in Y]
    return np.array([float(om @ (d ** t * cheb.chebval(2 * x - 1, c))) for x, d in Y]) / lam ** n


def measures():
    """(a) the area below the distribution function of mu_0; (c) log_2(2^n mu([w])) for mu = mu_{phi^u} and the words of the lengths 1 to 7"""
    n = 7
    J = [interval(w) for w in words(n)]
    M = [masses(t, n) for t in (0., .7037903522088950, 1.)]
    ft.check('figure 10: the masses add up to 1, and mu_0 gives the mass 1/128 to each interval', all(abs(m.sum() - 1) < 1e-12 for m in M) and np.abs(M[0] - 2. ** -n).max() < 1e-13)
    P = [(0., 0.)]
    for i, (a, b) in enumerate(J):
        P += [(a, i / 128), (b, (i + 1) / 128)]
    v = ft.Vector(F.out, 'cantor_function.pdf', 5.5, 5.0, 0, 1, 0, 1)
    v.poly(P + [(1., 1.), (1., 0.)], grey(15))
    v.close()
    col = lambda q: np.full(3, .98 - .45 * (min(max(q, -1.), .5) + 1) / 1.5)               # light: little mass, dark: much mass
    wc, hs = 12.7, .36
    v = ft.Vector(F.out, 'quotients.pdf', wc, 7 * hs, 0, 1, -7, 0)
    gx, gy = .024 / wc, .030 / hs
    for m in range(1, n + 1):
        q = np.log2(masses(1., m) * 2 ** m)
        o = np.argsort(q)
        W = [''.join(map(str, w)) for w in words(m)]
        if m > 1:
            a, b = {W[i] for i in o[:2]}, {W[i] for i in o[-2:]}
            alt = {('12' * m)[:m], ('21' * m)[:m]}
            ft.check(f'figure 10: n = {m}: least mass for 1...1 and 2...2, most mass for 1212... and 2121...', a == {'1' * m, '2' * m} and b == alt)
        for i, z in enumerate(q):
            v.rect(i / 2 ** m + gx / 2, -m + gy / 2, (i + 1) / 2 ** m - gx / 2, -m + 1 - gy / 2, col(float(z)))
    v.close()
    F.out.bar('bar_quotients_v.png', np.array([col(t) for t in np.linspace(-1, .5, 256)]))


if __name__ == '__main__':
    ft.run({'closing_orbits': closing_orbits,
            'closing_torus': closing_torus,
            'closing_bounds': closing_bounds,
            'spectrum': spectrum,
            'cookie_cutter': cookie_cutter,
            'measures': measures})
