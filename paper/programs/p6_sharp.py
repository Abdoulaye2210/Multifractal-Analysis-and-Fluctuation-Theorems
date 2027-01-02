"""Part VI: numerical checks of the results on the horseshoe which are proved in interval arithmetic or exactly
(Proposition 7.2, Tables 3 and 4, (7.5), Figure 11(b), the comparison with periodic points in Section 7.2), and of the
relations for the volume (Propositions 6.7 and 6.13, Theorem 6.11(b)) in an example on the circle.

 1. Proposition 7.2: the orbit of period 2, the two values of W_1 - W_2 (mpmath.iv), the inequality (7.8) on a grid.
 2. Tables 3 and 4 and (7.5): the printed digits against the enclosures of p6_certified.py.
 3. Section 7.2: t_u from the periodic points of period at most 6, 8 and 10 (p6_periodic.c).
 4. Figure 11(b): all points, recomputed by p6_spectrum.c.
 5. The relations for the volume, for f = i j, the product of two involutions of the circle.
 6. The constants quoted in Section 1.3.
Run: python p6_sharp.py    (needs gcc with libquadmath; about three minutes)
"""
import math
import os
import re
import subprocess
import sys
import tempfile

import numpy as np
from mpmath import iv, mp, mpf

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from checks import check, parse_printed, tex_source  # noqa: E402
import p6_certified  # noqa: E402

mp.dps = 40
iv.dps = 50
FAIL = []


def ok(name, cond, info=''):
    print(('ok   ' if cond else 'FAIL ') + name + ('   ' + str(info) if info != '' else ''), flush=True)
    if not cond:
        FAIL.append(name)


SRC = open(tex_source(6), encoding='utf-8').read()

# ------------------------------------------------------------------ 1. Proposition 7.2
print('--- 1. Proposition 7.2')
x1 = 46 - mp.sqrt(2088)
x2 = (2 + x1) / 3
ok('x_1^2 - 92 x_1 + 28 = 0, x_1 = g_1(x_2), 0 < x_1 < 5/12 < 2/3 < x_2 < 1',
   abs(x1 ** 2 - 92 * x1 + 28) < mpf(10) ** -35 and abs(x2 / 3 + x2 ** 2 / 12 - x1) < mpf(10) ** -38 and 0 < x1 < mpf(5) / 12 and mpf(2) / 3 < x2 < 1)
beta = (mp.log(3) - mp.log(mpf(1) / 3 + x2 / 6)) / 2
ok('chi_- = 0.93604139636389843924...', mp.nstr(beta, 25).startswith('0.93604139636389843924') and '0.93604139636389843924' in SRC, mp.nstr(beta, 25))

X2 = (2 + 46 - iv.sqrt(iv.mpf(2088))) / 3
c1 = lambda y: -iv.log(iv.mpf(1) / 3 + y / 6)
BETA = (c1(X2) + iv.log(iv.mpf(3))) / 2


def W1(y, K=60):
    s = iv.mpf(0)
    for _ in range(K):
        s += c1(y) - c1(X2)
        y = (2 + y / 3 + y * y / 12) / 3
    # the remainder: |c_1(y_k) - c_1(x_2)| <= |y_k - x_2|/2 <= 6^{-k}/2
    r = iv.mpf(6) ** (-K)
    return s + iv.mpf([-r.b, r.b])


def W2(y):
    return iv.log(iv.mpf(3)) - BETA + W1((2 + y) / 3)


d1 = W1(iv.mpf(5) / 12) - W2(iv.mpf(5) / 12)
d2 = W1(iv.mpf(2) / 3) - W2(iv.mpf(2) / 3)
ok('(W_1 - W_2)(5/12) = 0.010862... > 0 and (W_1 - W_2)(2/3) = -0.067895... < 0 (interval arithmetic)',
   mpf('0.010862') <= d1.a and d1.b < mpf('0.010863') and mpf('-0.067896') < d2.a and d2.b <= mpf('-0.067895'), (mp.nstr(mpf(d1.a), 10), mp.nstr(mpf(d2.a), 10)))


def w1(y, K=40):
    s, z = np.zeros_like(y), y.copy()
    cx = -math.log(1 / 3 + float(x2) / 6)
    for _ in range(K):
        s += -np.log(1 / 3 + z / 6) - cx
        z = (2 + z / 3 + z * z / 12) / 3
    return s


b = float(beta)
w2 = lambda y: math.log(3) - b + w1((2 + y) / 3)
V = lambda y: np.minimum(w1(y), w2(y))
worst = 1
for lo, hi in ((0, 5 / 12), (2 / 3, 1)):
    y = np.linspace(lo, hi, 20001)
    e1 = -np.log(1 / 3 + y / 6) - b + V(y / 3 + y * y / 12) - V(y)
    e2 = math.log(3) - b + V((2 + y) / 3) - V(y)
    worst = min(worst, e1.min(), e2.min())
    ok(f'on [{lo:.3f}, {hi:.3f}] equality holds for the other branch only', (np.abs(e2 if lo == 0 else e1).max() < 1e-13) and ((e1 if lo == 0 else e2).min() > 0.005),
       f'{(e1 if lo == 0 else e2).min():.5f}')
ok('log T\'(x) >= beta + V(Tx) - V(x) on a grid', worst > -1e-13)

# ------------------------------------------------------------------ 2. Tables 3 and 4
print('--- 2. the proved digits')
encl = {t: p6_certified.enclosures(t) for t in p6_certified.TAUS}
ok('length of the enclosures of a: < 2 10^{-16} for tau = -8, < 2 10^{-22} for the other values',
   mpf(encl['-8'][1].b) - mpf(encl['-8'][1].a) < 2 * mpf(10) ** -16 and all(mpf(e[1].b) - mpf(e[1].a) < 2 * mpf(10) ** -22 for t, e in encl.items() if t != '-8'))


def agrees(printed, x):
    """the whole enclosure rounds (or truncates, if the number ends in dots) to the printed digits"""
    r = check('VI', '', '', printed, x)
    return r['verdict'] == 'OK'


i = SRC.index('\\label{tab:spectrum}')
rows = re.findall(r'^\$(-?\d+|t_u)\$ & (.*?)\\\\', SRC[i:SRC.index('\\end{tabular}', i)], re.M)
good, n = True, 0
for tau, cells in rows:
    nums = [re.sub(r'\\phantom\{-\}|\$', '', c).strip() for c in cells.split('&')]
    for nm, x in zip(nums, encl[tau]):
        n += 1
        good &= agrees(nm, x)
ok('Table 3: every printed digit', good and len(rows) == 11 and n == 44, f'{n} entries')
if not good:
    print([(tau, nm) for tau, cells in rows for nm, x in zip([re.sub(r'\\phantom\{-\}|\$', '', c).strip() for c in cells.split('&')], encl[tau]) if not agrees(nm, x)])
i = SRC.index('\\label{tab:certified}')
T4 = SRC[i:SRC.index('\\end{tabular}', i)]
cell = lambda row: re.search(re.escape(row) + r'[^&]*&[^&]*& \$(?:\\phantom\{-\})?(-?[0-9.]+)\\ldots\$', T4).group(1) + '...'
chim = (iv.log(iv.mpf(3)) + c1(X2)) / 2
want = {'$t_u = \\dimH C$': iv.mpf([p6_certified.T1, p6_certified.T2]), '$P(\\phi^u)$': encl['1'][0], '$\\chi^u(\\mu_{t_u\\phi^u})$': encl['t_u'][1], '$\\chi^u(\\mu_0)$': encl['0'][1],
        '$d^u(\\mu_0)$': encl['0'][3], '$d^u(\\mu_{\\phi^u})$': encl['1'][3], '$\\chi_-$': chim, '$\\chi_+$': iv.log(iv.mpf(3)), '$\\htop(f|_\\Lambda)$': iv.log(iv.mpf(2))}
ok('Table 4: every proved digit', all(agrees(cell(k), x) for k, x in want.items()), '; '.join(cell(k) for k in want))
ok('Table 4: the simple bounds', math.floor(1e4 * math.log(2) / math.log(3)) == 6309 and -0.4055 <= math.log(2 / 3) and math.log(5 / 6) <= -0.1823)
i = SRC.index('\\label{eq:three_measures}')
E75 = SRC[i:SRC.index('\\end{equation}', i)]
nums = re.findall(r'(0\.\d+)\\ldots', E75)
ok('(7.5)', len(nums) == 9 and all(agrees(nums[3 * a + j] + '...', encl[t][j + 1]) for a, t in enumerate(('t_u', '0', '1')) for j in range(3)))

# ------------------------------------------------------------------ 3. periodic points
print('--- 3. periodic points')
tmp = tempfile.mkdtemp()
for c in ('p6_periodic', 'p6_spectrum'):
    subprocess.run(['gcc', '-O2', '-o', os.path.join(tmp, c), os.path.join(HERE, c + '.c'), '-lquadmath', '-lm'], check=True)
out = {int(l.split()[0]): mpf(l.split()[2]) for l in subprocess.run([os.path.join(tmp, 'p6_periodic'), '10'], capture_output=True, text=True, check=True).stdout.splitlines()}
ok('differences 4.3e-10, 3.2e-16, 5.5e-25 for the periods up to 6, 8, 10', all(agrees(p_, out[k]) for k, p_ in ((6, '4.3\\cdot10^{-10}'), (8, '3.2\\cdot10^{-16}'), (10, '5.5\\cdot10^{-25}')))
   and '$4.3\\cdot10^{-10}$, $3.2\\cdot10^{-16}$ and $5.5\\cdot10^{-25}$' in SRC, ', '.join(mp.nstr(out[k], 3) for k in (6, 8, 10)))
ok('numbers of points 126, 510, 2046', [sum(2 ** k for k in range(1, m + 1)) for m in (6, 8, 10)] == [126, 510, 2046])

# ------------------------------------------------------------------ 4. Figure 11(b)
print('--- 4. Figure 11(b)')
f0 = SRC.rindex('\\begin{figure}', 0, SRC.index('\\label{fig:spectrum}'))
pl = re.findall(r'coordinates \{([^}]*)\}', SRC[f0:SRC.index('\\label{fig:spectrum}')])
pts = [q for q in ([tuple(map(float, q)) for q in re.findall(r'\(([-0-9.]+),([-0-9.]+)\)', s)] for s in pl) if len(q) > 20][1:]
taus = (list(np.round(np.linspace(-32, -8, 25), 3)) + list(np.round(np.linspace(-7.5, -2, 12), 3)) + list(np.round(np.linspace(-1.5, 3, 10), 3))
        + list(np.round(np.linspace(3.5, 16, 26), 3)) + list(np.round(np.linspace(18, 48, 16), 3)) + [52, 56, 60, 64, 70, 76, 82, 88, 96])
res = {}
for N in ('80', '112'):
    r = subprocess.run([os.path.join(tmp, 'p6_spectrum'), N] + [str(t) for t in taus], capture_output=True, text=True, check=True).stdout.split('\n')
    res[N] = np.array([[float(v) for v in l.split()] for l in r if l])
A = res['80']
dev = max(max(max(abs(a - X), abs(v - Y)) for a, v, (X, Y) in zip(A[:, 2], A[:, col], P_)) for col, P_ in ((4, pts[0]), (3, pts[1])))
ok('the 98 points of each curve', len(pts) == 2 and len(pts[0]) == len(pts[1]) == len(taus) == 98 and dev < 0.501e-5, f'largest deviation {dev:.7f} (5 decimals printed)')
ok('N = 80 and N = 112 agree', np.abs(res['80'][:, 1:5] - res['112'][:, 1:5]).max() < 1e-6, f"{np.abs(res['80'][:, 1:5] - res['112'][:, 1:5]).max():.1e}")
ok('the curves cover the exponents between 0.93627 and 1.09860 and lie between chi_- and log 3', round(A[:, 2].min(), 5) == 0.93627 and abs(A[:, 2].max() - 1.0986) < 1e-5
   and A[:, 2].min() > b and A[:, 2].max() < math.log(3), (A[:, 2].min(), A[:, 2].max()))

# ------------------------------------------------------------------ 5. the volume
print('--- 5. relations for the volume on the circle')
n_grid = 4096
X = np.arange(n_grid) / n_grid
phi = lambda x: x + 0.06 * np.sin(2 * np.pi * x) + 0.02 * np.cos(4 * np.pi * x)
dphi = lambda x: 1 + 0.12 * np.pi * np.cos(2 * np.pi * x) - 0.08 * np.pi * np.sin(4 * np.pi * x)


def phinv(y):
    x = y.copy()
    for _ in range(60):
        x = x - (phi(x) - y) / dphi(x)
    return x


ok('phi is a diffeomorphism of the circle, and the inverse is computed correctly', dphi(X).min() > 0.3 and np.abs(phi(phinv(3 * X - 1)) - 3 * X + 1).max() < 1e-13, f'{dphi(X).min():.3f}')


def f_and_df(x):                                       # f = i j, i(x) = -x, j = phi (0.3 - .) phi^{-1}
    z = phinv(x)
    return -phi(0.3 - z), dphi(0.3 - z) / dphi(z)


def orbit(x, n):
    pts_, L = [x], np.zeros_like(x)
    for _ in range(n):
        x, d = f_and_df(x)
        L = L + np.log(np.abs(d))
        pts_.append(x)
    return pts_, -L                                    # S_n eps = -log |(f^n)'|


worst_t, worst_u, best_u = 0, 0, 0
for n in (1, 2, 3, 5):
    p_, S = orbit(X, n)
    w = np.exp(-S)
    worst_t = max(worst_t, abs(w.mean() - 1))
    Th = -p_[-1]                                       # Theta = i f^n
    _, S2 = orbit(Th, n)
    worst_t = max(worst_t, np.abs(S2 + S).max())
    for F in (lambda x: np.cos(2 * np.pi * x) + 0.3 * np.sin(6 * np.pi * x), lambda x: np.exp(np.sin(2 * np.pi * x))):
        worst_t = max(worst_t, abs(F(Th).mean() - (F(X) * w).mean()))
    Sig = S.mean()
    for v in (lambda x: np.sin(2 * np.pi * x), lambda x: np.cos(2 * np.pi * x), lambda x: np.sin(4 * np.pi * x + 1), None):
        if v is None:
            Y = S
        else:
            Y = sum(v(q) - v(-f_and_df(q)[0]) for q in p_[:-1])
            Y2 = sum(v(q) - v(-f_and_df(q)[0]) for q in orbit(Th, n)[0][:-1])
            worst_t = max(worst_t, np.abs(Y2 + Y).max())
        q = Y.mean() ** 2 / (math.tanh(Sig / 2) * (Y ** 2).mean())
        worst_u = max(worst_u, q)
ok('Proposition 6.7: the mean of e^{-S_n} is 1, S_n(Theta x) = -S_n(x), the integrals of F(Theta x) and of F e^{-S_n} agree; S_n u is odd', worst_t < 1e-9, f'{worst_t:.1e}')
ok('Proposition 6.13 for 16 functions', worst_u <= 1, f'largest quotient of the two sides {worst_u:.4f}')
# Theorem 6.11(b): a time reversal which does not preserve the length, I = psi (-.) psi^{-1}, f = I J
psi = lambda x: x + 0.07 * np.sin(2 * np.pi * x + 0.4)
dpsi = lambda x: 1 + 0.14 * np.pi * np.cos(2 * np.pi * x + 0.4)


def psinv(y):
    x = y.copy()
    for _ in range(60):
        x = x - (psi(x) - y) / dpsi(x)
    return x


def Inv(x):
    z = psinv(x)
    return psi(-z), -dpsi(-z) / dpsi(z)


def g(x):                                              # g = I J with J = phi (0.3 - .) phi^{-1}
    z = phinv(x)
    y, dy = phi(0.3 - z), -dphi(0.3 - z) / dphi(z)
    u, du = Inv(y)
    return u, du * dy


def Sg(x, n):
    L = np.zeros_like(x)
    for _ in range(n):
        x, d = g(x)
        L -= np.log(np.abs(d))
    return x, L


eps_max = np.abs(np.log(np.abs(g(X)[1]))).max()
kap = np.abs(np.log(np.abs(Inv(X)[1]))).max()
wr, wd = 0, 0
for n in (1, 2, 4, 7):
    y, _ = Sg(X, n - 1)
    Ty = Inv(y)[0]
    S, S2 = Sg(X, n)[1], Sg(Ty, n)[1]
    wr = max(wr, np.abs(S + S2).max() / (2 * kap + 2 * eps_max))
    d = np.abs(Inv(y)[1]) * np.exp(-Sg(X, n - 1)[1])
    wd = max(wd, np.abs(np.log(d) + S).max() / (2 * kap + 2 * eps_max))
ok('Theorem 6.11(b): |S_n(Theta y) + S_n(y)| <= V_i and |log |det D Theta| + S_n| <= V_i', wr <= 1 and wd <= 1, f'quotients {wr:.3f}, {wd:.3f}')

# ------------------------------------------------------------------ 6. constants of Section 1.3
print('--- 6. constants')
gm = (1 + math.sqrt(5)) / 2
ok('24/(1 - lambda)^2 > 164 for lambda > 1/phi, and (phi^4 + phi^2)^{1/2} = 3.07...', 24 / (1 - 1 / gm) ** 2 > 164 and 3.07 < math.sqrt(gm ** 4 + gm ** 2) < 3.08, (24 / (1 - 1 / gm) ** 2, math.sqrt(gm ** 4 + gm ** 2)))

print()
print('ALL CHECKS PASS' if not FAIL else f'FAILED: {FAIL}')
