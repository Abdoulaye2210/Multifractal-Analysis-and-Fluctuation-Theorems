"""Part VI, Section 7.3: proved values of the exponents, entropies and dimensions of Tables 3 and 4.

The pressure p(tau) = P(tau phi^u) is convex and decreasing.  For h > 0, therefore,
    (p(tau) - p(tau + h))/h <= -p'(tau) <= (p(tau - h) - p(tau))/h ,
and enclosures of p at the points tau - h, tau, tau + h (p6_validated_bowen.validated_p: interval arithmetic,
outward rounding) give an enclosure of a = -p'(tau), hence of h(a) = p(tau) + tau a and of D(a) = h(a)/a.
At tau = t_u, which lies between two consecutive 25-digit decimals t1 < t_u < t2, one uses -p'(t2) <= -p'(t_u) <= -p'(t1).
Run: python p6_certified.py      (about two minutes)
"""
import os
import sys

from mpmath import iv, mp, mpf, nstr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p6_validated_bowen import validated_p  # noqa: E402

mp.dps = 40
H_STEP = '0.00000000000000000001'                       # h = 10^{-20}
H_LONG = {'-8': '0.00000000000001'}                     # h = 10^{-14} for tau = -8, where the enclosures of p are longest
T1, T2 = '0.7037903522088950222433196', '0.7037903522088950222433197'
TAUS = ['-8', '-4', '-2', '-1', '0', 't_u', '1', '2', '4', '8', '16']


def step(t):
    return H_LONG.get(t, H_STEP)


def shifted(t, sign):
    with mp.workdps(60):
        return mp.nstr(mpf(t) + sign * mpf(step(t)), 45, min_fixed=-mp.inf, max_fixed=mp.inf)


def slope(t, side):
    """enclosure of the difference quotient of -p to the left ('l') or to the right ('r') of t"""
    h = iv.mpf(step(t))
    if side == 'l':
        return (validated_p(shifted(t, -1))[0] - validated_p(t)[0]) / h
    return (validated_p(t)[0] - validated_p(shifted(t, 1))[0]) / h


def enclosures(tau):
    if tau == 't_u':
        p = iv.mpf([0, 0])
        a = iv.mpf([slope(T2, 'r').a, slope(T1, 'l').b])
        t = iv.mpf([iv.mpf(T1).a, iv.mpf(T2).b])
    else:
        p = validated_p(tau)[0]
        a = iv.mpf([slope(tau, 'r').a, slope(tau, 'l').b])
        t = iv.mpf(tau)
    ent = p + t * a
    return p, a, ent, ent / a


def digits(x, n=20):
    """the common leading digits of the two ends (at most n)"""
    lo, hi = nstr(mpf(x.a), 30), nstr(mpf(x.b), 30)
    out = ''
    for c, d in zip(lo, hi):
        if c != d:
            break
        out += c
    return out[:n + 3]


if __name__ == '__main__':
    for tau in TAUS:
        p, a, ent, D = enclosures(tau)
        print(tau, '| p', digits(p), '| a', digits(a), '| h', digits(ent), '| D', digits(D), '| width of a', nstr(mpf(a.b) - mpf(a.a), 3), flush=True)
