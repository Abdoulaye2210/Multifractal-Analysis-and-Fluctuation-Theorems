"""Compares the numbers printed in the paper with the values computed here. Run:  python check_tables.py   (about one minute)"""

import csv
import pathlib

import mpmath as mp
import numpy as np

import fluctuation as F
import horseshoe as H

ROWS = []


def compare(place, quantity, printed, value, rule="cut"):
    """Rules: cut (decimals cut off), nearest, last (one unit of the last decimal), at most."""
    mantissa, _, power = printed.partition("e")
    unit = 10.0 ** (int(power or 0) - len(mantissa.partition(".")[2]))
    d = float(mp.mpf(value) - mp.mpf(printed))
    sign = 1 if float(printed) >= 0 else -1
    good = {"cut": -1e-3 * unit <= sign * d <= unit, "nearest": abs(d) <= unit / 2 * (1 + 1e-3), "last": abs(d) <= unit, "at most": d <= 0}[rule]
    ROWS.append((place, quantity, ("at most " if rule == "at most" else "") + printed, mp.nstr(mp.mpf(value), 15), "yes" if good else "NO"))


def horseshoe():
    c = H.Collocation(40)
    root = c.root()
    compare("(7.4)", "dimension of C", "0.70379035220889", root, "last")
    for name, t, row in (("measure of full dimension", root, ("0.982972674195", "0.691806684583", "0.703790352208")), ("maximal entropy", 0.0, ("0.986863405695", "0.693147180559", "0.702373982619")),
                         ("equilibrium state of phi^u", 1.0, ("0.981474807843", "0.690532582224", "0.703566282808"))):
        p, a = c.eigen(t)[:2]
        for what, text, value in zip(("exponent", "entropy", "dimension"), row, (a, p + t * a, (p + t * a) / a)):
            compare("(7.5)", f"{what}, {name}", text, value, "last")
    compare("Section 7.3", "P(phi^u)", "-0.29094222561874", c.pressure(1.0), "last")
    compare("Section 7.3", "exp P(phi^u)", "0.747558866521", np.exp(c.pressure(1.0)), "last")
    table = {-8: ("8.87871147", "1.06711494", "0.34179197", "0.32029537"), -4: ("4.70096827", "1.02071209", "0.61811989", "0.60557712"), -2: ("2.68018924", "1.00101954", "0.67815016", "0.67745947"),
             -1: ("1.68313729", "0.99331048", "0.68982680", "0.69447249"), 0: ("0.69314718", "0.98686341", "0.69314718", "0.70237398"), 1: ("-0.29094223", "0.98147481", "0.69053258", "0.70356628"),
             2: ("-1.27008964", "0.97694883", "0.68380801", "0.69994251"), 4: ("-3.21651038", "0.96984436", "0.66286705", "0.68347776"), 8: ("-7.07556738", "0.96049370", "0.60838224", "0.63340576"),
             16: ("-14.71479988", "0.95052115", "0.49353851", "0.51922938")}
    for tau, row in table.items():
        p, a = c.eigen(float(tau))[:2]
        for what, text, value in zip(("p", "a", "h", "D"), row, (p, a, p + tau * a, (p + tau * a) / a)):
            compare("Table 3", f"{what}, tau = {tau}", text, value, "nearest")
    compare("Table 4", "smallest exponent chi_-", "0.93604139636389", H.smallest_exponent(), "last")
    t, steps = np.log(2) / np.log(3), []
    for _ in range(4):
        p, a = c.eigen(t)[:2]
        steps.append((t, p))
        t += p / a
    for k, (text, size) in enumerate((("0.630929753571", "7.16e-2"), ("0.703776223173", "1.39e-5"), ("0.703790352208", "5.2e-13"))):
        compare("Table 2", f"t_{k} of Newton's iteration", text, steps[k][0], "last")
        if k < 2:
            compare("Table 2", f"p(t_{k})", size, steps[k][1], "nearest")
    W = [np.subtract(*H.sub_action(v)) for v in (5 / 12, 2 / 3)]
    compare("Proposition 7.2", "(W1 - W2)(5/12)", "0.010862", W[0])
    compare("Proposition 7.2", "(W1 - W2)(2/3)", "-0.067895", W[1])
    m0, m1, m2 = (c.measures(t, 12) for t in (0.0, root, 1.0))
    compare("Section 7.3", "largest difference of the distribution functions, full dimension", "0.018", np.abs(np.cumsum(m1 - m0)).max(), "at most")
    compare("Section 7.3", "largest difference of the distribution functions, phi^u", "0.024", np.abs(np.cumsum(m2 - m0)).max(), "at most")
    T, alpha, D = H.bernoulli_spectrum(1.0)
    compare("Figure 4", "dimension of the Bernoulli measure (0.7, 0.3)", "0.5560", alpha)
    compare("Figure 4", "alpha_-", "0.3246", -np.log(0.7) / np.log(3))
    compare("Figure 4", "alpha_+", "1.0959", -np.log(0.3) / np.log(3))


def interval_arithmetic():
    mp.mp.dps = 55
    good, a, b = H.prove_root()
    ROWS.append(("Section 7.3", "0.7037903522088950222433196 < t_u < 0.7037903522088950222433197", "proved", "proved" if good else "not proved", "yes" if good else "NO"))
    for t, text in (("0.7037903522", "8.7435e-12"), ("0.7037903523", "-8.9553e-11")):
        e = H.enclose(t)
        compare("Section 7.3", f"p({t}), interval arithmetic", text, mp.log((mp.mpf(e.a) + mp.mpf(e.b)) / 2))
    e = H.enclose("1")
    compare("Table 4", "P(phi^u), interval arithmetic", "-0.29094222561874260839", mp.log(mp.mpf(e.a)))
    mp.mp.dps = 15


def fluctuations():
    op = F.Operator()
    for s, text in ((1.0, "0.400"), (-2.0, "0.271")):
        compare("Section 6.4", f"P_g^+({s:.0f})", text, op.pressure(s), "nearest")
    a, b = F.derivative(op.pressure, 0.0), F.derivative(op.pressure, -1.0)
    for what, text, value in (("e_g(mu^+)", "0.2195", a), ("e_g(mu^-)", "-0.1819", b), ("e_F(mu^+)", "0.4014", a - b)):
        compare("Section 6.4", what, text, value, "nearest")
    mean, r = F.relative_variance(op)
    compare("Section 6.7", "Sigma_1", "0.4", mean[0], "nearest")
    for n, text in ((1, "2.003"), (2, "2.003"), (16, "1.78")):
        compare("Figure 8", f"Sigma_n times the relative variance, n = {n}", text, r[n - 1], "nearest")
    var = F.second(op.pressure, 0.0) + F.second(op.pressure, -1.0)
    compare("Section 6.7", "asymptotic variance / mean^2", "4.35", var / (a - b) ** 2, "nearest")
    compare("Section 6.7", "2 / (e^x - 1)", "4.05", 2 / np.expm1(a - b), "nearest")
    compare("Section 6.7", "2 / x", "4.98", 2 / (a - b), "nearest")


if __name__ == "__main__":
    for job in (horseshoe, interval_arithmetic, fluctuations):
        job()
    with open(pathlib.Path(__file__).resolve().parent / "data" / "printed_and_computed.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["place in the paper", "quantity", "printed", "computed", "agrees"])
        w.writerows(ROWS)
    for r in ROWS:
        print(f"{r[0]:15s} {r[1]:66s} {r[2]:>24s} {r[3]:>18s}  {r[4]}")
    print(f"{sum(r[4] == 'yes' for r in ROWS)} of {len(ROWS)} statements agree")
