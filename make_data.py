"""Computes the tables of the folder data/. Run:  python make_data.py   (about five minutes)"""

import csv
import pathlib

import mpmath as mp
import numpy as np

import fluctuation as F
import horseshoe as H

DATA = pathlib.Path(__file__).resolve().with_name("data")
TAUS = (-8, -4, -2, -1, 0, None, 1, 2, 4, 8, 16)            # None stands for the root t_u


def save(name, header, rows):
    DATA.mkdir(exist_ok=True)
    with open(DATA / name, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows([[v if isinstance(v, (str, int, np.integer)) else f"{v:.12g}" for v in r] for r in rows])
    print(f"data/{name}: {len(rows)} rows")


def horseshoe():
    c, d = H.Collocation(40), H.Collocation(64)
    root = c.root()
    rows = []
    for tau in TAUS:
        t = root if tau is None else float(tau)
        p, a = c.eigen(t)[:2]
        rows.append(("t_u" if tau is None else tau, t, p if tau is not None else 0.0, a, p + t * a, (p + t * a) / a))
    save("lyapunov_table.csv", ["tau", "value_of_tau", "p", "a", "h", "D"], rows)
    t = np.round(np.arange(-1, 2.001, 0.02), 2)
    save("pressure.csv", ["tau", "p"], [(v, c.pressure(v)) for v in t])
    rows = []
    for v in np.r_[-np.geomspace(0.05, 30, 90)[::-1], 0, np.geomspace(0.05, 60, 110)]:
        p, a = d.eigen(v)[:2]
        rows.append((v, a, p + v * a, (p + v * a) / a))
    save("lyapunov_spectrum.csv", ["tau", "a", "h", "D"], rows)
    n = 8
    x = H.pieces(n)
    save("equilibrium_measures.csv", ["left_end", "right_end", "maximal_entropy", "full_dimension", "equilibrium_state_phi_u"], [(*e, *m) for e, m in zip(x, np.stack([c.measures(s, n) for s in (0.0, root, 1.0)], 1))])
    rows = []
    for n in range(1, 8):
        m = c.measures(1.0, n)
        rows += [(n, i, v, np.log2(v * 2.0**n)) for i, v in enumerate(m)]
    save("cylinder_masses.csv", ["n", "word_in_the_order_of_the_intervals", "mass_phi_u", "log2_of_2^n_mass"], rows)
    y = np.linspace(0, 1, 401)
    W1, W2 = H.sub_action(y)
    save("sub_action.csv", ["y", "W1", "W2"], list(zip(y, W1, W2)))
    q = np.round(np.arange(-12, 12.01, 0.05), 2)
    save("bernoulli_spectrum.csv", ["q", "T", "alpha", "dimension"], list(zip(q, *H.bernoulli_spectrum(q))))
    rows = []
    for a in np.linspace(0, 1, 101):
        Q = np.linspace(-14, 14, 561)
        T = H.four_branches(a, Q)
        k = T.argmin()
        rows.append((a, Q[k], T[k]))
    save("four_branches.csv", ["a", "q_a", "D"], rows)


def convergence():
    """Errors of the collocation method and of the periodic points, with 75 digits."""
    mp.mp.dps = 75
    ts = {"-4": mp.mpf(-4), "t_u": None, "1": mp.mpf(1)}
    root = mp.findroot(lambda t: H.eigen_mp(t, 48)[0] - 1, (mp.mpf("0.7037"), mp.mpf("0.7038")), tol=mp.mpf(10) ** -110)
    ts["t_u"] = root
    exact = {k: mp.log(H.eigen_mp(v, 72)[0]) for k, v in ts.items()}
    rows = [(N, *(float(abs(mp.log(H.eigen_mp(v, N)[0]) - exact[k])) for k, v in ts.items())) for N in (4, 6, 8, 10, 12, 14, 16, 20, 24, 28, 32, 36, 40)]
    save("collocation_errors.csv", ["N", "error_t=-4", "error_t=t_u", "error_t=1"], rows)
    mp.mp.dps = 40
    rows = [(n, 2 ** (n + 1) - 2, float(abs(H.periodic_root(n) - root))) for n in range(2, 11)]
    save("periodic_point_errors.csv", ["largest_period", "number_of_points", "error_of_t_u"], rows)
    (DATA / "dimension.txt").write_text("t_u = dim C = " + mp.nstr(root, 38) + "\n")
    print("t_u =", mp.nstr(root, 38))


def proof():
    mp.mp.dps = 55
    rows = []
    for t in ("0.7037903522", "0.7037903523", "0.7037903522088950222433196", "0.7037903522088950222433197", "1"):
        e = H.enclose(t)
        lo, hi = mp.log(mp.mpf(e.a)), mp.log(mp.mpf(e.b))
        rows.append((t, mp.nstr(lo, 30), mp.nstr(hi, 30), mp.nstr(hi - lo, 3)))
    save("interval_enclosures.csv", ["t", "lower_bound_of_p(t)", "upper_bound_of_p(t)", "width"], rows)


def fluctuations():
    op = F.Operator()
    s = np.round(np.arange(-3.0, 2.001, 0.05), 2)
    P = np.array([op.pressure(v) for v in s])
    save("volume_contraction_pressure.csv", ["s", "P_plus"], list(zip(s, P)))
    mean, r = F.relative_variance(op)
    save("relative_variance.csv", ["n", "Sigma_n", "Sigma_n_times_relative_variance"], [(i + 1, a, b) for i, (a, b) in enumerate(zip(mean, r))])
    S = F.simulate((4, 8, 16))
    rows = []
    for n, v in S.items():
        width = 0.5
        edges = np.arange(-40, 40 + width / 2, width) - width / 2
        count, _ = np.histogram(v, edges)
        middle = (edges[1:] + edges[:-1]) / 2
        rows += [(n, m, int(k), k / len(v) / width) for m, k in zip(middle, count) if k]
    save("entropy_production_histogram.csv", ["n", "sum", "count", "density"], rows)


if __name__ == "__main__":
    for job in (horseshoe, convergence, proof, fluctuations):
        job()
