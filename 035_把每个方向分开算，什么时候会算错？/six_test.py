"""Reproduce Si2--Si4 exactly and check the finite steps of Si1 numerically."""

import json
import math
import os
from collections import Counter, defaultdict
from fractions import Fraction as F

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np


SEED = 6123006
TOL = 1e-8
L = 14 / 5
NORM = 9 / 5
counts = Counter()
errors = defaultdict(float)


def check(key, excess):
    value = float(np.max(excess, initial=0.0))
    if not math.isfinite(value) or value > TOL:
        raise AssertionError((key, value))
    errors[key] = max(errors[key], value)


def exact_examples():
    def trans(a):
        return tuple(zip(*a))

    def mul(a, b):
        return tuple(tuple(sum(x * y for x, y in zip(row, col))
                           for col in trans(b)) for row in a)

    def scale(a, s):
        return tuple(tuple(s * x for x in row) for row in a)

    def norm2(a):
        return sum(x * x for row in a for x in row)

    eye = ((1, 0), (0, 1))
    b = ((F(1), F(0)), (F(0), F(13, 18)))
    rot = scale(((13, -84), (84, 13)), F(1, 85))
    assert mul(trans(rot), rot) == eye
    c = mul(rot, b)
    a = trans(mul(b, c))
    u = F(13, 18) ** 2
    delta = (1 - u) ** 2 * F(84, 85) ** 2
    x2, x0 = 1 - delta, F(88118, 100000)
    ell, k = x2 + u**2, 1 + u**3 - (1 + u) * delta
    v = F(3, 2)
    abc = mul(a, mul(b, c))
    assert mul(trans(c), c) == mul(trans(b), b) == ((1, 0), (0, u))
    assert abc[0][0] + abc[1][1] == norm2(a) == norm2(mul(b, c)) == ell
    assert norm2(mul(a, b)) == norm2(mul(c, a)) == k
    assert x2 > x0**2 and 2 * u**2 <= ell
    bounds = (2 * u * ell, (k + v * ell) * (x2 / (x0 + v) + u**2 / (u + v)))
    assert max(bounds) < F(199, 200) * ell**2 < (F(400, 401) * ell) ** 2
    scales = (27540, 18, 1530)
    ai, bi, ci = [scale(m, s) for m, s in zip((a, b, c), scales)]
    assert ai == trans(mul(bi, ci))
    for m in (ai, bi, ci):
        assert all(x.denominator == 1 for row in m for x in row)
    for x, y, s in ((mul(ai, bi), mul(a, b), 27540 * 18),
                    (mul(bi, ci), mul(b, c), 18 * 1530),
                    (mul(ci, ai), mul(c, a), 1530 * 27540)):
        assert x == scale(y, s)
    assert norm2(ai) == math.prod(scales) * ell
    assert sum(F(461, 200)**j / math.factorial(j) for j in range(9)) > 10
    assert F(9, 5) / (8 + F(14, 5)) == F(1, 6)
    counts["exact_examples"] = 2
    return {
        "ell": str(ell), "k": str(k), "x2_minus_x0_squared": str(x2 - x0**2),
        "diagonal_squared_ratio_upper_bounds": [str(s / ell**2) for s in bounds],
        "strict_trace_ratio_lower": "401/400",
        "integer_matrices_ABC": [
            [[int(x) for x in row] for row in m] for m in (ai, bi, ci)
        ],
        "integer_trace": int(norm2(ai)),
    }


def sv(a):
    return np.linalg.svd(a, compute_uv=False)


def tails(a):
    return np.r_[np.cumsum(a[::-1])[::-1], 0.0]


def capped_pair(x, d, demand):
    n = len(demand)
    resource = x * d
    remaining = resource.copy()
    fractions = np.zeros((n, n))
    for i in range(n - 1, -1, -1):
        need = demand[i] / L
        for j in range(i, n):
            if need <= 0:
                break
            if remaining[j] <= 0:
                continue
            used = min(remaining[j], need)
            fractions[i, j] = used / resource[j]
            remaining[j] -= used
            need -= used
        check("allocation_shortfall", need)
    check("allocation_columns", fractions.sum(axis=0) - 1)
    check("allocation_demand", np.abs(fractions @ resource - demand / L))
    result = []
    for a in (x, d):
        b2 = (8 * a**2 + L * (fractions @ (a**2))) / (8 + L)
        check("assigned_squared_tails", tails(b2) - tails(a**2))
        result.append(np.sqrt(b2))
    check("assigned_products", demand / (8 + L) - result[0] * result[1])
    return result


def scaled_nodes(y):
    # In log(a), split at every cutoff and slope change of w(y/a).
    logs = np.log(y[y > 0])
    knots = np.unique(np.concatenate((logs, logs - math.log(10), logs + math.log(10))))
    nodes, weights = np.polynomial.legendre.leggauss(12)
    for lo, hi in zip(knots, knots[1:]):
        middle, radius = (lo + hi) / 2, (hi - lo) / 2
        if not np.any(np.abs(logs - middle) < math.log(10)):
            continue
        for point, weight in zip(nodes, weights):
            yield math.exp(middle + radius * point), radius * weight


def test_case(abc, kind):
    a, b, c = abc
    n, size = min(a.shape + b.shape), max(a.shape + b.shape)
    counts["matrix_triples"] += 1
    counts[kind] += 1
    counts["rectangular" if n != size else "square"] += 1
    rho = abs(np.trace(a @ b @ c))

    def pad(m):
        return np.pad(m, ((0, size - m.shape[0]), (0, size - m.shape[1])))

    a, b, c = map(pad, abc)
    u, y, vh = np.linalg.svd(b)
    a, c = a @ u, vh @ c
    x, z = sv(a), sv(c)
    m = c @ a
    d, e, f = sv(y[:, None] * c), sv(m), sv(a * y)
    zmat = y[:, None] * m * y
    check("padded_trace", abs(abs(y @ np.diag(m)) - rho))
    trace_mass = np.zeros(size)
    norms_left, norms_right = np.zeros(size), np.zeros(size)
    tj = np.zeros(4 * size)
    # Finite quadrature tests of the identities and inequalities, not a
    # replacement for the analytic integrals in Si5--Si9.
    for scale, mu in scaled_nodes(y):
        ratio = y / scale
        w = np.zeros_like(y)
        active = (ratio >= 0.1) & (ratio <= 10)
        w[active] = np.minimum(1.0, 1 / ratio[active])
        singulars = sv(w[:, None] * zmat * w)
        tj[:size] += singulars * (mu / scale)
        trace_mass += mu * w**2 * y**2 / scale
        norms_left += mu * w**2
        norms_right += mu * (ratio * w)**2
        upper = np.minimum.reduce((scale**2 * e, d*f, y**2 * e,
                                   scale**2*x*z, y**2*x*z))
        check("Si7", singulars - np.repeat(upper, 4)[:size])
        counts["scales"] += 1
    check("Si5_trace_identity", np.abs(trace_mass - NORM * y))
    check("Si5_left", norms_left - L)
    check("Si5_right", norms_right - L)
    check("Si6", NORM * rho - tj.sum())
    check("zero_padding_tail", tj[n:].sum())
    # SVD round-off may leave nonzero dust beyond the exact rank.
    tj[n:] = 0
    t = tj.reshape(size, 4).sum(axis=1)
    check("Si8", t - 8*np.minimum.reduce((y*e, np.sqrt(d*e*f), x*y*z)))
    check("Si10_DM", tails(t) - L * tails(x*d))
    check("Si10_MD", tails(t) - L * tails(z*f))
    check("Si10_index", np.abs(tails(t) - tails(tj)[::4]))
    # Check the rank-2m residual and nuclear tail before integration.
    for p, q in ((y[:, None] * c, a), (c, a*y)):
        up, sp, vp = np.linalg.svd(p)
        uq, sq, vq = np.linalg.svd(q)
        for j in range(n + 1):
            left = (up[:, j:] * sp[j:]) @ vp[j:]
            right = (uq[:, j:] * sq[j:]) @ vq[j:]
            residue = left @ right
            check("rank_2m", sv(p @ q - residue)[2*j:].sum())
            check("nuclear_tail", sv(residue).sum() - sp[j:] @ sq[j:])
            counts["product_residuals"] += 1
    t = t[:n].copy()
    t[t < 1e-13] = 0.0
    X, D = capped_pair(x[:n], d[:n], t)
    Z, Fcap = capped_pair(z[:n], f[:n], t)
    Y, E = y[:n], e[:n]
    r = t / (8 + L)
    check("Si11", r - np.minimum.reduce((X*D, Y*E, Z*Fcap, X*Y*Z, np.sqrt(D*E*Fcap))))
    new = np.zeros((3, n))
    for i in range(n):
        if r[i] == 0:
            counts["zero_coordinates"] += 1
            continue
        counts["positive_coordinates"] += 1
        low = r[i] / np.array([D[i], E[i], Fcap[i]])
        high = np.array([X[i], Y[i], Z[i]])
        check("interval_order", low-high)
        target = math.log(r[i])
        lower = np.log(low)
        delta = np.log(high) - lower
        frac = (target - lower.sum()) / delta.sum() if delta.sum() > 0 else 0
        new[:, i] = np.exp(lower + np.clip(frac, 0, 1) * delta)
    aa, bb, cc = new
    check("target_errors", np.abs(aa * bb * cc - r))
    check("Si1", rho / 6 - np.sum(aa * bb * cc))
    for orig, repl in zip((x, y, z, d, e, f), (aa, bb, cc, bb*cc, cc*aa, aa*bb)):
        check("six_tail_errors", tails(np.sort(repl**2)[::-1]) - tails(orig**2)[:n+1])
        counts["squared_tail_checks"] += n + 1


def main():
    exact = exact_examples()
    rng = np.random.default_rng(SEED)
    # A zero last supply and two positive demands using later columns.
    supply = np.array([4., 3., 2., 1., 0.])
    capped_pair(supply, np.ones(5), L * np.array([5., 4., 1., 0., 0.]))
    counts["standalone_transport"] += 1
    ai, bi, ci = [np.array(m, dtype=float) for m in exact["integer_matrices_ABC"]]
    test_case((ai/27540, bi/18, ci/1530), "rational")
    for n in (1, 4, 5, 13, 17):
        test_case((np.eye(n),) * 3, "identity")
        test_case((np.eye(n), np.zeros((n, n)), np.eye(n)), "zero")
    for p, q, s in ((2, 2, 2), (1, 4, 5), (4, 1, 5), (5, 4, 1), (6, 9, 8),
                    (9, 8, 6), (8, 6, 9), (8, 8, 8), (13, 12, 16), (17, 17, 17)):
        for kind in ("real", "complex", "rank_deficient"):
            def generate(rows, cols):
                arr = rng.standard_normal((rows, cols))
                if kind == "complex":
                    arr = arr + 1j * rng.standard_normal((rows, cols))
                if kind == "rank_deficient":
                    arr[:, max(1, cols // 2):] = 0
                return arr / np.linalg.norm(arr)
            test_case((generate(p, q), generate(q, s), generate(s, p)), kind)
    print(json.dumps({
        "status": "pass", "counts": dict(counts), "seed": SEED, "tolerance": TOL,
        "max_absolute_or_excess": dict(errors), "exact": exact,
        "method": "Fraction arithmetic for Si2-Si4. Numerical checks use 12-point "
                  "Gauss-Legendre quadrature per active interval in log(a)."
    }, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
