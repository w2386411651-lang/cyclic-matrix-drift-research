"""Small synthetic checks of Pa1-Pa12. No external solver or data."""
from collections import Counter
from itertools import combinations_with_replacement, product
import json

import numpy as np


SEED = 2026123011
TOL = 1.e-8
rng = np.random.default_rng(SEED)
counts, errors = Counter(), {}
peak_grid = 0


def upper(key, value, bound):
    excess = float(np.max(np.asarray(value) - np.asarray(bound)))
    if not np.isfinite(excess) or excess > TOL:
        raise AssertionError((key, excess))
    errors[key] = max(errors.get(key, 0.), excess)
    counts["comparisons"] += 1


def same(key, a, b):
    upper(key, np.abs(np.asarray(a) - np.asarray(b)), 0.)


def tails(x):
    return np.cumsum(np.asarray(x)[::-1])[::-1]


def weights(u):
    return u - np.r_[u[1:], 0.]


def phi(a, beta, gamma):
    """Pa9, for strictly positive prices on the two-dimensional grid."""
    w = (1. + np.sqrt(1. + 32. * beta * gamma)) / (16. * gamma)
    d = np.maximum(w - beta, 0.) / a
    return a * d ** 3 / (8. * w ** 2)


def critical(a, beta, gamma):
    # Compute the positive stationary point by bisection, independently
    # of the closed formula for w in phi().
    def slope(d):
        return (a * d + 2. * beta) / (8. * (a * d + beta) ** 2) - gamma
    if slope(0.) <= 0.:
        return 0., 0.
    low, high = 0., 1.
    while slope(high) > 0.:
        high *= 2.
    for _ in range(75):
        mid = (low + high) / 2.
        if slope(mid) > 0.:
            low = mid
        else:
            high = mid
    d = (low + high) / 2.
    return d / (2. * (a * d + beta)), d


def linear_cost(u, beta):
    # Use increments of prices instead of increments of budgets.
    return float(np.dot(u, np.diff(np.r_[0., beta])))


def dual(a, u, v, lengths, beta, gamma):
    return (a + linear_cost(u, beta) + linear_cost(v, gamma)
            + float(lengths @ phi(a, beta, gamma)))


def dp(a, u, v, lengths, z):
    """The two prefix passes compute all rectangular minima in Pa11."""
    costs = phi(a, z[:, None], z[None, :])
    d = np.zeros_like(costs)
    for du, dv, length in zip(weights(u), weights(v), lengths):
        np.minimum.accumulate(d, axis=1, out=d)
        np.minimum.accumulate(d, axis=0, out=d)
        d += length * costs
        d += (du * z)[:, None]
        d += (dv * z)[None, :]
    counts["dp_evaluations"] += 1
    return a + float(d.min())


def multiplier_grid(u, v, delta):
    global peak_grid
    total = u[0] + v[0]
    end = max(1., total / u[-1], total / v[-1])
    z = [delta / total]
    while z[-1] < end:
        z.append(z[-1] * (1. + delta))
    peak_grid = max(peak_grid, len(z))
    if len(z) > 800:
        raise AssertionError("test data exceeded the small-grid memory budget")
    return np.array(z)


def round_caps(caps, h, delta):
    levels = [h ** 4]
    while levels[-1] < h ** -2:
        levels.append(levels[-1] * (1. + delta))
    idx = len(levels) - 1
    out = []
    for cap in caps:
        while idx and levels[idx - 1] >= cap:
            idx -= 1
        out.append(levels[idx])
    upper("rounded_not_smaller", caps, out)
    upper("rounded_relative_cost", out, (1. + delta) * caps)
    return np.array(out)


def compress(u, v, h, delta):
    ok = (u >= h ** 2) & (v >= h ** 4)
    N = int(ok.sum())
    if N < len(u):
        counts["truncated_instances"] += 1
    counts["clamped_budgets"] += int(np.count_nonzero(u[:N] > h ** -2))
    U = round_caps(np.minimum(u[:N], h ** -2), h, delta)
    V = round_caps(v[:N], h, delta)
    starts = np.flatnonzero(np.r_[True, (U[1:] != U[:-1]) | (V[1:] != V[:-1])])
    lengths = np.diff(np.r_[starts, N])
    same("block_U", np.repeat(U[starts], lengths), U)
    same("block_V", np.repeat(V[starts], lengths), V)
    counts["retained_coordinates"] += N
    counts["compressed_blocks"] += len(starts)
    return U[starts], V[starts], lengths


def ternary(oracle, lo, hi, delta):
    best = float("inf")
    while hi - lo > delta:
        x, y = (2. * lo + hi) / 3., (lo + 2. * hi) / 3.
        gx, gy = oracle(x), oracle(y)
        best = min(best, gx, gy)
        if gx <= gy:
            hi = y
        else:
            lo = x
        counts["ternary_rounds"] += 1
    return min(best, oracle(hi))


def estimate(U, V, K, epsilon):
    """Small full-grid runs, with at most a few compressed blocks."""
    n = len(U)
    U, V = np.minimum.accumulate(U), np.minimum.accumulate(V)
    R = min(np.sqrt(U[0] * V[0]), np.sqrt(K) * V[0] ** .25)
    if R == 0.:
        counts["zero_cases"] += 1
        return 0.
    delta = epsilon / 16.
    u, v = U * V[0] / R ** 2, V / V[0]
    same("normalization", min(u[0], K * np.sqrt(V[0]) / R ** 2), 1.)
    u, v, lengths = compress(u, v, delta / n, delta)
    z = multiplier_grid(u, v, delta)
    def evaluate(a):
        return dp(a, u, v, lengths, z)
    counts["full_grid_cases"] += 1
    return float(R * ternary(evaluate, delta, 2. * n, delta))


def verify_known(U, V, K, optimum, epsilon=1.):
    value = estimate(np.asarray(U, float), np.asarray(V, float), K, epsilon)
    delta = epsilon / 16.
    upper("Pa2_lower", value / (1. + 7. * delta), optimum)
    upper("Pa2_upper", optimum, value / (1. - delta))
    upper("relative_guarantee", abs(value - optimum), epsilon * optimum)
    counts["known_values"] += 1


def test_scalar():
    for trial in range(200):
        prices = rng.uniform(.14, 1.15, size=(2, 3))
        a, b, c = prices[0]
        if trial % 10 == 0:
            c = .25 / b
            prices[0, 2] = c
        s, d = critical(a, b, c)
        value = phi(a, b, c)
        same("stationary_value", value, s * d - a * s ** 2 * d - b * s ** 2 - c * d ** 2)
        ss, dd = rng.uniform(0., 2., 2)
        upper("scalar_upper", ss * dd - a * ss ** 2 * dd - b * ss ** 2 - c * dd ** 2, value)
        upper("price_monotone", phi(*(prices[0] + .01)), value)
        t = rng.random()
        upper("dual_convexity", phi(*(t * prices[0] + (1. - t) * prices[1])),
              t * value + (1. - t) * phi(*prices[1]))
        x, y = rng.uniform(.1, 3., (2, 2))
        if trial % 11 == 0:
            x[0] = y[0] = 0.
        for alpha in (.5, 1.):
            def cost(z, w):
                return 0. if z == w == 0. else z ** 2 / w ** alpha
            avg = np.array([t, 1. - t])
            upper("primal_convexity", cost(avg @ x, avg @ y),
                  t * cost(x[0], y[0]) + (1. - t) * cost(x[1], y[1]))
        counts["scalar_cases"] += 1
        counts["positive_stationary"] += int(d > 1.e-12)


def test_discrete():
    for b, levels in product((1, 2, 3, 4), (2, 3, 4)):
        lengths = rng.integers(1, 5, b)
        u, v = tails(rng.uniform(.2, 2., b)), tails(rng.uniform(.2, 2., b))
        z = np.geomspace(.11, 1.8, levels)
        a = rng.uniform(.3, 1.4)
        chains = [np.array(c) for c in combinations_with_replacement(z, b)]
        brute = min(dual(a, u, v, lengths, beta, gamma)
                    for beta, gamma in product(chains, repeat=2))
        same("dp_exhaustive", dp(a, u, v, lengths, z), brute)
        counts["chain_pairs_enumerated"] += len(chains) ** 2
        counts["exhaustive_tables"] += 1


def test_exact_pairs():
    # Positive multipliers and tight primal budgets certify the optimum by
    # equality of the primal and dual values. Build d by numerical bisection.
    for n in (2, 3, 4):
        for trial in range(3):
            a = rng.uniform(.5, .9)
            beta = np.sort(rng.uniform(.15, .29, n))
            gamma = np.sort(rng.uniform(.28, .43, n))
            s, d = np.array([critical(a, b, c) for b, c in zip(beta, gamma)]).T
            u, v = tails(s ** 2), tails(d ** 2)
            K = (s ** 2) @ d
            exact = float(s @ d)
            lengths = np.ones(n)
            same("primal_dual_equality", exact,
                 dual(a, u, v, lengths, beta, gamma) + a * (K - 1.))
            second = np.diag(1.3 * np.sqrt(d))
            third = np.diag(np.sqrt(d) / 1.3)
            first = np.diag(s)
            same("trace_attained", np.trace(first @ second @ third), exact)
            same("product_attained", np.linalg.norm(first @ second)
                 * np.linalg.norm(third @ first), K)
            # Map the tight budgets and prices into Pa5 units.
            R = np.sqrt(K) * v[0] ** .25
            na, nb, ng = a * R / np.sqrt(v[0]), beta * R / v[0], gamma * v[0] / R
            U, V = u * v[0] / R ** 2, v / v[0]
            same("scaled_equality", dual(na, U, V, lengths, nb, ng), exact / R)
            delta = 1. / 16.
            z = multiplier_grid(U, V, delta)
            rounded = dual(na, U, V, lengths, z[np.searchsorted(z, nb)],
                           z[np.searchsorted(z, ng)])
            discrete = dp(na, U, V, lengths, z)
            upper("grid_lower", exact / R, discrete)
            upper("grid_candidate", discrete, rounded)
            upper("grid_error", rounded, (1. + delta) * exact / R + delta)
            verify_known(u, v, K, exact)
            counts["tight_dual_cases"] += 1


def test_budget_reduction():
    for n in (3, 7, 15, 30):
        for trial in range(8):
            delta = 1. / 16.
            h = delta / n
            d = np.sort(rng.uniform(.01, .95, n))[::-1]
            d[-1] = h ** 2 / 2.
            d[:-1] *= np.sqrt((1. - d[-1] ** 2) / (d[:-1] @ d[:-1]))
            s = rng.uniform(.05, .75, n)
            s /= np.sqrt((s ** 2) @ d)
            u, v = tails(s ** 2), tails(d ** 2)
            u[0] = max(u[0], 2. * h ** -2)
            if trial % 2:
                v[-1] = h ** 4 * 2.
            U, V, lengths = compress(u, v, h, delta)
            keep = np.arange(n) < lengths.sum()
            keep &= d >= h ** 2
            upper("discard_cost", (s * d)[~keep].sum(), delta)
            sn, dn = np.where(keep, s, 0.), np.where(keep, d, 0.)
            size = int(lengths.sum())
            upper("resource_cap", tails(sn ** 2), np.minimum(u, h ** -2))
            upper("compressed_A", tails(sn ** 2)[:size], np.repeat(U, lengths))
            upper("compressed_B", tails(dn ** 2)[:size], np.repeat(V, lengths))
            # Restore the rounded caps by scaling *any* admissible tails.
            upper("restore_A", np.repeat(U, lengths) / (1. + delta), u[:size])
            upper("restore_B", np.repeat(V, lengths) / (1. + delta), v[:size])
            counts["budget_cases"] += 1


def test_oracle_errors():
    delta = 1. / 16.
    for wrong_side in ("left", "right"):
        target = .1 if wrong_side == "left" else .9
        first_x, first_y = (2. * delta + 1.) / 3., (delta + 2.) / 3.
        def noisy(a):
            # Force the true minimizer out in the very first round.
            value = 1. + abs(a - target) / 10.
            bad = a == (first_x if wrong_side == "left" else first_y)
            return value * (1. + delta) + delta if bad else value
        if wrong_side == "left":
            assert target < first_x and noisy(first_x) > noisy(first_y)
        else:
            assert target > first_y and noisy(first_x) <= noisy(first_y)
        result = ternary(noisy, delta, 1., delta)
        upper("noisy_lower", 1., result)
        upper("noisy_upper", result, 1. + 7. * delta)
        counts["forced_wrong_branches"] += 1


if __name__ == "__main__":
    test_scalar()
    test_discrete()
    test_budget_reduction()
    test_exact_pairs()
    # Rank one with an inactive product cap, equal singular values, and zeros.
    verify_known([4., 0.], [9., 0.], 20., 6., epsilon=.5)
    for n in (1, 4, 9):
        verify_known([np.sqrt(n)] * n, [1.] * n, 1., n ** .25)
    verify_known([0., 0.], [1., 1.], 1., 0.)
    verify_known([1.], [0.], 1., 0.)
    verify_known([1.], [1.], 0., 0.)
    test_oracle_errors()
    print(json.dumps(dict(status="pass", seed=SEED, tolerance=TOL, counts=counts,
                          max_absolute_or_excess=errors, largest_grid_side=peak_grid,
                          full_run_epsilons=[.5, 1.]), indent=2))
