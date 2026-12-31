"""Finite algebra for equal-length segments with contractive single steps.

The large-ratio tests use abstract feasible majorization data, not purported
extremizing matrix products. The final decimal bounds use rational intervals.
"""
from collections import Counter
from fractions import Fraction as Fr
import json
import math

import numpy as np


SEED = 2026123021
TOL = 1.e-8
counts, errors = Counter(), {}
rng = np.random.default_rng(SEED)


def upper(name, value, bound):
    z = float(np.max(np.asarray(value) - np.asarray(bound)))
    if not np.isfinite(z) or z > TOL:
        raise AssertionError((name, z))
    errors[name] = max(errors.get(name, 0.), z)
    counts["comparisons"] += 1


def same(name, a, b):
    upper(name, np.abs(np.asarray(a) - np.asarray(b)), 0.)


def envelope(log_ratio):
    """f_v(x)/v as a function of log(x/v), including x=0."""
    t = np.asarray(log_ratio)
    return np.exp(np.minimum(t, 0.)) + np.maximum(t, 0.)


def scalar_checks():
    same("value_at_join", math.exp(0.), 1. + 0.)
    same("derivative_at_join", math.exp(0.), 1.)
    same("zero_extension", envelope(-np.inf), 0.)
    ratios = np.r_[[4., 4.01, 5., 10., 16., 100.],
                   np.exp(rng.uniform(math.log(4), math.log(300), 24))]
    for R in ratios:
        L = math.log(R)
        knots = np.array([1. / R, 1. / (2. * L), 1., R])
        y = np.r_[0., knots, np.nextafter(knots, 0.),
                  np.nextafter(knots, np.inf), np.geomspace(1.e-12, R * 10., 251)]
        log_arg = np.full_like(y, -np.inf)
        np.log(R * y, out=log_arg, where=y > 0.)
        h = envelope(log_arg)
        small = y <= 1. / R
        same("linear_piece", h[small], R * y[small])
        same("log_piece", h[~small], 1. + log_arg[~small])
        upper("linear_slope", 1. + 2. * L, R)
        upper("quadratic_minorant", (1. + 2. * L) * y - L * y ** 2, h)
        same("tangency", (1. + 2. * L) - L, envelope(L))
        for q in np.r_[[1., 1.2, 1.5, 1.9, 2.], rng.uniform(1., 2., 5)]:
            # Large negative minorants are harmless. Compare after dividing
            # by 1+y^2 to avoid magnifying rounding at the endpoint y=R.
            rhs = (1. + 2. * L) * y - L * R ** (2. - q) * y ** q
            upper("moment_minorant", rhs / (1. + y ** 2), h / (1. + y ** 2))
            upper("large_y_sign", rhs[y >= R], 0.)
            counts["scalar_points"] += len(y)
            counts["ratio_exponent_pairs"] += 1
        t, s = rng.uniform(-24., 24., size=(2, 80))
        w = rng.random(len(s))
        upper("convex_in_log", envelope(w * t + (1. - w) * s),
              w * envelope(t) + (1. - w) * envelope(s))
        counts["convexity_points"] += len(s)


def matrix_checks():
    # Unit-norm caps on the individual factors. The dual weights below mix
    # the uniform cover with one observed segment. No LP optimality assumed.
    for k in range(2, 15):
        for d in range((k + 1) // 2, k):
            n = 3 + (k + d) % 5
            m = 1 + (2 * k + d) % n
            A = []
            for _ in range(k):
                U = np.linalg.qr(rng.normal(size=(n, n)))[0]
                V = np.linalg.qr(rng.normal(size=(n, n)))[0]
                A.append((U * rng.uniform(.79, 1., n)) @ V.T)
            def segment(start, length):
                M = np.eye(n)
                for step in range(length):
                    M = M @ A[(start + step) % k]
                return M
            T = segment(0, k)
            z = np.sort(np.abs(np.linalg.eigvals(T)))[::-1]
            b = np.array([np.linalg.svd(segment(i, d), compute_uv=False)
                          for i in range(k)])
            L = np.linalg.norm(b, axis=1)
            upper("segment_contraction", b, 1.)
            upper("absolute_trace", abs(np.trace(T)), z.sum())
            same("rank_m_tail", np.sum(b[:, m:] ** 2, axis=1) + np.sum(
                 b[:, :m] ** 2, axis=1), L ** 2)
            # For each individual segment compare log-convex sums with
            # the measured singular tail. No claim that the tail equals D.
            upper("single_segment_prefix", np.cumsum(np.log(z)),
                  np.cumsum(np.log(b), axis=1))
            for v in (.06, .4, .85):
                top = m * envelope(-math.log(v))
                actual = np.sum(envelope(np.log(b / v)), axis=1)
                upper("segment_envelope", envelope(np.log(z / v)).sum(), actual)
                upper("segment_tail_cap", actual, top + np.sum(b[:, m:], axis=1) / v)
                counts["individual_segment_sums"] += k
            for t in (0., .38, 1.):
                lam = np.full(k, t / d)
                lam[(k + d) % k] += 1. - t
                load = sum(np.roll(lam, j) for j in range(d))
                upper("packing", load, 1.)
                q = 2. / lam.sum()
                upper("q_range", [1., q], [q, 2.])
                profile = np.exp(lam @ np.log(b))
                upper("prefix_log", np.cumsum(np.log(z)), np.cumsum(np.log(profile)))
                upper("moment_from_prefix", np.sum(z ** q), np.sum(profile ** q))
                upper("holder", np.sum(profile ** q), np.exp(q * (lam @ np.log(L))))
                counts["packings"] += 1
            # Separate tight example. Every step equals c on the first m
            # coordinates and zero elsewhere. All measured m-tails vanish.
            c = rng.uniform(.7, .99)
            q = 2. * d / k
            D = m * c ** k
            stage = np.r_[np.full(m, c ** d), np.zeros(n - m)]
            same("equal_support_tail", np.sum(stage[m:] ** 2), 0.)
            same("uniform_support", D,
                 m ** (1. - 1. / q) * np.linalg.norm(stage) ** (k / d))
            same("tight_moment", m * (c ** k) ** q, D ** q / m ** (q - 1.))
            counts["matrix_cases"] += 1
            counts["half_length"] += int(2 * d == k)


def check_sum(R, q, m, log_y, weights):
    """Repeated runs allow log(m/V) much larger than the float exponent range.

    y=z/u, u=D/(mR), v=D/(mR^2). The witness s/v is constant on the head
    and on the tail. Check each endpoint where either input changes slope.
    """
    L = math.log(R)
    n = int(weights.sum())
    y = np.exp(log_y)
    same("sum_scaling", (weights @ y) / (m * R ** 2), 1.)
    upper("scaled_moment", (weights @ y ** q) / (m * R ** q), 1.)
    log_zv = L + log_y
    stops = np.cumsum(weights)
    if not (n > m and np.all(np.diff(log_zv) <= 0.) and np.all(weights > 0)):
        raise AssertionError("invalid run lengths or ordering")
    prefix = np.cumsum(weights * log_zv)
    log_tail = math.log(m * R ** 2 / (n - m))
    head = max(log_zv[0], log_tail, 2. * L,
               np.max((prefix - np.maximum(stops - m, 0) * log_tail) / m))
    # head=log(1/v). The two sorted sequences are now scaled by 1/v.
    cuts = np.unique(np.r_[0, m, stops])
    lhs = np.interp(cuts, np.r_[0, stops], np.r_[0., prefix])
    rhs = np.minimum(cuts, m) * head + np.maximum(cuts - m, 0) * log_tail
    upper("weak_log_majorization", lhs / n, rhs / n)
    upper("unit_cap", log_zv, head)
    same("tail_scaled_by_D", (n - m) * np.exp(log_tail) / (m * R ** 2), 1.)
    low = R ** 2 * (1. + L)
    actual = (weights @ envelope(log_zv)) / m
    high = envelope(head) + (n - m) * envelope(log_tail) / m
    upper("summed_minorant", low, actual)
    upper("envelope_majorization", actual, high)
    upper("envelope_top_plus_tail", high, 1. + head + R ** 2)
    upper("log_decay", (R ** 2 - 3.) * L - 1., head - 3. * L)
    counts["summation_cases"] += 1
    counts["prefix_breakpoints"] += len(cuts)
    counts["underflow_avoided"] += int(head > 745.)


def summation_checks():
    for R in (4, 5, 10, 16, 100):
        for m in (1, 2, 7, 19):
            # Equality in the q=2 moment and the lower envelope estimate.
            check_sum(R, 2., m, np.array([0.]), np.array([m * R ** 2]))
            counts["uniform_abstract_cases"] += 1
            # Perturb the first moment into unequal sorted runs, retaining
            # slack in the q-th moment. No triangular matrix realization
            # of these abstract sequences is assumed.
            for q in (1.5, 1.75, 2.):
                n = math.ceil(4. * m * R ** (q / (q - 1.)))
                w = np.diff(np.linspace(0, n, 8, dtype=np.int64))
                raw = np.sort(rng.uniform(.8, 1.2, len(w)))[::-1]
                y = raw * (m * R ** 2 / (w @ raw))
                check_sum(R, q, m, np.log(y), w)
                counts["unequal_abstract_cases"] += 1


def ln_bounds(integer):
    # Rational enclosure via log(x)=2 atanh((x-1)/(x+1)), 1 <= x <= 2.
    def reduced(x):
        u = (x - 1) / (x + 1)
        terms = 48
        low = 2 * sum(u ** (2 * j + 1) / (2 * j + 1) for j in range(terms))
        rem = 2 * u ** (2 * terms + 1) / ((2 * terms + 1) * (1 - u * u))
        return low, low + rem
    k = integer.bit_length() - 1
    a, b = reduced(Fr(2))
    x, y = reduced(Fr(integer, 2 ** k))
    return k * a + x, k * b + y


def decimal_thresholds():
    lo10, hi10 = ln_bounds(10)
    result = {}
    for R in (4, 10, 16, 100):
        lo, hi = ln_bounds(R)
        low = ((R ** 2 - 3) * lo - 1) / hi10
        high = ((R ** 2 - 3) * hi - 1) / lo10
        scale = 10 ** 18
        floor = math.floor(low * scale)
        if not 0 < low < high or floor != math.floor(high * scale):
            raise AssertionError("rational enclosure did not certify all digits")
        rounded = Fr(floor, scale)
        if not rounded <= low < high < rounded + Fr(1, scale):
            raise AssertionError("lower decimal endpoint")
        same("base10_check", float(rounded),
             ((R ** 2 - 3) * math.log(R) - 1.) / math.log(10.))
        result[str(R)] = f"{floor // scale}.{floor % scale:018d}"
        counts["rational_decimal_bounds"] += 1
    return result


if __name__ == "__main__":
    scalar_checks()
    matrix_checks()
    summation_checks()
    bounds = decimal_thresholds()
    print(json.dumps(dict(status="pass", seed=SEED, tolerance=TOL, counts=counts,
                          max_absolute_or_excess=errors,
                          lower_log10_m_over_V_rounded_down=bounds), indent=2))
