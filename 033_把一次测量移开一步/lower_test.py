"""Contraction examples with several distinct tail ranks.

The dense cases use a single global shift.  It does not reset at a block
boundary.  The large certificates only use rational parameter inequalities
and a decimal exponent for t, never a dense matrix or a floating value of t.
"""
from collections import Counter
from decimal import Decimal as Dec, localcontext
from fractions import Fraction as F
from math import isqrt, lcm, sqrt
import json

import numpy as np


SEED, TOL = 30123093, 1.e-8
counts, errors = Counter(), {}
rng = np.random.default_rng(SEED)


def upper(label, value, bound):
    err = float(np.max(np.asarray(value) - np.asarray(bound)))
    if not np.isfinite(err) or err > TOL:
        raise AssertionError((label, err))
    errors[label] = max(errors.get(label, 0.), err)
    counts["comparisons"] += 1


def same(label, x, y):
    upper(label, np.abs(np.asarray(x) - np.asarray(y)), 0.)


def exact(label, condition):
    if not condition:
        raise AssertionError(label)
    counts[label] += 1


def segment(a, i, d):
    out = a[i]
    for step in range(1, d):
        out = out @ a[(i + step) % len(a)]
    return out


def sv(a):
    return np.linalg.svd(a, compute_uv=False)


def diagonal_checks(k, d, starts, n, ranks, delta, x):
    # Divide all traces and budgets by the common t.  In the actual example
    # the factor at starts[0] is further multiplied by t.  This factor lies
    # in every selected segment, so the same normalization works for all.
    caps = (1. - delta) * np.sqrt(n - ranks) / (x - 1.)
    crude = np.sqrt(ranks[0] / n)
    crude += (1. - delta) * (np.sqrt(ranks[1:] / n) @ (1. / (x[:-1] - 1.))
                             + 1. / (x[-1] - 1.))
    bounds = np.sqrt(np.r_[n, caps ** 2] * np.r_[ranks, n])
    upper("crude_partition_cost", bounds.sum(), n * crude)
    for _ in range(8):
        a = rng.uniform(.55, 1., (k, n)) * rng.choice([-1., 1.], (k, n))
        b = np.abs(np.stack([segment_diagonal(a, j, d) for j in starts]))
        scale = min(1., sqrt(n) / np.linalg.norm(b[0]),
                    *(E / np.linalg.norm(np.sort(row)[:-m])
                      for row, E, m in zip(b[1:], caps, ranks)))
        a[starts[0]] *= scale
        b *= scale
        full = np.abs(np.prod(a, axis=0))
        upper("diagonal_individual_norm", np.abs(a), 1.)
        upper("diagonal_total", np.linalg.norm(b[0]), sqrt(n))
        upper("diagonal_dominated", full, b)
        assigned = np.zeros(n, dtype=bool)
        for j, m in enumerate(ranks):
            order = np.argsort(-b[j + 1])
            upper("diagonal_tail", np.linalg.norm(b[j + 1, order[m:]]), caps[j])
            group = order[:m][~assigned[order[:m]]]
            upper("partition_layer", full[group].sum(), bounds[j])
            if j and np.any(~np.isin(np.flatnonzero(assigned), order[:m])):
                counts["nonnested_heads"] += 1
            assigned[order[:m]] = True
        upper("partition_remainder", full[~assigned].sum(), bounds[-1])
        upper("diagonal_partition", full.sum(), bounds.sum())
        counts["signed_diagonals"] += 1


def segment_diagonal(a, i, d):
    return np.prod(a[(np.arange(d) + i) % len(a)], axis=0)


def dense(ell, pad, multiple, lengths, delta, x):
    h = len(lengths) + 1
    k, n = h * (ell + 1) + pad, multiple * lcm(*lengths)
    d = k - ell
    exact("valid_geometry", h == k // (ell + 1) and 2 * d >= k + 2)
    exact("common_multiple", all(n % r == 0 for r in lengths))
    starts = [j * (ell + 1) + ell for j in range(h)]
    indices = np.arange(n)
    eye = np.eye(n)
    U = (1. - delta) * np.triu(delta ** np.maximum(indices[None, :] - indices[:, None], 0))
    x = np.asarray(x, float)
    ranks = n // np.array(lengths)
    exact("strict_rank_order", np.all(np.diff(ranks) > 0))
    Q = [np.ones(n)]
    t = 1.
    for r, rate in zip(lengths, x / delta):
        q = t * rate ** (indices % r - (r - 1))
        bottom = t * rate ** (1 - r)
        upper("nested_diagonal", q / Q[-1], 1.)
        same("block_bottom", q[::r] / bottom, 1.)
        same("block_top", q[r - 1::r] / t, 1.)
        Q.append(q)
        t = bottom
    a = [eye] * k
    for j in range(h - 1):
        a[starts[j]] = np.diag(Q[j + 1] / Q[j])
    a[starts[-1]] = (t / Q[-1])[:, None] * U
    upper("step_contractions", np.linalg.svd(np.stack(a), compute_uv=False)[:, 0], 1.)
    counts["steps"] += k
    for j in range(k):
        upper("all_segment_contractions", sv(segment(a, j, d))[0], 1.)
        same("cyclic_trace_relative", np.trace(segment(a, j, k)) / (n * t * (1. - delta)), 1.)
        counts["all_starts"] += 1
    # Vary one interface, keeping t and all other Q's fixed.  Neighboring
    # factors change inversely.  Only one of the h selected products changes.
    for j in range(1, h):
        change = np.sqrt(Q[j - 1] / Q[j])
        b = a.copy()
        b[starts[j - 1]] = a[starts[j - 1]] * change[None, :]
        b[starts[j]] = a[starts[j]] / change[:, None]
        for i, start in enumerate(starts):
            original = segment(a, start, d)
            changed = segment(b, start, d)
            diff = np.linalg.norm(changed - original) / np.linalg.norm(original)
            if i == j:
                exact("perturbed_segment_changes", diff > 1.e-5)
            else:
                upper("other_segments_unchanged", diff, 0.)
                counts["other_segments"] += 1
    for j, start in enumerate(starts):
        used = {(start + offset) % k for offset in range(d)}
        exact("omitted_identity_gap", set(range(k)) - used == set(range(start - ell, start)))
        exact("all_active_included", set(starts) <= used)
        measured = segment(a, start, d)
        target = t * U * Q[j][None, :] / Q[j][:, None]
        upper("isolated_similarity", np.linalg.norm(measured - target) / np.linalg.norm(target), 0.)
        if j == 0:
            upper("flat_segment", np.linalg.norm(measured) / (sqrt(n) * t), 1.)
            continue
        r, rate, m = lengths[j - 1], x[j - 1], ranks[j - 1]
        weights = delta * Q[j][1:] / Q[j][:-1]
        interior = indices[1:] % r != 0
        same("within_block_weight", weights[interior] / rate, 1.)
        if m > 1:
            same("cross_block_weight", weights[~interior] / (delta * (delta / rate) ** (r - 1)), 1.)
            counts["nonzero_crossings"] += int((~interior).sum())
        inverse = eye - np.diag(weights, 1)
        normalized = measured / (t * (1. - delta))
        upper("relative_inverse", np.linalg.norm(inverse @ normalized - eye) /
              max(1., np.linalg.norm(normalized)), 0.)
        keep = indices % r != 0
        upper("inverse_restricted", rate - 1., sv(inverse[:, keep])[-1])
        singular = sv(normalized)
        upper("singular_tail_start", singular[m] * (rate - 1.), 1.)
        upper("frobenius_tail", np.linalg.norm(singular[m:]) * (rate - 1.) / sqrt(n - m), 1.)
        counts["special_segments"] += 1
    diagonal_checks(k, d, starts, n, ranks, delta, x)
    counts["dense_cases"] += 1
    counts["dense_h_" + str(h)] += 1


def sqrt_up(x, places=24):
    scale = 10 ** places
    a = isqrt(x.numerator * scale ** 2 // x.denominator)
    z = F(a + 1, scale)
    if not (z * z >= x and F(a, scale) ** 2 <= x):
        raise AssertionError("square root enclosure")
    return z


def certificate(n, lengths, delta_power, ratio_powers, claim):
    """Exact lower certificate for s_j=x_j/delta=10^p, t=10^(-exponent)."""
    h = len(lengths) + 1
    m = [n // r for r in lengths]
    delta = F(1, 10 ** delta_power)
    x = [10 ** (p - delta_power) for p in ratio_powers]
    exact("rational_parameters", len(x) == len(lengths) and all(n % r == 0 for r in lengths)
          and all(r > 1 for r in lengths) and all(a < b for a, b in zip(m, m[1:]))
          and all(z > 1 for z in x))
    exponent = sum(p * (r - 1) for p, r in zip(ratio_powers, lengths))
    # Crude Cauchy certificate. Replacing all square roots by upper endpoints
    # makes the denominator larger and the claimed lower bound conservative.
    denominator = sqrt_up(F(1, lengths[0])) / (1 - delta)
    for rate, next_length in zip(x, lengths[1:] + (1,)):
        denominator += sqrt_up(F(1, next_length)) / (rate - 1)
    exact("ratio_certificates", F(claim) * denominator < 1)
    exact("dimension_ceiling", F(claim) ** 2 < lengths[0])
    return dict(k=2 * h, d=2 * h - 1, h=h, n=n, block_lengths=list(lengths),
                ranks=m, delta=str(delta), x=x, s_log10=list(ratio_powers),
                t_log10=-exponent, trace_over_t=str(n * (1 - delta)),
                ratio_strictly_above=claim)


def asymptotic_parameters(power):
    """h=3, B=10^power. Realize a prescribed width by enlarging x_j.

    This checks scalar scales only. It never evaluates exp(-B).
    """
    with localcontext() as ctx:
        ctx.prec = 75
        B = Dec(10) ** power
        L1, L2 = B.ln(), B.ln().ln()
        delta = 1 / L2
        scale = B + (1 - delta).ln()
        weights = (1 - 1 / L2.sqrt(), 1 / L2.sqrt())
        widths = [scale * w for w in weights]
        target = [1 + L1.sqrt(), 1 + B.sqrt()]
        # Round down with a guard much larger than the Decimal rounding unit.
        lengths = [int(width / (x0 / delta).ln() * (1 - Dec("1e-50")))
                   for width, x0 in zip(widths, target)]
        if not (lengths[0] > lengths[1] >= 2):
            raise AssertionError("the asymptotic range was not reached")
        x = [delta * (width / (r - 1)).exp() for width, r in zip(widths, lengths)]
        exact("rate_monotonicity", all(a >= b for a, b in zip(x, target)))
        same("width_sum", float(sum(widths) / scale), 1.)
        same("signal_log_ratio", float((sum(widths) - (1 - delta).ln()) / B), 1.)
        for width, r, value in zip(widths, lengths, x):
            same("realized_width", float((r - 1) * (value / delta).ln() / width), 1.)
        r1, r2 = map(Dec, lengths)
        cost = (1 / ((1 - delta) * r1.sqrt()) + 1 / ((x[0] - 1) * r2.sqrt())
                + 1 / (x[1] - 1))
        counts["decimal_scale_cases"] += 1
        return dict(B_log10=power, log10_n_approx=format((r1 * r2).log10(), ".15f"),
                    ratio_log10_approx=format(-cost.log10(), ".15f"),
                    fraction_of_leading_scale_approx=float(1 / (cost * (2 * B / L2).sqrt())))


if __name__ == "__main__":
    cases = [
        (1, 0, 1, (4, 2), .5, (2, 3)),
        (1, 1, 2, (5, 3), 1. / 3., (2, 4)),
        (2, 2, 1, (6, 4), .4, (2, 3)),
        (3, 1, 3, (3, 2), .25, (2, 5)),
        (1, 0, 1, (4, 3, 2), .5, (2, 3, 4)),
        (2, 2, 2, (5, 4, 2), .4, (2, 3, 5)),
        (1, 1, 1, (5, 4, 3, 2), .5, (2, 3, 4, 5)),
    ]
    for case in cases:
        dense(*case)
    if not (counts["nonnested_heads"] and counts["nonzero_crossings"]):
        raise AssertionError("missing overlap tests")
    certificates = [
        certificate(50, (50, 2), 1, (3, 4), "6.05"),
        certificate(1000, (1000, 100), 8, (16, 17), "31.622774"),
        certificate(10 ** 12, (10 ** 12, 10 ** 10, 10 ** 8), 9,
                    (20, 22, 24), "999999.99"),
    ]
    scales = [asymptotic_parameters(t) for t in (64, 512, 2048)]
    print(json.dumps(dict(status="pass", seed=SEED, tolerance=TOL, counts=counts,
                          max_absolute_or_excess=errors, rational_certificates=certificates,
                          scalar_scales_only=scales), sort_keys=True, indent=2, allow_nan=False))
