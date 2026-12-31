"""Finite checks of pooling, clipping and scalar realization on sparse cycles.

Rows are observations indexed by start vertex. Columns are singular-value
positions. The all-unit-step cycle is always present. Abstract spectra and
spectra from actual noncommuting contraction products are counted separately.
"""
from collections import Counter
import json

import numpy as np


SEED, TOL = 2026123078, 1e-8
counts, errors = Counter(), {}
diagnostics = {"largest_raw_entry": 0.0, "smallest_S_over_Z": float("inf"),
               "smallest_output_over_gamma_Z": float("inf"),
               "fixed_smallest_output_over_Z": float("inf"),
               "adaptive_smallest_output_over_Z": float("inf")}


def upper(key, lhs, rhs):
    z = float(np.max(np.asarray(lhs) - np.asarray(rhs)))
    if not np.isfinite(z) or z > TOL:
        raise AssertionError((key, z))
    errors[key] = max(errors.get(key, 0.0), z)
    counts["comparisons"] += 1


def same(key, lhs, rhs):
    upper(key, np.abs(np.asarray(lhs)-np.asarray(rhs)), 0.0)


def circuits(k, d, measured):
    """Incidence rows of simple cycles, divided by their winding numbers."""
    rows = []
    winds = []

    def visit(root, i, seen, distance, arc_mask):
        for step in ((1, d) if measured[i] else (1,)):
            j = (i+step) % k
            mask = arc_mask | ((1 << i) if step == d else 0)
            if j == root:
                rows.append([(mask >> a) & 1 for a in range(k)])
                winds.append((distance+step)//k)
            elif j > root and not (seen & (1 << j)):
                visit(root, j, seen | (1 << j), distance+step, mask)

    for root in range(k):
        visit(root, root, 1 << root, 0, 0)
    incidence = np.asarray(rows, dtype=float)
    p, w = incidence.sum(axis=1), np.asarray(winds)
    counts["simple_cycles"] += len(p)
    counts["graphs"] += 1
    counts["sparse_graphs"] += int(not measured.all())
    counts["graphs_without_high"] += int(np.all(p < 2*w))
    return incidence/w[:, None], p/(2*w), p < 2*w


def scores(weights, values):
    """Weighted geometric products. Handle positive powers of zero exactly."""
    logs = np.zeros_like(values)
    np.log(values, where=values > 0, out=logs)
    result = np.exp(np.einsum("ij,jl->il", weights, logs))
    result[np.einsum("ij,jl->il", weights, values == 0) > 0] = 0.0
    return result


def tails(values):
    """Column s gives the sum of squares strictly after position s."""
    suffix = np.cumsum(values[:, ::-1]**2, axis=1)[:, ::-1]
    return np.column_stack((suffix, np.zeros(len(values))))


def realize(d, measured, caps, target, original_tails):
    """Find actual diagonal factors independently by shortest-path relaxation.

    For a target T>0, potentials u enforce
    u[j]-u[i] <= log(cap) - [j<i] log(T). Zero targets use zero factors.
    """
    k, n = caps.shape
    positive = target > 0
    factors = np.zeros_like(caps)
    if np.any(positive):
        log_t = np.log(target[positive])
        u = np.zeros((k, len(log_t)))
        cost = np.full_like(u, np.inf)
        cost[measured] = np.log(caps[measured][:, positive])
        cost[-d:] -= log_t
        for _ in range(k-1):
            unit = np.roll(u, 1, axis=0)
            unit[0] -= log_t
            u = np.minimum(u, np.minimum(unit, np.roll(u+cost, d, axis=0)))
        steps = np.roll(u, -1, axis=0)-u
        steps[-1] += log_t
        factors[:, positive] = np.exp(steps)
    upper("realized_step_caps", factors, 1.0)
    same("realized_full_product", factors.prod(axis=0), target)
    if measured.any():
        indices = (np.flatnonzero(measured)[:, None] + np.arange(d)) % k
        observed = factors[indices].prod(axis=1)
        upper("realized_segment_caps", observed, caps[measured])
        sorted_values = np.sort(observed, axis=1)[:, ::-1]
        upper("realized_all_tails", tails(sorted_values), original_tails[measured])
        counts["realized_tail_positions"] += int(measured.sum())*(n+1)
    counts["diagonal_realizations"] += 1


def strengthened(d, measured, graph, sigma, e2, z, v, r, adaptive):
    """Two variants with bounds independent of k. Both use the same cutoff r."""
    weights, alpha, low = graph
    tag = "adaptive_" if adaptive else "fixed_"
    raw = np.zeros_like(sigma)
    n = len(v)
    if r == 1:
        m = 1
        raw[:, 0] = np.sqrt(e2[:, 0])
    elif not adaptive:
        # Fixed gamma, half head. The pool still contains the entire r-1 tail.
        m = (r+1)//2
        gamma = 1/6
        mass = v[:m].sum()
        upper("fixed_head_mass", 1/8, mass/z)
        q = (1-gamma)/m + gamma*v[:m]/mass
        upper("fixed_high_base", 1.0, (1-gamma)*q*r)
        raw[:, :m] = np.sqrt(gamma*sigma[:, :m]**2 + (1-gamma)*q*e2[:, m-1:m])
    else:
        # For r >= 3, keep the m leading values intact. Redistribute only
        # positions r,...,n, which are disjoint from the retained head.
        m = (r+2)//2
        upper("adaptive_plus_one_mass", 0.5, v[:r+1].sum()/z)
        upper("adaptive_head_mass", 0.25, v[:m].sum()/z)
        surplus = np.maximum(v[:m] - z/(2*r), 0)
        shares = surplus/surplus.sum() if surplus.sum() else np.full(m, 1/m)
        q = 1/r + (1-m/r)*shares
        keep = min(m, r-1)
        raw[:, :m] = q*e2[:, r-1:r]
        raw[:, :keep] += sigma[:, :keep]**2
        raw[:, :m] = np.sqrt(raw[:, :m])
        # When r=2 the second coordinate comes from half of the tail alone.
        counts["adaptive_r_two"] += int(r == 2)
        same("adaptive_share_sum", q.sum(), 1.0)
        upper("adaptive_floor", 1.0, q*r)
    raw[~measured] = sigma[~measured]
    if n > 1:
        upper(tag+"descending", raw[:, 1:], raw[:, :-1])
    upper(tag+"raw_tails", tails(raw), e2)
    caps = np.minimum(raw, 1.0)
    upper(tag+"clipped_tails", tails(caps), e2)
    pre = scores(weights, raw)
    post = scores(weights, caps)
    target = post.min(axis=0)
    same(tag+"minimum_clipping", pre.min(axis=0), target)
    if r == 1:
        upper(tag+"rank_one", 0.25, target[0]/z)
    else:
        low_floor = v[:m].copy()
        high_floor = q*z/2
        if adaptive:
            if r == 2:
                low_floor[1] /= 2
        else:
            low_floor *= gamma
            high_floor *= 1-gamma
        upper(tag+"low_floor", low_floor, pre[low, :m])
        if np.any(~low):
            upper(tag+"high_floor", high_floor, pre[~low, :m])
        upper(tag+"floor_sum", 1/4 if adaptive else 1/48,
              np.minimum(low_floor, high_floor).sum()/z)
    ratio = float(target.sum()/z)
    upper(tag+"output", 1/4 if adaptive else 1/48, ratio)
    key = tag+"smallest_output_over_Z"
    diagnostics[key] = min(diagnostics[key], ratio)
    realize(d, measured, caps, target, e2)
    counts[tag+"clipped_inputs"] += int(np.any(raw > 1+1e-12))
    counts[tag+"constructions"] += 1


def test(d, measured, graph, sigma, label):
    k, n = sigma.shape
    counts["input_"+label] += 1
    counts["inputs"] += 1
    upper("original_caps", sigma, 1.0)
    upper("nonnegative_input", 0.0, sigma)
    if n > 1:
        upper("descending_input", sigma[:, 1:], sigma[:, :-1])
    weights, alpha, low = graph
    c = scores(weights, sigma)
    v = c[low].min(axis=0)
    high = c[~low]
    z = np.minimum(v, high).sum(axis=1).min() if len(high) else v.sum()
    if z == 0:
        same("zero_Z", c.min(axis=0).sum(), 0.0)
        counts["zero_Z"] += 1
        return
    counts["positive_Z"] += 1
    e2 = tails(sigma)
    if len(high):
        bnd = scores(weights[~low], np.sqrt(e2))
        bnd *= np.arange(1, n+2)[None, :]**(1-alpha[~low, None])
        upper("B_at_zero", z, bnd[:, 0])
        upper("B_monotone", bnd[:, 1:], bnd[:, :-1])
        # Check every high cycle and every cut, including 2s >= n.
        suffix = np.column_stack((np.cumsum(high[:, ::-1], axis=1)[:, ::-1],
                                  np.zeros(len(high))))
        upper("all_high_double_cut", suffix[:, np.minimum(2*np.arange(n+1), n)], bnd)
        counts["high_cycle_cut_pairs"] += len(high)*(n+1)
        r = 1+int(np.flatnonzero(np.min(bnd[:, 1:], axis=0) <= z/2)[0])
        upper("cut_threshold", bnd[:, r].min(), z/2)
        upper("previous_threshold", z/2, bnd[:, r-1])
        counts["positive_with_high"] += 1
    else:
        r = n
        counts["positive_without_high"] += 1
    counts["first_cut"] += int(r == 1)
    counts["last_cut"] += int(r == n)
    counts["interior_cut"] += int(1 < r < n)
    s = v[:r].sum()
    upper("quarter_mass_scaled", 0.25, s/z)
    diagnostics["smallest_S_over_Z"] = min(diagnostics["smallest_S_over_Z"], float(s/z))
    gamma = 1/(k+1)
    q = (1-gamma)/r + gamma*v[:r]/s
    same("probability_sum", q.sum(), 1.0)
    raw = np.zeros_like(sigma)
    raw[:, :r] = np.sqrt(gamma*sigma[:, :r]**2 + (1-gamma)*q*e2[:, r-1:r])
    # Unobserved rows are placeholders and carry no constraints.
    raw[~measured] = sigma[~measured]
    clipped = np.minimum(raw, 1.0)
    if n > 1:
        upper("pooled_descending", raw[:, 1:], raw[:, :-1])
    upper("all_raw_tails", tails(raw), e2)
    upper("all_clipped_tails", tails(clipped), e2)
    counts["clipped_inputs"] += int(np.any(raw > 1+1e-12))
    counts["clipped_entries"] += int(np.count_nonzero(raw > 1+1e-12))
    diagnostics["largest_raw_entry"] = max(diagnostics["largest_raw_entry"], float(raw.max()))
    pre = scores(weights, raw)
    post = scores(weights, clipped)
    minimum = post.min(axis=0)
    same("minimum_unchanged_by_clipping", pre.min(axis=0), minimum)
    counts["minimum_coordinates"] += n
    counts["cycles_changed_by_clipping"] += int(np.any(pre-post > 1e-12, axis=1).sum())
    upper("low_cycles", gamma*v[:r], pre[low, :r])
    if len(high):
        upper("high_cycles", q*z/8, pre[~low, :r])
    upper("pointwise_combined", gamma*z*v[:r]/(8*s), minimum[:r])
    ratio = float(minimum.sum()/(gamma*z))
    upper("one_eighth_scaled", 0.125, ratio)
    diagnostics["smallest_output_over_gamma_Z"] = min(
        diagnostics["smallest_output_over_gamma_Z"], ratio)
    realize(d, measured, clipped, minimum, e2)
    for adaptive in (False, True):
        strengthened(d, measured, graph, sigma, e2, z, v, r, adaptive)
    if label == "identity" and (k, d, n) == (4, 2, 2) and measured.all():
        same("explicit_clipping_example", [z, r, raw[0, 0]**2, minimum.sum()], [2, 1, 1.8, 1])
        counts["explicit_clipping_example"] += 1


def actual(rng, k, d, n):
    factors = []
    for _ in range(k):
        left = np.linalg.qr(rng.normal(size=(n, n)))[0]
        right = np.linalg.qr(rng.normal(size=(n, n)))[0]
        factors.append((left*rng.uniform(0.2, 0.999, n)) @ right.T)
    rows = []
    for i in range(k):
        a = np.eye(n)
        for j in range(d):
            a = a @ factors[(i+j) % k]
        rows.append(np.linalg.svd(a, compute_uv=False))
    return np.asarray(rows)


def main():
    rng = np.random.default_rng(SEED)
    for k in range(3, 13):
        for d in range(2, (k+1)//2+1):
            physical = actual(rng, k, d, 5)
            counts["physical_product_families"] += 1
            for measured in (np.ones(k, bool), np.arange(k) % 2 == 0,
                             rng.random(k) < 0.6, np.zeros(k, bool)):
                graph = circuits(k, d, measured)
                cases = [
                    ("identity", np.ones((k, 2))),
                    ("identity", np.ones((k, 9))),
                    ("zero", np.zeros((k, 4))),
                    ("physical", physical),
                    ("scalar", rng.uniform(0.02, 1, (k, 1))),
                    ("random", np.sort(rng.random((k, 37)), axis=1)[:, ::-1]),
                    ("plateau", np.sort(rng.integers(1, 6, (k, 65)), axis=1)[:, ::-1]/5),
                    ("power_law", np.arange(1, 129)[None, :]**(-rng.uniform(0.01, 2, (k, 1)))),
                    ("rank_cut", (np.arange(19) < rng.integers(1, 20, (k, 1))).astype(float)),
                ]
                for label, sigma in cases:
                    test(d, measured, graph, sigma, label)
    same("coverage_of_explicit_example", counts["explicit_clipping_example"], 1)
    print(json.dumps(dict(status="pass", seed=SEED, tolerance=TOL, counts=counts,
                          diagnostics=diagnostics, max_absolute_or_excess=errors),
                     indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
