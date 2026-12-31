"""Finite tests of cyclic products under segment singular-value caps.

Run with Python 3.12 and NumPy. Vertices are numbered 0,...,k-1. An
orbit (a,b,c) prescribes the forward segments a->b, b->c and c->a.
Each segment wraps around at most once. A singleton means one full turn.
All tests are mandatory: a failed comparison aborts, with no resampling.
"""

from collections import Counter
from fractions import Fraction
import json
from math import gcd

import numpy as np


SEED = 30123039
TOL = 1e-8
counts = Counter()
errors = {}
diagnostics = {}


def upper(name, left, right):
    """Test left <= right entrywise and record the largest positive excess."""
    difference = float(np.max(np.asarray(left) - np.asarray(right)))
    if not np.isfinite(difference) or difference > TOL:
        raise AssertionError((name, difference, left, right))
    errors[name] = max(errors.get(name, 0.0), difference)
    counts["comparisons"] += 1


def same(name, left, right):
    upper(name, np.abs(np.asarray(left) - np.asarray(right)), 0.0)


def record(name, value):
    diagnostics[name] = max(diagnostics.get(name, 0.0), float(value))


def sv(matrix):
    return np.linalg.svd(matrix, compute_uv=False)


def edges(orbit):
    return zip(orbit, orbit[1:] + orbit[:1])


def winding(orbit):
    return sum(j <= i for i, j in edges(orbit))


def equal_length(k, length):
    g = gcd(k, length)
    return [tuple((i + a * length) % k for a in range(k // g)) for i in range(g)]


def segment(factors, i, j):
    """Multiply actual primitive factors. A return to i means one full turn."""
    k = len(factors)
    product = factors[i]
    for step in range(1, (j - i) % k or k):
        product = product @ factors[(i + step) % k]
    return product


def envelope(orbits, caps):
    """Return the extremal positive spectrum, discarding forced zeros."""
    rank = min(int(np.count_nonzero(b > 0)) for b in caps)
    if not rank:
        return np.empty(0)
    profiles = []
    for orbit in orbits:
        logs = np.log([caps[i][:rank] for i in orbit]).sum(axis=0)
        profiles.append(logs.cumsum() / winding(orbit))
    f = np.min(profiles, axis=0)
    lam = np.exp(np.diff(np.r_[0.0, f]))
    if rank > 1:
        upper("envelope_descending", lam[1:], lam[:-1])
    if all(np.any(profile > f + 1e-12) for profile in profiles):
        counts["envelopes_requiring_multiple_orbits"] += 1
    return lam


def triangular(a, d):
    """Real upper triangular matrix with decreasing singulars a and diagonal d.

    The adjacent pair a[i],a[i+1] brackets d[0]. Transfer the residual
    singular value c to the smaller problem. Its right singular vectors
    rotate the off-diagonal entry of the 2 by 2 block into a row.
    """
    counts["horn_calls"] += 1
    upper("horn_prefix", np.cumprod(d), np.cumprod(a))
    same("horn_determinant", np.prod(d), np.prod(a))
    h = np.diag(d)
    if len(a) > 1:
        i = int(np.clip(np.searchsorted(-a, -d[0], side="right") - 1, 0, len(a) - 2))
        x, y, z = a[i], a[i + 1], d[0]
        upper("horn_bracket", [z, y], [x, z])
        c = x * y / z
        # Near a bracket endpoint roundoff can create a spurious sqrt(eps).
        if min(abs(x - z), abs(z - y)) <= 32 * np.finfo(float).eps * max(x, z):
            q = 0.0
            counts["horn_endpoint_steps"] += 1
        else:
            q = np.sqrt((x - z) * (x + z) * (z - y) * (z + y)) / z
            counts["horn_interior_steps"] += 1
        rest = np.r_[a[:i], c, a[i + 2:]]
        smaller = triangular(rest, d[1:])
        _, _, vh = np.linalg.svd(smaller)
        h[1:, 1:] = smaller
        h[0, 1:] = q * vh[i]
    same("horn_singulars", sv(h), a)
    same("horn_diagonal", h.diagonal(), d)
    same("horn_lower_triangle", np.tril(h, -1), 0.0)
    return h


def left_eigenbasis(h):
    """Rows of g satisfy g h = diag(d) g. Here the eigenvalues are simple."""
    d = h.diagonal()
    g = np.eye(len(d))
    for i in range(len(d)):
        for j in range(i + 1, len(d)):
            g[i, j] = (g[i, i:j] @ h[i:j, j]) / (d[i] - d[j])
    g /= np.linalg.norm(g, axis=1)[:, None]
    same("left_eigenbasis", g @ h, d[:, None] * g)
    return g


def construct(orbits, dims, caps, lam):
    """Build the primitive rectangular factors for a chosen simple target."""
    r = len(lam)
    k = len(dims)
    factors = [np.zeros((dims[i], dims[(i + 1) % k])) for i in range(k)]
    if r == 0:
        return factors, None, None, None
    if not np.all(np.diff(lam) < 0):
        raise ValueError("a simple positive target is required")
    assigned = [b[:r].copy() for b in caps]
    gauge = [None] * k
    blocks = [None] * k
    for orbit in orbits:
        counts["constructed_orbits"] += 1
        w = winding(orbit)
        counts[f"winding_{w}"] += 1
        d = lam ** w
        shrink = np.exp(np.log(d).sum() - np.log([assigned[i] for i in orbit]).sum())
        upper("last_coordinate_shrink", shrink, 1.0)
        assigned[orbit[-1]][-1] *= min(1.0, shrink)
        a = np.prod([assigned[i] for i in orbit], axis=0)
        h = triangular(a, d)
        u, _, vh = np.linalg.svd(h)
        product = np.eye(r)
        for i in orbit:
            block = np.diag(assigned[i])
            if i == orbit[0]:
                block = u @ block
            if i == orbit[-1]:
                block = block @ vh
            blocks[i] = block
            product = product @ block
        same("orbit_factorization", product, h)
        gauge[orbit[0]] = left_eigenbasis(h)
        for i, j in edges(orbit):
            # E_i = G_i^{-1} T^{[j <= i]} G_j, T=diag(lam).
            forward = gauge[i] @ blocks[i]
            if j <= i:
                forward /= lam[:, None]
            if j == orbit[0]:
                same("orbit_closure", forward, gauge[j])
            else:
                gauge[j] = forward
    for i in range(k):
        record("largest_gauge_condition", np.linalg.cond(gauge[i]))
        right = gauge[(i + 1) % k]
        if i == k - 1:
            right = lam[:, None] * right
        factors[i][:r, :r] = np.linalg.solve(gauge[i], right)
    return factors, gauge, blocks, assigned


def exercise(orbits, dims, caps, epsilon=0.0):
    k = len(dims)
    if sorted(i for orbit in orbits for i in orbit) != list(range(k)):
        raise ValueError("orbits must partition the vertices")
    for orbit in orbits:
        for i, j in edges(orbit):
            if len(caps[i]) != min(dims[i], dims[j]) or np.any(np.diff(caps[i]) > 0):
                raise ValueError("caps must match the endpoint dimensions and decrease")
            if np.any(caps[i] < 0):
                raise ValueError("nonnegative caps required")
    extremal = envelope(orbits, caps)
    r = len(extremal)
    tied = bool(np.any(np.abs(np.diff(extremal)) < 1e-12))
    if tied != (epsilon > 0):
        raise AssertionError("only the deliberately tied cases use deflation")
    lam = extremal * np.exp(-epsilon * np.arange(1, r + 1))
    factors, gauge, blocks, assigned = construct(orbits, dims, caps, lam)
    for orbit in orbits:
        for i, j in edges(orbit):
            block = segment(factors, i, j)
            actual = sv(block)
            upper("segment_caps", actual, caps[i])
            expected = np.zeros_like(caps[i])
            if r:
                expected[:r] = assigned[i]
                same("segment_reconstruction", block[:r, :r], blocks[i])
            same("segment_assigned_singulars", actual, expected)
            counts["segments_recomputed"] += 1
    full = segment(factors, 0, 0)
    trace = np.trace(full)
    same("trace_target", trace, lam.sum())
    upper("trace_supremum", abs(trace), extremal.sum())
    if r:
        same("full_cycle_similarity", gauge[0] @ full[:r, :r], lam[:, None] * gauge[0])
    if tied:
        record("largest_intentional_trace_deflation", extremal.sum() - lam.sum())
        counts["tied_target_deflated"] += 1
    elif r:
        counts["simple_target_exact"] += 1
    else:
        counts["zero_rank"] += 1
    counts["constructions"] += 1
    counts["rectangular"] += int(len(set(dims)) > 1)
    counts["rank_cut_by_caps"] += int(r < min(dims))
    counts["unequal_windings"] += int(len({winding(o) for o in orbits}) > 1)
    return float(extremal.sum() - trace)


def random_tests(rng, orbits):
    k = sum(map(len, orbits))
    for n in range(1, 6):
        for repeat in range(12):
            dims = np.full(k, n)
            if repeat % 2:
                dims[1:] += rng.integers(0, 3, size=k - 1)
                dims[1] = n + 1
            caps = [None] * k
            for orbit in orbits:
                for i, j in edges(orbit):
                    length = min(dims[i], dims[j])
                    base = 0.12 * ((n - 1) / 2 - np.arange(length))
                    noise = rng.uniform(-0.035, 0.035, length)
                    caps[i] = np.exp(winding(orbit) * (base + noise) / len(orbit))
            if repeat in (2, 7, 10):
                caps[repeat % k][n - 1:] = 0
            exercise(orbits, dims, caps)
            # Independent necessity test. No gauges or triangular construction.
            original = [rng.normal(size=(dims[i], dims[(i + 1) % k])) / np.sqrt(dims[i])
                        for i in range(k)]
            for orbit in orbits:
                for i, j in edges(orbit):
                    caps[i] = sv(segment(original, i, j))
            bound = envelope(orbits, caps).sum()
            upper("independent_trace_bound", abs(np.trace(segment(original, 0, 0))), bound)
            counts["independent_random_cycles"] += 1


def tied_tests(orbits):
    k = sum(map(len, orbits))
    dims = [2 + (i % 2) for i in range(k)]
    caps = [None] * k
    for orbit in orbits:
        for i, j in edges(orbit):
            caps[i] = np.ones(min(dims[i], dims[j]))
    # One orbit forces spectrum (1,1). The others can have nonnormal products.
    for orbit in orbits[1:]:
        caps[orbit[0]][:] = np.exp(np.linspace(0.12, -0.12, len(caps[orbit[0]])))
    previous = 2.0
    for eps in (0.04, 0.01, 0.002):
        gap = exercise(orbits, dims, caps, eps)
        upper("decreasing_trace_gap", gap, previous)
        previous = gap


def rational_tests():
    """Exact gauge construction for two orbits, k=6 and segment length 4.

    T^2 = J(delta) = (I-delta*S)^(-1), where S is the upper shift.
    Each orbit has one nonidentity segment, J(t) or J(delta).
    """
    def inverse_upper(a):
        b = np.eye(len(a), dtype=object)
        for i in reversed(range(len(a))):
            b[i] = (b[i] - a[i, i + 1:] @ b[i + 1:]) * (Fraction(1) / a[i, i])
        if not np.array_equal(a @ b, np.eye(len(a), dtype=object)):
            raise AssertionError("exact inverse")
        return b

    for n in (2, 3, 4):
        eye = np.eye(n, dtype=object)
        shift = np.diag([Fraction(1)] * (n - 1), 1)
        for t in (8, 64):
            delta = Fraction(1, t)
            root = eye.copy()
            term = eye.copy()
            for j in range(1, n):
                term = (term @ shift) * (delta * Fraction(2 * j - 1, 2 * j))
                root += term
            if not np.array_equal(root @ root, inverse_upper(eye - delta * shift)):
                raise AssertionError("rational square root")
            root_inverse = inverse_upper(root)
            orbits = equal_length(6, 4)
            gauge = [None] * 6
            blocks = [eye] * 6
            for orbit, z in zip(orbits, (Fraction(t), delta)):
                first = orbit[0]
                gauge[first] = np.diag([(z / delta) ** j for j in range(n)])
                blocks[first] = inverse_upper(eye - z * shift)
                for i, j in edges(orbit):
                    step = gauge[i] @ blocks[i]
                    if j <= i:
                        step = root_inverse @ step
                    if j != first:
                        gauge[j] = step
                    elif not np.array_equal(step, gauge[first]):
                        raise AssertionError("rational closure")
            factors = [inverse_upper(gauge[i]) @ (gauge[i + 1] if i < 5 else root @ gauge[0])
                       for i in range(6)]
            for i in range(6):
                if not np.array_equal(segment(factors, i, (i + 4) % 6), blocks[i]):
                    raise AssertionError("rational segment")
                counts["exact_rational_segments"] += 1
            if np.trace(segment(factors, 0, 0)) != n:
                raise AssertionError("rational trace")
            large_s = sv(np.asarray(blocks[0], dtype=float))
            upper("jordan_tail_singulars", large_s[1:], 1.0 / (t - 1))
            counts["exact_rational_cycles"] += 1


def main():
    rng = np.random.default_rng(SEED)
    systems = [equal_length(k, d) for k, d in
               ((3, 2), (4, 2), (5, 2), (6, 4), (8, 6), (3, 3))]
    systems += [[(0, 1), (2, 5, 3), (4, 8, 7, 6)],
                [(0, 2, 1), (3, 4, 5, 6)]]
    for orbits in systems:
        random_tests(rng, orbits)
        tied_tests(orbits)
    rational_tests()
    print(json.dumps(dict(status="pass", seed=SEED, tolerance=TOL, counts=counts,
                          max_absolute_or_excess=errors, diagnostics=diagnostics),
                     indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
