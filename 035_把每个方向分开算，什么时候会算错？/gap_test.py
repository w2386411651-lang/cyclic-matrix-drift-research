"""Check Cy10--Cy12 with rational matrices and feasible scalar products."""

from collections import Counter
from fractions import Fraction as F
import json
from math import gcd

import numpy as np


SEED, TOL = 30123072, 1e-8
# k, d, n, exceptional segment (zero-based), x, delta
CASES = [(6, 4, 3, 5, F(8), F(1, 8)),
         (12, 9, 4, 2, F(13, 2), F(1, 10)),
         (20, 16, 5, 13, F(16), F(1, 16))]
counts, errors = Counter(), {}


def check(ok, label):
    if not ok:
        raise AssertionError(label)
    counts[label] += 1


def upper(name, lhs, rhs):
    excess = float(np.max(np.asarray(lhs) - rhs))
    if not np.isfinite(excess) or excess > TOL:
        raise AssertionError((name, excess))
    errors[name] = max(errors.get(name, 0.0), excess)
    counts["comparisons"] += 1


def inverse(a):
    """Rational inverse by backward substitution for upper triangular a."""
    b = np.eye(len(a), dtype=object)
    for i in reversed(range(len(a))):
        b[i] = (b[i] - a[i, i+1:] @ b[i+1:]) * (F(1) / a[i, i])
    return b


def exact(k, d, n, special, x, delta):
    g = gcd(k, d)
    h, w = k // g, d // g
    eye = np.eye(n, dtype=object)
    shift = np.diag([F(1)] * (n-1), 1)
    t = eye.copy()
    term = eye.copy()
    for j in range(1, n):
        term = (term @ shift) * (delta * (F(1, w) + j - 1) / j)
        t += term
    check(np.array_equal(np.linalg.matrix_power(t, w), inverse(eye-delta*shift)),
          "exact_Cy11_roots")
    tinv = inverse(t)
    gauge, p, orbits = [None]*k, [eye]*k, []
    for a in range(g):
        start = special if a == special % g else (a + g) % k
        z = x if start == special else delta
        orbit = [(start + j*d) % k for j in range(h)]
        orbits.append(orbit)
        p[start] = inverse(eye-z*shift)
        gauge[start] = np.diag([(z/delta)**j for j in range(n)])
        for i in orbit:
            j = (i+d) % k
            step = gauge[i] @ p[i]
            if j < i:
                step = tinv @ step
            if j == start:
                check(np.array_equal(step, gauge[j]), "exact_orbit_closures")
            else:
                gauge[j] = step
    a = [inverse(gauge[i]) @ (gauge[i+1] if i+1 < k else t @ gauge[0])
         for i in range(k)]
    for i in range(k):
        actual = eye
        for j in range(d):
            actual = actual @ a[(i+j) % k]
        check(np.array_equal(actual, p[i]), "exact_recovered_segments")
    check(np.trace(np.linalg.multi_dot(a)) == n, "exact_trace_n")
    s = np.linalg.svd(np.array(p, dtype=float), compute_uv=False)
    upper("Cy11_tail", s[special, 1:], float(1/(x-1)))
    return s, orbits


def diagonal(rng, case, s, orbits):
    k, d, n, special, x, delta = case
    h, w = len(orbits[0]), d // len(orbits)
    exponent = 1-h/(2*w)
    good = next(o for o in orbits if special not in o)
    bad = next(o for o in orbits if special in o)
    norm = np.linalg.norm
    lengths = norm(s, axis=1)
    jnorm = lengths[good[0]]
    upper("J_delta_F_squared", jnorm**2, float(n / (1-delta**2)))
    indices = (np.arange(k)[:, None]+np.arange(d)) % k

    def realize(p):
        # Reduce a nonspecial edge per orbit to agree on each target.
        products = np.array([p[o].prod(axis=0) for o in orbits])
        minimum = products.min(axis=0)
        target = minimum**(1/w)
        gauge = np.ones_like(p)
        for o, product in zip(orbits, products):
            p[o[-1]] *= minimum / product
            for i in o[:-1]:
                j = (i+d) % k
                gauge[j] = gauge[i] * p[i] / (target if j < i else 1)
        factors = np.roll(gauge, -1, axis=0) / gauge
        factors[-1] *= target
        measured = factors[indices].prod(axis=1)
        full = factors.prod(axis=0)
        upper("recovered_diagonal_segments", np.abs(measured-p), 0.0)
        upper("recovered_diagonal_products", np.abs(full-target), 0.0)
        return measured, full

    for m in range(1, n+1):
        # Cy10: fill exactly m coordinates; omit the all-zero coordinates.
        for _ in range(8):
            caps = rng.uniform(0.5, 2.0, k)
            lstar = min(np.prod(caps[o])**(1/w) for o in orbits)
            measured, full = realize(np.repeat(caps[:, None]/np.sqrt(m), m, axis=1))
            upper("Cy10_norms", norm(measured, axis=1), caps)
            upper("Cy10_attained_lower", abs(full.sum()-m**exponent*lstar), 0.0)
            upper("Cy10_ratio", n**exponent*lstar/full.sum(), (n/m)**exponent)
            counts["Cy10_diagonal_witnesses"] += 1
        if m == n:
            continue
        for _ in range(24):
            p = rng.uniform(0.25, 1.0, (k, n))
            p *= (lengths / norm(p, axis=1))[:, None]
            # Activate the special m-tail before reconciling orbit products.
            order = rng.permutation(n)
            for block, reference in ((order[:m], s[special, :m]),
                                     (order[m:], s[special, m:])):
                p[special, block] *= norm(reference) / norm(p[special, block])
            measured, full = realize(p)
            rank = np.argsort(-measured[special])
            first, rest = rank[:m], rank[m:]
            upper("Cy12_norm_budget", norm(measured, axis=1), lengths)
            upper("Cy12_tail_budget", norm(measured[special, rest]), norm(s[special, m:]))
            head = m**exponent*(jnorm*n**((h-1)/2))**(1/w)
            tail = n**exponent*(np.sqrt(n)/float(x-1)*n**((h-1)/2))**(1/w)
            for o, subset, bound in ((good, first, head), (bad, rest, tail)):
                restricted = norm(measured[o][:, subset], axis=1)
                holder = len(subset)**exponent*np.prod(restricted)**(1/w)
                upper("Cy12_restricted_Holder", full[subset].sum(), holder)
                upper("Cy12_part", holder, bound)
            upper("Cy12_total", full.sum(), head+tail)
            counts["Cy12_feasible_diagonals"] += 1


def certificate():
    # n=256, m=1, h=3, w=2: Cy12 gives
    # D <= 64 (1-delta^2)^(-1/4) + 256 (x-1)^(-1/2).
    delta, x = F(1, 1000), 100_000_000
    a, b = F(1_000_001, 1_000_000), F(1, 9999)
    ceiling = F(64026, 1000)
    check(a**4*(1-delta**2) > 1, "exact_fourth_root_bound")
    check(b**2*(x-1) > 1, "exact_square_root_bound")
    check(64*a+256*b < ceiling, "exact_diagonal_ceiling")
    check(256/ceiling > F(3998, 1000) > F(399, 100), "exact_ratio_bound")
    return dict(n=256, m0=1, k=6, d=4, delta=str(delta), x=x,
                root_bounds=[str(a), str(b)], D_strictly_below=str(ceiling),
                V_over_D_strictly_above=str(256/ceiling))


if __name__ == "__main__":
    rng = np.random.default_rng(SEED)
    for case in CASES:
        diagonal(rng, case, *exact(*case))
    result = certificate()
    print(json.dumps(dict(status="pass", seed=SEED, tolerance=TOL, counts=counts,
                          max_absolute_or_excess=errors, certificate=result),
                     sort_keys=True, indent=2, allow_nan=False))
