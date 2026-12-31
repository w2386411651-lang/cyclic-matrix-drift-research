"""Contraction examples with one total-norm and one rank-m tail budget.

Uses exact fractions for the small core products and the 256-dimensional
certificate. Floating tests multiply the full parallel and padded matrices.
All remaining budgets are assumed loose (at least the contraction bounds).
"""
from collections import Counter
from fractions import Fraction as F
import json
from math import sqrt

import numpy as np


SEED, TOL = 30123074, 1e-8
counts, errors = Counter(), {}
# k, d, r, m, unused dimensions, delta, x
CASES = [
    (4, 3, 2, 1, 0, F(1, 4), F(4)),
    (6, 4, 3, 2, 0, F(1, 8), F(8)),
    (7, 5, 3, 2, 2, F(1, 5), F(6)),
    (9, 8, 4, 1, 3, F(1, 10), F(4)),
    (12, 9, 4, 3, 0, F(1, 2), F(5)),
    (21, 12, 5, 2, 0, F(1, 10), F(33)),
    (64, 33, 3, 2, 0, F(1, 100), F(1601)),
    (103, 77, 2, 3, 2, F(3, 4), F(9, 8)),
    (5, 4, 2, 2, 0, F(99, 100), F(21, 20)),
    (24, 13, 3, 2, 4, F(3, 4), F(5, 4)),
]


def check(value, label):
    if not value:
        raise AssertionError(label)
    counts[label] += 1


def upper(label, lhs, rhs):
    excess = float(np.max(np.asarray(lhs) - rhs))
    if not np.isfinite(excess) or excess > TOL:
        raise AssertionError((label, excess))
    errors[label] = max(errors.get(label, 0.0), excess)
    counts["comparisons"] += 1


def product(a, start, length):
    result = a[start]
    for j in range(1, length):
        result = result @ a[(start+j) % len(a)]
    return result


def jordan(z, r):
    return np.array([[z**(j-i) if j >= i else F(0) for j in range(r)]
                     for i in range(r)], dtype=object)


def core(k, d, r, m, pad, delta, x):
    s = x/delta
    t = s**(1-r)
    c = 1/(1-delta)
    eye = np.eye(r, dtype=object)
    diag = [s**(j-r+1) for j in range(r)]
    a = [eye]*k
    a[0] = np.diag(diag)
    a[d-1] = np.diag([t/v for v in diag])
    a[d] = jordan(delta, r) / c
    # Nonnegative row and column sums <= 1 certify the 2-norm bound.
    for i in (0, d-1, d):
        check(np.min(a[i]) >= 0 and max(a[i].sum(axis=0)) <= 1
              and max(a[i].sum(axis=1)) <= 1, "exact_contraction_certificates")
    check(np.array_equal(product(a, 0, d), t*eye), "exact_first_segment")
    check(np.array_equal(product(a, d-1, d), t*jordan(x, r)/c), "exact_special_segment")
    check(m*np.trace(product(a, 0, k)) == r*m*t/c, "exact_trace")
    # The rank-one matrix (x**(j-i)) agrees with J(x) on/above the diagonal.
    residual2 = sum((r-j)*x**(-2*j) for j in range(1, r))
    check(residual2 <= (r-1)/(x**2-1) < (r-1)/(x-1)**2, "exact_rank_one_residual")
    return a, float(t), float(c)


def diagonal_optimum(n, m, a, b):
    """Maximize sum p for 0<=p<=1, ||p||<=a and e_m(p)<=b."""
    uniform = a*sqrt((n-m)/n)
    y = min(b, uniform)
    head = min(1.0, sqrt(max(0.0, a*a-y*y)/m))
    tail = y/sqrt(n-m)
    counts["uniform_optima" if b >= uniform else
           "unit_head_optima" if head == 1 else "two_level_optima"] += 1
    optimum = sqrt(n-m)*y + min(m, sqrt(m*(a*a-y*y)))
    return optimum, np.r_[np.full(m, head), np.full(n-m, tail)]


def exercise(rng, case):
    k, d, r, m, pad, delta, x = case
    n = r*m+pad
    a, t, c = core(*case)
    total = sqrt(r*m)*t
    tail = sqrt(m*(r-1))*t/(c*float(x-1))
    crude = sqrt(m)*total + sqrt(n-m)*tail
    trace = r*m*t/c

    def parallel(block):
        return np.pad(np.kron(np.eye(m), np.asarray(block, dtype=float)),
                      ((0, pad), (0, pad)))

    factors = np.array([parallel(block) for block in a])
    first, special = product(factors, 0, d), product(factors, d-1, d)
    actual_trace = np.trace(product(factors, 0, k))
    norm = np.linalg.norm
    upper("single_step_norms", np.linalg.svd(factors, compute_uv=False)[:, 0], 1.0)
    upper("total_norm_relative", abs(norm(first)/total-1), 0.0)
    reference = parallel(jordan(x, r))*t/c
    upper("special_relative", norm(special-reference)/norm(reference), 0.0)
    upper("trace_relative", abs(actual_trace/trace-1), 0.0)
    singular = np.linalg.svd(special, compute_uv=False)
    upper("tail_ratio", norm(singular[m:])/tail, 1.0)
    upper("second_singular_ratio", singular[m]*c*float(x-1)/t, 1.0)
    counts["primitive_matrices"] += k
    counts["padded_cases"] += int(pad > 0)
    counts["parallel_cases"] += int(m > 1)

    optimum, p = diagonal_optimum(n, m, total, tail)
    upper("diagonal_crude_bound", optimum/crude, 1.0)
    upper("ratio_lower_bound", trace/crude, actual_trace/optimum)
    if not pad:
        expected = r/(c*sqrt(r)+(r-1)/float(x-1))
        upper("unpadded_ratio", abs(trace/crude-expected), 0.0)
    counts["strict_gap_witnesses"] += int(trace > optimum)
    # A0 alone can realize p, since both constrained segments contain A0.
    first_ids = np.arange(d)
    special_ids = (np.arange(d)+d-1) % k
    for trial in range(13):
        if trial == 0:
            raw = np.ones((k, n))
            raw[0] = p
        else:
            raw = rng.uniform(0.88, 1.0, (k, n))
            h = raw[first_ids].prod(axis=0)
            u = raw[special_ids].prod(axis=0)
            raw[0] *= min(1.0, total/norm(h), tail/norm(np.sort(u)[:-m]))
            raw *= rng.choice([-1.0, 1.0], size=(k, n))
        h = raw[first_ids].prod(axis=0)
        u = raw[special_ids].prod(axis=0)
        full = raw.prod(axis=0)
        upper("diagonal_single_step", np.abs(raw), 1.0)
        upper("diagonal_norm_ratio", norm(h)/total, 1.0)
        upper("diagonal_tail_ratio", norm(np.sort(np.abs(u))[:-m])/tail, 1.0)
        upper("diagonal_optimum_ratio", np.abs(full).sum()/optimum, 1.0)
        if trial == 0:
            upper("attained_relative", abs(full.sum()/optimum-1), 0.0)
            counts["attaining_diagonals"] += 1
        else:
            counts["random_signed_diagonals"] += 1
    counts["constructions"] += 1


def certificate():
    """Exact rational checks only: no conversion of the tiny scale t to float."""
    r, delta, x = 256, F(1, 100), F(1601)
    c, s = 1/(1-delta), x/delta
    t = s**(1-r)
    trace = r*t/c
    d_upper = 16*t + (r-1)*t/(c*(x-1))
    ratio = trace/d_upper
    check(ratio == r/(16*c+(r-1)/(x-1)), "exact_ratio_cancellation")
    check(F(15685, 1000) < ratio < F(15686, 1000), "exact_ratio_interval")
    check(F(1, 10**1328) < t < F(1, 10**1327), "exact_t_scale")
    check(F(1, 10**1325) < trace < F(1, 10**1324), "exact_trace_scale")
    return dict(k=6, d=4, r=r, m=1, delta=str(delta), x=int(x), t="160100^-255",
                trace_over_t=str(trace/t), D_upper_over_t=str(d_upper/t),
                V_over_D_at_least=str(ratio), V_over_D_strictly_above="15.685",
                trace_interval=["1e-1325", "1e-1324"])


if __name__ == "__main__":
    rng = np.random.default_rng(SEED)
    for k in range(3, 129):
        for d in range(2, k):
            check((0 in {(d-1+i) % k for i in range(d)}) == (2*d >= k+2),
                  "special_segment_index_checks")
    for case in CASES:
        exercise(rng, case)
    proof = certificate()
    print(json.dumps(dict(status="pass", seed=SEED, tolerance=TOL, counts=counts,
                          max_absolute_or_excess=errors, certificate=proof),
                     sort_keys=True, indent=2, allow_nan=False))
