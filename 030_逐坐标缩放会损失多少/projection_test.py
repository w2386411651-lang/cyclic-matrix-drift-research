"""Finite checks of the common diagonal construction near unit trace.

The same n diagonal coefficients per step are tested against every
cyclic interval of every proper positive length and every squared
singular tail, including rank zero.  The comparison is to this explicit
feasible construction, not to a numerically optimized diagonal solution.
Requires NumPy.  No input or output files.
"""
from collections import Counter
import json
from math import cos, sin

import numpy as np


SEED = 252612
TOL = 1e-8
LENGTHS = (2, 3, 4, 5, 7, 11, 13)
# spectrum, target trace loss in the positive factors, unitary type,
# scale of the unitary generator, overall phase in radians.
CASES = (
    ("unitary_only", 0., "real", .14, 0.),
    ("phase_only", 0., "complex", 0., 2.71),
    ("isotropic", .018, "identity", 0., 0.),
    ("same_line", .023, "identity", 0., 0.),
    ("different_axes", .025, "identity", 0., 0.),
    ("one_step", .019, "complex", .11, -1.93),
    ("real_lines", .015, "real", .14, 0.),
    ("real_full", .008, "real", .16, 0.),
    ("real_sign", .015, "real", .07, None),
    ("complex_lines", .017, "complex", .11, 2.47),
    ("complex_full", .016, "complex", .12, -2.93),
    ("complex_phase", .016, "complex", 0., .84),
    ("complex_tiny", .0001, "complex", .008, -1.2),
    ("mixed", .021, "complex", .075, .34),
)


def sample(rng, n, r, complex_case):
    a = rng.standard_normal((n, r))
    return a + 1j*rng.standard_normal((n, r)) if complex_case else a


def generate(rng, n, k, name, target, kind, scale, phase):
    complex_case = kind == "complex"
    eye = np.eye(n, dtype=complex if complex_case else float)
    unitary = eye.copy()
    if kind == "real":
        # A genuine real plane rotation in a random orthonormal frame.
        a, b = np.linalg.qr(sample(rng, n, 2, False))[0].T
        angle = scale/np.sqrt(2.)
        unitary += ((cos(angle)-1)*(np.outer(a, a)+np.outer(b, b))
                    +sin(angle)*(np.outer(a, b)-np.outer(b, a)))
    if complex_case and scale:
        basis = np.linalg.qr(sample(rng, n, n, True))[0]
        angle = rng.standard_normal(n)
        angle -= np.mean(angle)
        angle *= scale/np.linalg.norm(angle)
        unitary = (basis * np.exp(1j*angle)) @ basis.conj().T
    if phase is None:
        unitary = -unitary
    elif phase:
        unitary *= np.exp(1j*phase)

    weights = rng.uniform(.04, 1., k)
    if name == "one_step":
        weights[:] = 0
        weights[k//2] = 1
    elif name in ("different_axes", "isotropic"):
        weights[:] = 1
    elif name == "mixed":
        weights[1::3] = 0
    weights *= target/weights.sum()
    H, positive = [], []
    for i, weight in enumerate(weights):
        if name == "isotropic":
            gram = eye/n
        elif name in ("same_line", "different_axes"):
            axis = 0 if name == "same_line" else i % n
            gram = np.outer(eye[axis], eye[axis])
        else:
            rank = 1 if name.endswith("_lines") else n
            if name == "mixed":
                rank = 1+i % n
            raw = sample(rng, n, rank, complex_case)
            gram = raw @ raw.conj().T
            gram = (gram + gram.conj().T)/(2*gram.trace().real)
        H.append(weight*gram)
        ev, basis = np.linalg.eigh(H[-1])
        positive.append((basis * np.exp(-ev)) @ basis.conj().T)
    whole = np.linalg.multi_dot(positive+[unitary])
    value = np.trace(whole)
    assert abs(value) > 0
    unitary *= np.conj(value)/abs(value)
    positive[-1] = positive[-1] @ unitary
    return H, positive, unitary


def verify_case(rng, n, k, spec, totals, group, errors):
    def check(key, excess, where=None):
        x = float(excess)
        assert np.isfinite(x) and x <= TOL, (key, x, n, k, spec, where)
        errors[key] = max(0., errors.get(key, 0.), x)

    Hs, factors, U = generate(rng, n, k, *spec)
    eye = np.eye(n)
    z = np.linalg.norm(U-eye, "fro")
    H = sum(Hs)
    hi = np.array([a.trace().real for a in Hs])
    h = hi.sum()
    ci = hi*h - np.array([np.trace(a @ H).real for a in Hs])
    # Deliberately no clipping or renormalization.
    pi = ci + (8*h + 6*z)*h*hi
    diag = np.ones((k, n))
    diag[:, -2] = np.exp(-pi)
    diag[:, -1] = np.exp(-hi)
    check("PSD", -np.linalg.eigvalsh(Hs).min())
    check("unitary", np.linalg.norm(U @ U.conj().T-eye, "fro"))
    check("trace_H", abs(h-spec[1]))
    check("c_nonnegative", -ci.min())
    check("p_order", max(-pi.min(), np.max(pi-hi)))
    check("p_total", pi.sum()-1)
    check("steps", np.linalg.svd(factors, compute_uv=False).max()-1)
    check("diagonal_steps", diag.max()-1)
    trace = np.trace(np.linalg.multi_dot(factors))
    delta = n-abs(trace)
    check("real_positive_trace", abs(trace-abs(trace)))
    check("delta_range", max(-delta, delta-1/32))
    D = diag.prod(axis=0).sum()
    gap = abs(trace)-D
    bound = (1-1/n)*delta**2/2 + 16*delta**3
    check("trace_gap", gap-bound)
    concentration=h*h-float(np.trace(H @ H).real)
    upper1=concentration/2+10*h**3+6.5*z*h**2-0.48*z**2
    check("trace_pre_square",gap-upper1)
    check("trace_post_square",gap-(concentration/2+10*h**3+23*h**4))
    check("diagonal_formula", abs(D-(n-2+np.exp(-pi.sum())+np.exp(-h))))
    for r in (totals, group):
        r["cases"] += 1
        r["steps"] += k
        r["all_lengths"] += k-1
        r["trace_bounds"] += 1
    for start in range(k):
        prod = eye
        column = np.ones(n)
        for d in range(1, k):
            i = (start+d-1) % k
            prod = prod @ factors[i]
            column *= diag[i]
            original = np.linalg.svd(prod, compute_uv=False)
            orig_tail = np.cumsum(original[::-1]**2)
            diag_tail = np.cumsum(np.sort(column)**2)
            diff = diag_tail-orig_tail
            check("whole_frobenius", diff[-1], (start, d))
            check("last_singular", diff[0], (start, d))
            check("all_squared_tails", diff.max(), (start, d, n-1-int(diff.argmax())))
            for r in (totals, group):
                r["intervals"] += 1
                r["tail_checks"] += n
                if start+d > k:
                    r["wrap_intervals"] += 1
                if start+d >= k:
                    r["with_unitary"] += 1
                if 2*d < k+2:
                    r["short_intervals"] += 1
    return float(delta), float(h), float(z), float(pi.sum()), float(gap)


def main():
    if not __debug__:
        raise RuntimeError("Run without Python optimization")
    rng = np.random.default_rng(SEED)
    totals, errors, groups = Counter(), {}, {}
    for spec in CASES:
        counts = Counter()
        samples = []
        for n in range(2, 13):
            for k in LENGTHS:
                samples.append(verify_case(rng, n, k, spec, totals, counts, errors))
        arr = np.array(samples)
        groups[spec[0]] = dict(
            counts=counts, max_delta=float(max(0., arr[:, 0].max())),
            max_h=float(arr[:, 1].max()), max_unitary_distance=float(arr[:, 2].max()),
            max_total_p=float(arr[:, 3].max()), max_gap=float(arr[:, 4].max()))
    totals["dimensions"] = 11
    totals["cycle_lengths"] = len(LENGTHS)
    totals["groups"] = len(CASES)
    assert totals["cases"] == 11*len(LENGTHS)*len(CASES)
    assert totals["intervals"] == 11*len(CASES)*sum(k*(k-1) for k in LENGTHS)
    assert totals["tail_checks"] == 7*totals["intervals"]
    return dict(status="pass", counts=totals, tolerance=TOL,
                max_absolute_or_excess=errors, groups=groups, seed=SEED,
                lengths=LENGTHS, scope="All proper intervals and all ranks on finite "
                "real and complex examples. No clipping. Not a proof of a uniform bound.")


if __name__ == "__main__":
    print(json.dumps(main(), sort_keys=True, indent=2, allow_nan=False))
