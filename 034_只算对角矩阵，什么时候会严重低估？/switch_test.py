"""Exact nilpotence examples and finite checks of the change of vertex."""

from collections import Counter
from fractions import Fraction as F
import json
import os

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np


SEED, TOL = 30123093, 1e-8
counts, errors = Counter(), {}
rng = np.random.default_rng(SEED)


def upper(label, lhs, rhs=0.):
    error = float(np.max(np.asarray(lhs) - rhs))
    if not np.isfinite(error) or error > TOL:
        raise AssertionError((label, error))
    errors[label] = max(errors.get(label, 0.), error)
    counts["comparisons"] += 1


def same(label, lhs, rhs):
    upper(label, np.abs(lhs - rhs))


def exact(label, claim):
    if not claim:
        raise AssertionError(label)
    counts[label] += 1


def blocks(w, x, y, b, c, omega):
    """Return the block diagonal and cyclic shift separately."""
    p, q = len(x), len(y)
    dim = p + (w - 1) * q
    dtype = object if x.dtype == object else complex
    diag = np.zeros((dim, dim), dtype=dtype)
    shift = np.zeros_like(diag)
    diag[:p, :p] = x
    shift[:p, p:p+q] = b
    for j in range(1, w):
        start = p + (j - 1) * q
        diag[start:start+q, start:start+q] = omega**j * y
        if j < w - 1:
            shift[start:start+q, start+q:start+2*q] = np.eye(q, dtype=dtype)
    shift[-q:, :p] = -c
    return diag, shift


def exact_examples():
    # A rectangular rational example, with X and Y nonzero and unequal.
    x = np.diag([F(2), F(1, 2)])
    b = np.array([[1, F(1, 3), 0], [0, 1, 0]], dtype=object)
    left = np.array([[1, F(-1, 3)], [0, 1], [0, 0]], dtype=object)
    y, c = left @ x @ b, left @ x @ x
    d, s = blocks(2, x, y, b, c, -1)
    exact("rational_w2", np.array_equal(s @ d, -d @ s))
    exact("rational_w2", np.all((d + s) @ (d + s) == 0))
    exact("rational_w2", np.trace(d + s) == 0)
    # w=4, omega=i. Encode R+iI by [[R,-I],[I,R]], using Python integers.
    x = np.array([[1, 1], [0, 2]], dtype=object)
    b = np.array([[1, 0], [1, 1]], dtype=object)
    inv = np.array([[1, 0], [-1, 1]], dtype=object)
    y, c = inv @ x @ b, inv @ np.linalg.matrix_power(x, 4)
    real = np.zeros((8, 8), dtype=object)
    imag = np.zeros_like(real)
    real[:2, :2], real[4:6, 4:6] = x, -y
    imag[2:4, 2:4], imag[6:8, 6:8] = y, -y
    shift = np.zeros_like(real)
    shift[:2, 2:4], shift[6:8, :2] = b, -c
    shift[2:6, 4:8] = np.eye(4, dtype=object)
    zero, eye = np.zeros_like(real), np.eye(8, dtype=object)
    d = np.block([[real, -imag], [imag, real]])
    s = np.block([[shift, zero], [zero, shift]])
    ii = np.block([[zero, -eye], [eye, zero]])
    exact("gaussian_integer_w4", np.array_equal(s @ d, ii @ d @ s))
    exact("gaussian_integer_w4", np.all(np.linalg.matrix_power(d+s, 4) == 0))
    exact("gaussian_integer_w4", np.trace(real) == np.trace(imag) == 0)


def make_case(w, p, q, common, field, small):
    # Similarity on a common summand. On the two remaining spaces, X,Y
    # separately have w-th power zero. No inverse of a rectangular map is used.
    def basis(n):
        a = rng.normal(size=(n, n))
        if field == "complex":
            a = a + 1j * rng.normal(size=(n, n))
        u = np.linalg.qr(a)[0]
        a = rng.normal(size=(n, n))
        if field == "complex":
            a = a + 1j * rng.normal(size=(n, n))
        v = np.linalg.qr(a)[0]
        return (u * rng.uniform(.7, 1.3, n)) @ v

    u, v = basis(p), basis(q)
    ui, vi = np.linalg.inv(u), np.linalg.inv(v)
    x, y = np.zeros_like(u), np.zeros_like(v)
    b, c = np.zeros((p, q), dtype=u.dtype), np.zeros((q, p), dtype=u.dtype)
    z = rng.uniform(.55, 1.16, common)
    if field == "complex":
        z = z * np.exp(1j * rng.uniform(-1., 1., common))
    weights = rng.uniform(.65, 1.7, common)
    if small:
        z, weights = .15*z, .23*weights
        if w == 1:
            z *= .25
    j = np.arange(common)
    x[j, j], y[j, j], b[j, j], c[j, j] = z, z, weights, z**w / weights
    for matrix in (x, y):
        for k in range(common, len(matrix) - 1):
            if (k - common + 1) % w:
                matrix[k, k + 1] = .20 if small else 1.22
    return u @ x @ ui, v @ y @ vi, u @ b @ vi, v @ c @ ui


def cut(a):
    u, singular, vh = np.linalg.svd(a, full_matrices=False)
    r = int(np.sum(singular > 1.))
    residue = (u[:, r:] * singular[r:]) @ vh[r:]
    upper("residue_operator_norm", np.linalg.norm(residue, 2), 1.)
    upper("removed_rank", rank(a - residue), r)
    return residue, r


def rank(a):
    return int(np.count_nonzero(np.linalg.svd(a, compute_uv=False) > TOL))


def check_case(w, p, q, common, field, small):
    x, y, b, c = make_case(w, p, q, common, field, small)
    counts["cases"] += 1
    counts[field] += 1
    counts["w_" + str(w)] += 1
    counts["square" if p == q else "rectangular"] += 1
    same("XB_BY", x @ b, b @ y)
    same("YC_CX", y @ c, c @ x)
    same("BC_Xw", b @ c, np.linalg.matrix_power(x, w))
    same("CB_Yw", c @ b, np.linalg.matrix_power(y, w))
    same("original_trace", np.trace(x), np.trace(y))
    (x0, rx), (y0, ry), (b0, rb), (c0, rc) = map(cut, (x, y, b, c))
    if max(rx, ry, rb, rc) == 0:
        counts["zero_rank_correction"] += 1
    difference = np.trace(x0) - np.trace(y0)
    if abs(difference) > TOL:
        counts["nonzero_trace_difference"] += 1
    if w == 1:
        # Do not apply the root-of-unity construction to a single block.
        left, right = x0 - b0 @ c0, y0 - c0 @ b0
        upper("w1_left_rank", rank(left), rx + rb + rc)
        upper("w1_right_rank", rank(right), ry + rb + rc)
        same("w1_trace_identity", difference, np.trace(left) - np.trace(right))
        upper("w1_trace_difference", abs(difference), 2*(rx + ry + 2*rb + 2*rc))
        return
    omega = np.exp(2j * np.pi / w)
    d, s = blocks(w, x, y, b, c, omega)
    d0, s0 = blocks(w, x0, y0, b0, c0, omega)
    n, n0 = d + s, d0 + s0
    same("twisted_commutation", s @ d, omega * d @ s)
    same("opposite_powers", np.linalg.matrix_power(d, w), -np.linalg.matrix_power(s, w))
    same("nilpotence", np.linalg.matrix_power(n, w), 0.)
    same("block_trace_difference", np.trace(n0), difference)
    upper("block_norm", np.linalg.norm(n0, 2), 2.)
    correction = rx + (w - 1)*ry + rb + rc
    rank_correction = rank(n - n0)
    rank_power = rank(np.linalg.matrix_power(n0, w))
    upper("block_rank", rank_correction, correction)
    upper("power_rank", rank_power, w*rank_correction)
    upper("trace_via_power_rank", abs(difference), 2*rank_power)
    upper("trace_difference", abs(difference), 2*w*correction)


def main():
    exact_examples()
    for w in range(1, 8):
        for p, q, r in ((2, 2, 2), (5, 3, 2), (3, 6, 3), (6, 5, 0), (6, 6, 5)):
            for field in ("real", "complex"):
                for small in (True, False):
                    check_case(w, p, q, r, field, small)
    assert counts["zero_rank_correction"] and counts["nonzero_trace_difference"]
    print(json.dumps({
        "status": "pass", "counts": dict(counts), "seed": SEED, "tolerance": TOL,
        "max_absolute_or_excess": errors,
        "exact": ["w=2 rational, dimensions 2 and 3",
                  "w=4 Gaussian integers, dimensions 2 and 2"],
        "numerical": "Real and complex examples for w=1,...,7. The numerical rank "
                     "counts singular values above the stated absolute tolerance."
    }, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
