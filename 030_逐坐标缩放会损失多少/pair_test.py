"""Independent checks for two products of 2 by 2 contractions.

H is a squared Frobenius bound on AB, ell an unsquared second
singular value bound on BA. Four examples have exact rational
enclosures conditional on the one-variable maximization theorem.
The remaining finite checks use binary64, not interval arithmetic.
"""
from collections import Counter
from fractions import Fraction as F
import json
from math import atan2, cos, isfinite, isqrt, sin, sqrt, tan

import numpy as np


TOL = 1e-8
SEED = 302612
# F, chapter 04, first four rows. Columns: budget, delta, rho, alpha.
CASES = [(1, "2/5", "39/16", "1443/1600"),
         (2, "1/2", "25/4", "17/20"),
         (3, "7/18", "369/20", "919/1000"),
         (5, "1/5", "144", "39/40")]


def check(errors, key, value):
    value = float(value)
    assert isfinite(value) and value <= TOL, (key, value)
    errors[key] = max(errors.get(key, 0.), value)


def root_bounds(x):
    # Outward rounding on nonnegative rationals, using integers only.
    scale = 10**45
    m = isqrt((x.numerator*scale**2)//x.denominator)
    lo, hi = F(m, scale), F(m+1, scale)
    assert lo**2 <= x <= hi**2
    return lo, hi


def decimals(lo, hi):
    scale = 10**18
    a, b = int(lo*scale), -((-hi*scale)//1)
    assert F(a, scale) <= lo <= hi <= F(b, scale) and 0 <= b-a <= 2
    return [str(i//scale) + "." + str(i % scale).zfill(18) for i in (a, b)]


def exact_sign(H, ell, q):
    """Differentiate the radical expression directly, without angles."""
    l2 = ell**2
    X, U, W = H-2*q, l2-q*q, 1+q*q-H
    assert min(X, U, W, q-l2) > 0
    a = (1+q)*(q-l2)
    active = (q-l2)**2*(H+2*q) > l2*(1+q)**2*X
    if not active:
        return 1, False
    # V(q) = [a sqrt(X) + 2 sqrt(Y)] / [ell (1-q)^2].
    Y = q*(1-l2)*U*W
    dY = (1-l2)*(U*W + 2*q*q*(U-W))
    c = ((1-q)*(1+2*q-l2)+2*a)*X - (1-q)*a
    d = (1-q)*dY+4*Y
    # sign(c sqrt(Y) + d sqrt(X))
    if c*d >= 0:
        score = c+d
    else:
        score = (c*c*Y-d*d*X)*c
    return int(score > 0)-int(score < 0), True


def certificate(H, ell):
    q0sq = ell**2*(H-ell**2)
    lo, hi = root_bounds(q0sq)[1], min(H/2, ell)
    assert lo < hi and exact_sign(H, ell, lo)[0] > 0
    for _ in range(124):
        mid = (lo+hi)/2
        sign, _ = exact_sign(H, ell, mid)
        if sign > 0:
            lo = mid
        elif sign < 0:
            hi = mid
        else:
            lo = hi = mid
            break
    assert exact_sign(H, ell, lo) == ((1 if lo < hi else 0), True)
    assert exact_sign(H, ell, hi) == ((-1 if lo < hi else 0), True)
    # The endpoint inequalities follow factor by factor. In particular,
    # X and ell^2-q^2 decrease, whereas q, a and 1+q^2-H increase.
    def bound(u, v, i):
        a = (1+u)*(u-ell**2)
        X = H-2*v
        Y = u*(1-ell**2)*(ell**2-v*v)*(1+u*u-H)
        return (a*root_bounds(X)[i]+2*root_bounds(Y)[i])/(ell*(1-u)**2)
    L, R = bound(lo, hi, 0), bound(hi, lo, 1)
    dl, dr = (x+ell for x in root_bounds(H-ell*ell))
    return dict(q=decimals(lo, hi), V=decimals(L, R),
                D=decimals(dl, dr), R=decimals(L/dr, R/dl))


def angles(H, ell, q):
    u = sqrt(max(0., H-2*q))
    v = sqrt(max(0., 1+q*q-H))
    theta = atan2(v, u)
    alpha = atan2(2*sqrt(q)*v, (1+q)*u)
    phi = atan2(sqrt(max(0., (1-ell*ell)*(ell-q)*(ell+q))), q-ell*ell)
    return theta, alpha, phi


def curve(H, ell, q):
    _, a, f = angles(H, ell, q)
    return sqrt(H+2*q)*cos(max(0., a-f))


def criterion(H, ell, q):
    # (H+2q) (alpha'-phi') tan(alpha-phi) on the active branch.
    _, a, f = angles(H, ell, q)
    if a <= f:
        return 0.
    if q >= min(ell, H/2):
        return float("inf")
    p = H*(1+q*q-H)+(4-2*H)*q*q
    left = 2*p/((1-q)**2*sqrt((H-2*q)*(H+2*q))*sin(a))
    right = (H+2*q)*sqrt(1-ell*ell)/((1-q)*sqrt((ell-q)*(ell+q)))
    return (left+right)*tan(a-f)


def rotation(t):
    return np.array([[cos(t), -sin(t)], [sin(t), cos(t)]])


def solve(H, ell):
    if H < 0 or ell < 0:
        raise ValueError("Nonnegative budgets required")
    H, ell = min(H, 2.), min(ell, 1.)
    if H <= 2*ell**2 or H >= 1+ell**2 or ell == 0:
        bottom = min(ell, sqrt(H/2))
        top = min(1., sqrt(max(0., H-bottom**2)))
        return top+bottom, top+bottom, None, np.diag([top, bottom]), np.eye(2)
    D = sqrt(H-ell**2)+ell
    lo, hi = ell*sqrt(H-ell**2), min(ell, H/2)
    for _ in range(64):
        mid = (lo+hi)/2
        if mid <= lo or mid >= hi:
            break
        if criterion(H, ell, mid) < 1:
            lo = mid
        else:
            hi = mid
    q = (lo+hi)/2
    theta, alpha, phi = angles(H, ell, q)
    A = np.diag([1., sqrt(q)])
    B = rotation(theta) @ A @ rotation(-min(alpha, phi))
    return curve(H, ell, q), D, q, A, B


def verify(H, ell, counts, errors, grid):
    V, D, q, A, B = solve(H, ell)
    X = A @ B
    sv = np.linalg.svd
    check(errors, "contraction", max(sv(A, compute_uv=False)[0],
                                     sv(B, compute_uv=False)[0])-1)
    check(errors, "trace", abs(V-np.trace(X)))
    check(errors, "frobenius", np.sum(X*X)-H)
    check(errors, "small_singular", sv(B @ A, compute_uv=False)[1]-ell)
    check(errors, "diagonal_lower", D-V)
    check(errors, "dimension_upper", V-sqrt(2)*D)
    counts["real_witnesses"] += 1
    if q is None:
        counts["diagonal_cases"] += 1
        return V, D, q, A, B
    counts["mixed_cases"] += 1
    check(errors, "active_frobenius", abs(np.sum(X*X)-H))
    check(errors, "active_sigma", abs(sv(B @ A, compute_uv=False)[1]-ell))
    if grid:
        left, right = ell*sqrt(H-ell*ell), min(ell, H/2)
        last = 0.
        for i in range(257):
            z = left+(right-left)*i/256
            if i in (0, 256):
                z = left if i == 0 else right
                counts["curve_endpoints"] += 1
            else:
                now = criterion(H, ell, z)
                assert now >= last and (last == 0 or now > last)
                last = now
                counts["derivative_tests"] += 1
                if now > 0:
                    counts["active_derivative_tests"] += 1
            check(errors, "curve_grid", curve(H, ell, z)-V)
            counts["curve_points"] += 1
    return V, D, q, A, B


def main():
    if not __debug__:
        raise RuntimeError("Run without Python optimization")
    errors, counts, rows = {}, Counter(), []
    for budget, ds, rs, alphas in CASES:
        delta, rho, alpha = map(F, (ds, rs, alphas))
        t = alpha/rho
        H = t*t*(2+delta**2)
        ell = t*F(5, 8) if budget == 1 else t/(rho*delta)
        cert = certificate(H, ell)
        V, D, q, A, B = verify(float(H), float(ell), counts, errors, True)
        for key, value in (("V", V), ("D", D), ("R", V/D), ("q", q)):
            check(errors, "rational_vs_float", abs(float(cert[key][0])-value))
        assert F(cert["V"][0]) > 2*t
        rows.append(dict(B_budget=budget, H=str(H), ell=str(ell),
                         old_trace=str(2*t), rational_enclosures=cert,
                         V=V, D=D, R=V/D, q=q, A=A.tolist(), B=B.tolist()))
        counts["exact_examples"] += 1
    for ell in [0., .0001, .002, .04, .1, .25, .5, .725, .9, .98, .999, 1., 1.1]:
        for H in [0., ell*ell, 2*ell*ell, 1+ell*ell, 2., 3.]:
            verify(H, ell, counts, errors, False)
            counts["boundary_inputs"] += 1
        if 0 < ell < 1:
            for u in [.005, .08, .25, .5, .8, .995]:
                verify(2*ell*ell+u*(1-ell*ell), ell, counts, errors, True)
    for H, ell in [(-1., .2), (1., -.1)]:
        try:
            solve(H, ell)
        except ValueError:
            counts["negative_inputs_rejected"] += 1
        else:
            raise AssertionError("negative cap accepted")
    rng = np.random.default_rng(SEED)
    for complex_case in (False, True):
        def random_factor():
            raw = rng.normal(size=(2, 2))
            if complex_case:
                raw = raw+1j*rng.normal(size=(2, 2))
            return raw*rng.uniform(.15, 1.)/np.linalg.norm(raw, 2)
        for _ in range(800):
            A, B = random_factor(), random_factor()
            X, Y = A @ B, B @ A
            H = float(np.sum(abs(X)**2))
            ell = float(np.linalg.svd(Y, compute_uv=False)[1])
            V, _, _, _, _ = verify(H, ell, counts, errors, False)
            check(errors, "random_trace", abs(np.trace(X))-V)
            counts["complex_challenges" if complex_case else "real_challenges"] += 1
    return dict(status="pass", counts=counts, tolerance=TOL,
                max_absolute_or_excess=errors, examples=rows, seed=SEED,
                scope="Exact enclosures use the proved scalar reduction and uniqueness. "
                      "Finite grid and random checks do not prove global optimality.")


if __name__ == "__main__":
    print(json.dumps(main(), sort_keys=True, indent=2, allow_nan=False))
