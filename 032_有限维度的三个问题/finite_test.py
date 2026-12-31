"""Finite single-rank certificates. No input files or network required.

On a four-cycle take factors Q, I, C, I, measuring three consecutive
factors. At start 0 use only the Frobenius cap. At start 2 enforce a
rank-one residual cap. All remaining square budgets can be n.
"""
import json
from collections import Counter
from fractions import Fraction as F
from math import sqrt

import numpy as np


# B, n, delta, rho, alpha, certified strict lower bound for V/D
CASES = [
    (1, 2, "2/5", "39/16", "1443/1600", "1.022"),
    (2, 2, "1/2", "25/4", "17/20", "1.120"),
    (3, 2, "7/18", "369/20", "919/1000", "1.250"),
    (5, 2, "1/5", "144", "39/40", "1.367"),
    (8, 3, "3/10", "53", "19/20", "1.571"),
    (10, 4, "5/13", "109/4", "23/25", "1.6668"),
    (20, 6, "1/3", "539/10", "47/50", "2.107"),
    (50, 12, "8/25", "187/2", "47/50", "2.996"),
    (100, 21, "3/10", "148", "19/20", "4.006"),
    (256, 47, "2/7", "260", "19/20", "6.052"),
]


def exp_degree(B, t):
    """Strict lower polynomial bound: t * sum_{j=0}^k B^j/j! > 1."""
    u = s = F(1)
    for j in range(1, 4*B + 100):
        u *= F(B, j)
        s += u
        if s*t > 1:
            return j
    raise ArithmeticError("signal lower bound not established")


def exact_product(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def exact_pair(n, d, rho, t, H, E, counts):
    x = rho*d
    q = [[rho**(i+1-n) if i == j else F(0) for j in range(n)] for i in range(n)]
    c = [[t*rho**(n-1-i)*d**(j-i) if j >= i else F(0)
          for j in range(n)] for i in range(n)]
    u, v = exact_product(q, c), exact_product(c, q)
    assert sum(u[i][i] for i in range(n)) == n*t
    assert sum(z*z for row in u for z in row) == t*t*H
    for i in range(n):
        for j in range(n):
            assert u[i][j] == (t*d**(j-i) if i <= j else 0)
            assert v[i][j] == (t*x**(j-i) if i <= j else 0)
    if x > 1:
        assert sum((v[i][j]-t*x**(-i)*x**j)**2
                   for i in range(n) for j in range(n)) == t*t*E
        assert sum(z*z for row in c for z in row) < 1
    else:
        assert n == 2
        assert sum(z*z for row in v for z in row) == t*t*(E+1/E)
        assert v[0][0]*v[1][1]-v[0][1]*v[1][0] == t*t
    counts["exact_matrix_pairs"] += 1


def dense(n, d, rho, t, H, E, counts, err):
    def check(key, excess):
        v = float(excess)
        assert np.isfinite(v) and v <= 1e-8, (key, v)
        err[key] = max(err.get(key, 0.), v)

    r = np.arange(n)
    z = r[None, :] - r[:, None]
    eye = np.eye(n)
    q = np.diag(rho**(r+1.-n))
    c = (t / q.diagonal())[:, None] * np.triu(d**np.maximum(z, 0))
    f = [q, eye, c, eye]
    check("step", max(np.linalg.norm(m, 2) for m in f)-1)
    for i in range(4):
        a = f[i] @ f[(i+1)%4] @ f[(i+2)%4]
        check("whole_trace", abs(np.trace(a @ f[(i+3)%4])/(n*t)-1))
        if i == 0:
            check("total_square", abs(np.sum((a/t)**2)/H-1))
        if i == 2:
            # For long chains roundoff swamps tiny residuals in a direct SVD.
            # Check entries of the scaled product and the analytic residual.
            x = rho*d
            xp = x**z
            check("amplified_product", np.max(np.abs(a/t/xp - np.triu(np.ones_like(a)))))
            if n <= 6:
                sv = np.linalg.svd(a/t, compute_uv=False)
                check("svd_small", np.sum(sv[1:]**2)/E-1)
                counts["small_svd"] += 1
            if x > 1:
                check("analytic_residual", abs(np.sum(np.tril(xp,-1)**2)/E-1))
        counts["starts"] += 1
    h = sqrt(H-E)
    ell = sqrt(E/(n-1))
    # Place the diagonal in the common factor 0. Both measured segments see it.
    diag = np.diag(t*np.array([h]+[ell]*(n-1)))
    check("diagonal_step", np.max(diag)-1)
    check("diagonal_total", abs(np.sum((diag/t)**2)/H-1))
    check("diagonal_tail", abs(np.sum((diag.diagonal()[1:]/t)**2)/E-1))
    check("diagonal_trace", abs(np.trace(diag)/(t*(h+(n-1)*ell))-1))
    counts["dense_pairs"] += 1


def main():
    if not __debug__:
        raise RuntimeError("Run without Python optimization")
    counts, err, rows = Counter(), {}, []
    for B, n, ds, rs, alphas, target in CASES:
        d, rho, alpha, bound = map(F, (ds, rs, alphas, target))
        x = rho*d
        t = alpha*rho**(1-n)
        assert rho > 1 and 0 < d < 1 and 0 < alpha < 1
        degree = exp_degree(B, t)
        H = sum((n-j)*d**(2*j) for j in range(n))
        if B == 1:
            # Here x = y - 1/y. Singular values of J(x) are y and 1/y.
            y = F(8, 5)
            assert n == 2 and x == y-1/y
            E = 1/y**2
            # C=t [[rho,x],[0,1]]. Verify I-C^T C positive definite.
            assert (1-alpha**2)*(1-t*t*(1+x*x)) > (alpha*t*x)**2
            counts["two_by_two"] += 1
        else:
            assert x > 1 and alpha**2 <= (1-rho**-2)*(1-d*d)
            E = sum((n-j)*x**(-2*j) for j in range(1,n))
            counts["geometric"] += 1
        # D/t is exactly sqrt(H-E)+sqrt((n-1)E). The maximizing
        # largest coordinate is feasible and at least each tail coordinate.
        assert 0 < n*E < (n-1)*H and t*t*H <= 1
        h, z = H-E, (n-1)*E
        w = (n/bound)**2-h-z
        assert w > 0 and w*w > 4*h*z
        counts["exact_signal"] += 1
        counts["exact_ratio"] += 1
        if n <= 12:
            exact_pair(n, d, rho, t, H, E, counts)
        dense(n, float(d), float(rho), float(t), float(H), float(E), counts, err)
        rows.append(dict(B=B, n=n, delta=ds, rho=rs, alpha=alphas,
                         t=str(t), H=str(H), E=str(E), exp_degree=degree,
                         ratio_strictly_above=target))
        counts["cases"] += 1
    return dict(status="pass", counts=counts, tolerance=1e-8,
                max_absolute_or_excess=err, tests=rows)


if __name__ == "__main__":
    print(json.dumps(main(), indent=2, sort_keys=True))
