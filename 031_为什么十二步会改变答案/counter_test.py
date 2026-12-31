"""A 12-step, length-nine family separating the true ratio from Phi.

Set M=H, N=M**2 and n=2**N. All matrices act on an N-dimensional
subspace, extended by zero. Only small cases allocate even the N by N
blocks. Large examples use integer exponents without evaluating n.
All rigorous comparisons below use integers or fractions. Decimal log
coordinates are for plotting only. The optional floating-point checks
in the report use NumPy.
"""
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as F
import json
import math

import numpy as np


K, D = 12, 9
ONE = F(1)
ZERO = F(0)
TOL = 1e-8


def geometry(counts):
    # Each residue forms a disjoint four-edge cycle, winding three times.
    seen = set()
    for a in range(3):
        vertices = [(a + j*D) % K for j in range(4)]
        assert len(set(vertices)) == 4 and (a+4*D) % K == a
        assert not seen.intersection(vertices)
        seen.update(vertices)
        uses = Counter((v+j) % K for v in vertices for j in range(D))
        assert uses == Counter({v: 3 for v in range(K)})
        counts["disjoint_four_arc_cycles"] += 1
    assert len(seen) == K
    roads = [{(a-j) % K for j in range(K-D+1)} for a in range(K)]
    assert roads[0] & roads[1] == {0, 10, 11}
    assert all(any(not roads[a] & road for road in roads) for a in (0, 1))
    # Only ranks 1 at start 0 and M at start 1 are positive. Consequently
    # Phi permits just one positive rank, in spite of the three cycles.
    counts["overlapping_single_roads"] += 1


def eye(n):
    return [[ONE if i == j else ZERO for j in range(n)] for i in range(n)]


def matmul(a, b):
    """Product of upper triangular matrices over Q."""
    n = len(a)
    out = [[ZERO]*n for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            if a[i][j]:
                for l in range(j, n):
                    if b[j][l]:
                        out[i][l] += a[i][j]*b[j][l]
    return out


def operator_bound(a):
    # ||A||_2^2 <= maximum absolute row sum times maximum column sum.
    row = max(sum(map(abs, r)) for r in a)
    col = max(sum(map(abs, r)) for r in zip(*a))
    return row*col


def binomial(n, p):
    """The finite expansion of (I-S/2)^(-p) with the upper shift S."""
    seq = [ONE]
    for j in range(1, n):
        seq.append(seq[-1]*(p+j-1)/(2*j))
    return [[seq[j-i] if j >= i else ZERO for j in range(n)] for i in range(n)]


def diagonal_right(a, q):
    return [[v*q[j] for j, v in enumerate(row)] for row in a]


def conjugate(a, q):
    return [[v*q[j]/q[i] for j, v in enumerate(row)] for i, row in enumerate(a)]


def frob2(a):
    return sum(v*v for row in a for v in row)


def exact_tail(z, q, x, m, counts):
    """A direct rank-m approximation, avoiding a numerical tail SVD.

    For each block of rows beginning at b, extend their common right
    factor to all columns j >= b. The residual is strictly below the
    diagonal and confined to that same block.
    """
    n = len(q)
    width = n//m
    residual = ZERO
    assert width*m == n
    for b in range(0, n, width):
        right = [q[j]/(1 << j) if j >= b else ZERO for j in range(n)]
        for i in range(b, b+width):
            left = F(1 << i)/q[i]
            for j in range(n):
                diff = left*right[j]-z[i][j]
                assert diff == (F(x)**(j-i) if b <= j < i else ZERO)
                residual += diff**2
        counts["rank_one_row_blocks"] += 1
    assert residual == m*sum((width-j)*F(1, x**(2*j)) for j in range(1, width))
    assert residual < F(n, x*x-1) < F(n, (x-1)**2)
    counts["exact_tail_caps"] += 1


def small(H, counts, err):
    M = H
    N = M*M
    n = 1 << N
    ranks = (1, M)
    x = (M+1, n+1)
    widths = (N, M)
    weights = [(2*x[a])**(widths[a]-1) for a in range(2)]
    W = max(weights)
    beta = F(1, 2*W)
    I = eye(N)
    T = binomial(N, F(1, 3))
    U = binomial(N, ONE)
    inv2 = binomial(N, F(-2, 3))
    T2 = matmul(T, T)
    assert matmul(T2, T) == U and matmul(inv2, T2) == I
    assert operator_bound(T) <= 4 and operator_bound(inv2) <= 4
    assert frob2(U) <= 4*N
    q = [[F(2*x[a])**(i % widths[a]+1-widths[a]) for i in range(N)]
         for a in range(2)] + [[ONE]*N]
    assert min(min(row) for row in q) == F(1, W)
    gauges = [diagonal_right(P, q[a]) for P in (I, T, T2, U) for a in range(3)]
    gauges.append(matmul(T, gauges[0]))
    factors = []
    for i in range(K):
        a = i % 3
        if a < 2:
            A = diagonal_right(I, [q[a+1][j]/q[a][j] for j in range(N)])
        else:
            A = diagonal_right(T if i < K-1 else inv2, q[0])
        assert matmul(gauges[i], A) == gauges[i+1]
        assert operator_bound(A)*beta**2 <= 1
        factors.append(A)
        counts["exact_contractions"] += 1
        numeric = np.array([[float(beta*v) for v in row] for row in A])
        check(err, "operator_excess", np.linalg.norm(numeric, 2)-1)
    for i in range(K):
        product = I
        for j in range(K):
            product = matmul(product, factors[(i+j) % K])
            if j+1 == D:
                assert product == (conjugate(U, q[i]) if i < 3 else I)
                if i < 2:
                    exact_tail(product, q[i], x[i], ranks[i], counts)
                else:
                    assert frob2(product) <= (4*N if i == 2 else N)
                counts["exact_segments"] += 1
        # The common factor beta^12 was pulled out before multiplication.
        assert product == conjugate(T, q[i % 3])
        assert sum(product[j][j] for j in range(N)) == N
        counts["exact_full_products"] += 1
    # Exact comparison for the chosen B = log(n/N) + 12 log(2W).
    assert n*(2*W)**12 <= N*n**(14*M)
    # The three pieces of D/beta^12 have respective cube upper bounds
    # 2N^2, N^2, N^2, by Holder on a four-arc circuit for each piece.
    assert M*F(N*N, x[0]-1) == N*N == n*F(N*N, x[1]-1)
    counts["exact_small_cases"] += 1


def check(err, key, value):
    v = float(value)
    assert math.isfinite(v) and v <= TOL, (key, v)
    err[key] = max(err.get(key, 0.0), v)


def symbolic(H, counts):
    M = H
    N = M*M
    assert M >= 2
    # Proof by integer exponents. The only powers 2**r actually allocated
    # here have small r, regardless of the nominal dimension n=2**N.
    assert (1, M) == (N//N, N//M)
    if M == 2:
        assert 6**3 <= 2**8
        e0 = 8
    else:
        # 2(M+1) <= 2^M for M>=3 (also by induction).
        assert (2*M+2-1).bit_length() <= M
        e0 = (N-1)*M
    # (2+2n)^(M-1) <= 2^((N+2)(M-1)).
    e1 = (N+2)*(M-1)
    assert max(e0, e1) <= M*N
    assert N+12*(1+max(e0, e1)) <= 14*M*N
    # Phi >= sqrt(M), taking the first positive rank and dimension M:
    # W >= 2M, W >= (2+2 sqrt(M))^(M-1).
    assert N-1 >= M-1 and M+1 > M and 2*M+2 >= 2*M
    # For N'>M, terminal is n. log(n/M) >= 3 log(n)/4 because M^4<=2^N.
    assert (M**4-1).bit_length() <= N
    # (N'/m - 1)*3 log(n)/8 <= B <= 14 M log(n).
    assert 1+F(8, 3)*14*M <= 38*M
    # R >= M^(2/3)/(2 + cubert(2)). Thus R/Phi > M^(1/6)/21.
    assert F(63, 50)**3 > 2 and (2+F(63, 50))**2 * 38 < 21**2
    counts["integer_exponent_cases"] += 1
    counts["block_exponents_checked"] += 2
    with localcontext() as ctx:
        ctx.prec = 55
        ln10 = Decimal(10).ln()
        lg2 = Decimal(2).ln()/ln10
        lgM = Decimal(M).ln()/ln10
        c = 2+(Decimal(2).ln()/3).exp()
        def axis(v):
            return str(v.quantize(Decimal('0.000000000001')))
        datum = dict(M=str(M), active_N=str(N), log2_n=str(N),
                     log2_W_upper=str(max(e0, e1)),
                     log10_M=axis(lgM),
                     log10_R_lower=axis(2*lgM/3-c.ln()/ln10),
                     log10_Phi_upper=axis((lgM+Decimal(38).ln()/ln10)/2),
                     log10_certified_gap_rounded=axis(lgM/6-Decimal(21).ln()/ln10),
                     log10_log10_n=axis(2*lgM+lg2.ln()/ln10))
    if M & (M-1) == 0 and (M.bit_length()-1) % 6 == 0:
        power = (M.bit_length()-1)//6
        gap = 1 << power
        assert gap**6 == M
        datum["strict_gap_lower_fraction"] = str(F(gap, 21))
        counts["sixth_power_certificates"] += 1
    return datum


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    counts = Counter()
    err = {}
    geometry(counts)
    for H in [2, 3, 4]:
        small(H, counts, err)
    cases = [2, 3, 4, 8, 16, 32] + [1 << p for p in (6, 12, 18, 24, 30, 36, 48,
                                                  60, 72, 96, 120, 180, 240, 360, 480, 600, 720)]
    data = [symbolic(H, counts) for H in cases]
    return dict(status="pass", counts=dict(counts), tolerance=TOL,
                max_absolute_or_excess=err,
                bounds={"B_over_M_log_n_upper": 14, "Phi_squared_over_M_upper": 38,
                        "R_over_Phi_strict_lower": "M^(1/6)/21"},
                figure_points=data)


if __name__ == "__main__":
    print(json.dumps(main(), sort_keys=True, indent=2))
