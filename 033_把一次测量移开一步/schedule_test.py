"""Exact upper certificates for the shifted-scale contradiction.

Natural logs. Write A=log B, L=log^(h-1) B. We do NOT construct the tower B.
Each test is uniform for L >= L0, hence includes the finite choice L=L0.
The inequalities use fractions only. A separate 80-digit Decimal calculation
at k=6,d=4,B=exp(1024) checks the original, unrelaxed coefficients.
"""
from collections import Counter
from decimal import Decimal as Dec, localcontext
from fractions import Fraction as F
from itertools import combinations
import json


counts, errors, ratios = Counter(), {}, {}


def check(name, condition):
    if not condition:
        raise AssertionError(name)
    counts[name] += 1
    errors[name] = 0


def strict(name, ratio):
    """Check RHS/(1+2T) < 1 *before* any decimal display conversion."""
    if not (0 <= ratio < 1):
        raise AssertionError((name, ratio))
    counts[name] += 1
    ratios[name] = max(ratios.get(name, F(0)), ratio)
    errors[name] = 0


def decimal_ceiling(t):
    """Report an upward rounding of a nonnegative rational."""
    scale = 10**15
    top = (scale*t.numerator + t.denominator-1)//t.denominator
    return f"{top//scale}.{top%scale:015d}"


def tiny(t):
    """Rational majorant of exp(-t), evaluated at the fixed lower endpoint."""
    if t < 0:
        raise AssertionError(t)
    return F(1, 1 << int(t))


def exponents(k, d):
    """A superset of all q from nonempty simple cycles.

    A cycle with p observations has length kw-(d-1)p in [p,k].
    If q=2, every actual simple cycle has p=w=1. The extra arithmetic
    candidates with p=w>1 need no additional values of q.
    """
    return sorted({F(2*w, p) for p in range(1, k+1) for w in range(1, p+1)
                   if p <= k*w-(d-1)*p <= k})


def certify(k, d, eps, delta, gamma, a, L):
    """Validate one (k,d) and a fixed tuple (eps,delta,gamma,a,L0).

    In the estimates below L denotes L0. For actual logs A>=L_actual>=L0,
    ell is between A/3 and A/2, and all r_i for i<h are <=log A<=ell,
    except negative r_0 which also satisfies r_0<=ell.

    1+2X+2T <= 2.001 B and 1+2(ell+T-r_i) <= 1+4A.
    The first follows from 2 exp(-A/2)+(1+A) exp(-A)<0.001.
    All products L_actual^m exp(-b L_actual) used here (m<=2) decrease
    once b L0>=2. We evaluate them at L0 *before* bounding exp by 2^x.
    """
    h = k//(k-d+1)
    theta = F(1, k)
    a1 = 1-delta
    check("parameter_domain", 2 <= h and 0 < gamma <= 1 and a >= 1 and
          0 < delta < 1 and a1*a1 > 2/(2+eps) and L >= max(100, 2+eps))
    check("small_X_remainder", 2*tiny(F(L, 2))+(1+L)*tiny(L) < F(1, 1000))
    check("ell_lower_domain", 2**(L//3) >= L)
    check("exponential_monotonicity", min(theta/3, delta, delta*a1)*L >= 2)
    for q in exponents(k, d):
        check("q_range", 1 < q <= 2)
        if q < 2:
            check("theta_gap", q <= 2-2*theta and 2-q-theta*(q-1) >= theta)

    C = F(2001, 1000)/(2+eps)
    small0 = tiny(theta*L/3)
    small1 = tiny(delta*L)
    # r_0=-theta ell; r_j <= (1-delta)A. The latter bounds both
    # the intermediate range and the threshold that excludes the cap n.
    head0 = C*L*a*small0
    mid = (1+4*L)*L*a*small1/(2+eps)
    strict("exclude_cap_n", L*a*small1/(2+eps))
    # psi(u)<=2 exp(q u) for 1<q<2, with no factor 2 for q=2.
    single = (head0+2*a*small0)/gamma
    strict("exclude_q0_below_two", single)
    mixed = k*k*(head0+(mid+2*a*tiny(2*theta*L/3))/gamma)
    for j in range(1, h+1):
        strict("exclude_intersecting_mixed_q", mixed)

    worst = max(single, mixed)
    for i, j in combinations(range(h+1), 2):
        # q_i=q_j=2, so K=1. Divide the head term by 1+2T.
        # If i=1 then r_j >= (1-delta)L. If i>=2, write
        # Y=log^(h+1-j) B. Then exp(r_i)<=Y^(1-delta) and log Y>=L.
        if i == 0:
            head = head0
        elif i == 1:
            head = C*a1/(a1*a1)
        else:
            head = C*L*a*small1/(a1*a1)
        # No division is needed for the two smaller terms. For j=1,
        # T=0 and the last term is exactly a1. Otherwise 2T-r_j=-delta r_j.
        last = a1 if j == 1 else a*tiny(delta*a1*L)
        bound = head+mid+last
        label = ("unit_pair_01" if j == 1 else "unit_pair_0j" if i == 0 else
                 "unit_pair_1j" if i == 1 else "unit_pair_ij")
        strict(label, bound)
        worst = max(worst, bound)
        counts["unit_pairs"] += 1
    counts["schedules"] += 1
    return worst


def finite_example():
    """Evaluate the unrelaxed ratios for a concrete two-level schedule."""
    with localcontext() as ctx:
        ctx.prec = 80
        one, two = Dec(1), Dec(2)
        k, d = 6, 4
        A = Dec(1024)
        B = A.exp()
        X = B+B.sqrt()
        P2 = 3*B/A
        ell = P2.ln()/2
        gamma, delta = Dec("0.01"), Dec("0.125")
        r = [-ell/k, Dec(0), (one-delta)*A]
        a = [Dec(100), one-delta, Dec(100)]
        half = [Dec(q.numerator)/q.denominator for q in exponents(k, d) if q < 2]
        direct = []

        def evaluate(i, j, q, T, K):
            # j=None denotes the first single-cycle test, with no middle part.
            b = i if j is None else j
            gi = gamma if j is None else one
            gj = gamma if q < two else one
            head = (1+2*X+2*T)*a[i]*r[i].exp()/(gi*P2)
            mid = Dec(0)
            if j is not None:
                check("finite_linear_range", ell+T >= r[i])
                mid = (1+2*(ell+T-r[i]))*a[j]*r[j].exp()/(gj*P2)
            Kq = (two/q)*(q/2-1).exp()
            tail = Kq*a[b]/gj*((q-2)*ell + q*T - (q-1)*r[b]).exp()
            value = K*(head+mid+tail)/(1+2*T)
            check("finite_direct_ratio", value < 1)
            direct.append(value)

        for q in half:
            evaluate(0, None, q, Dec(0), 1)
            for j in (1, 2):
                evaluate(0, j, q, Dec(0), k*k)
        for i, j in combinations(range(3), 2):
            T = Dec(0) if j == 1 else (1-delta)*r[j]/2
            evaluate(i, j, two, T, 1)
        return dict(k=k, d=d, B="exp(1024)", epsilon="1", delta="1/8", theta="1/6",
                    gamma_below_two="1/100", a=["100", "7/8", "100"],
                    direct_max_ratio_80_digit_arithmetic=str(max(direct)))


def main():
    suites = []
    for eps, delta, gamma, a, L, maxk in (
            (F(1), F(1, 8), F(1, 100), 100, 1024, 12),
            (F(1, 10), F(1, 50), F(1, 10**6), 10**5, 16384, 48)):
        current = []
        for k in range(4, maxk+1):
            for d in range((k+3)//2, k):
                current.append(certify(k, d, eps, delta, gamma, a, L))
        suites.append(dict(k_min=4, k_max=maxk, theta="1/k", epsilon=str(eps),
                           delta=str(delta), gamma_below_two=str(gamma),
                           a_except_index_1=a, iterated_log_lower_bound=L,
                           schedules=len(current), certified_ratio_upper=decimal_ceiling(max(current))))
    example = finite_example()
    print(json.dumps(dict(status="pass", counts=counts, tolerance=0,
                          max_absolute_or_excess=errors, suites=suites,
                          certified_ratio_upper={k: decimal_ceiling(v) for k, v in ratios.items()},
                          example=example), sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
