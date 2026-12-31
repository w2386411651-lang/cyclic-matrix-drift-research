"""Offline finite checks of (R5)-(R7). Python 3.12, NumPy.

The proposed contradiction has no feasible sample. To avoid vacuous tests,
set eta=max(0,T-a*r*t**2-sum(z)) for each feasible diagonal control. The
same proof uses S+2*eta, J0+(2*C+6)*eta, W+(2+(2*C+6)*t)*eta, and the
outside-union estimate adds eta to that modified J0. These formulas reduce
to the paper's bounds for eta=0. No global diagonal optimizer is claimed.
The matrix checks use binary floats. Scalar checks use Decimal, not intervals.
Larger t controls test intermediate inequalities, not the small-t theorem.
"""
from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction
from math import ceil, prod
import json
import numpy as np

counts = Counter()
errors = {}
TOL = 1e-8
ONE = D(1)
HALF = ONE/2


def check(label, err):
    """Signed excess for inequalities, absolute error for identities."""
    bound = 1e-10 if isinstance(err, D) else TOL
    v = float(err)
    assert np.isfinite(v) and v <= bound, (label, err)
    errors[label] = max(errors.get(label, 0.), v)


def layout(k, g, delta, offset, shrink):
    # Each start indicates the omitted interval. Its observation starts g later.
    def arc(i, length):
        return tuple((i+j) % k for j in range(length))
    assert g+1 <= delta <= k-g-1
    A, B = offset % k, (offset+delta) % k
    P, Q = (A-g//2) % k, (B-(g-1)//2) % k
    holes = {i: arc(i,g) for i in range(k)}
    seen = {i: arc(i+g,k-g) for i in range(k)}
    assert A in holes[P] and B in holes[Q]
    assert set(holes[P]).isdisjoint(holes[Q])
    outside = set(range(k))-set(holes[P])-set(holes[Q])
    C = [i for i in range(k) if A not in holes[i] and B not in holes[i]]
    if shrink:
        for i in C.copy():
            if outside <= {j for v in C if v != i for j in holes[v]}:
                C.remove(i)
    assert 1 <= len(C) <= k
    assert outside <= {j for i in C for j in holes[i]}
    assert all(set(holes[i]).isdisjoint(seen[i]) for i in range(k))
    counts["layouts"] += 1
    counts["covered_positions"] += len(outside)
    counts["wraparound"] += int(P+g > k or Q+g > k)
    return k,g,A,B,P,Q,holes,seen,outside,C


def params(n,r,t):
    s = ONE-t
    x = HALF*(1-s*s)
    mu = ((4*s*s+x*x).sqrt()-x)/2
    H = n-2*r+r*(2*s*s+x*x)
    T = n-2*r*t+r*t*t/4
    assert 0 < s*s < mu < s < 1
    check("mu_prefix", 3*t/2-t*t-(1-mu))
    check("H_majorant", H-(n-4*r*t+3*r*t*t))
    return s,mu,H,T


def physical(layout,n,r,t,rect):
    k,g,A,B,P,Q,holes,seen,outside,C = layout
    s,mu,H,T = params(n,r,t)
    sizes = [n+((i+A)%4 if rect else 0) for i in range(k)]
    assert min(sizes)==n
    R = np.array([[.5,-np.sqrt(.75)],[np.sqrt(.75),.5]])
    a = np.diag([1.,float(s)])
    b = R @ a @ R.T
    steps = []
    for i,m in enumerate(sizes):
        M = np.zeros((m,sizes[(i+1)%k]))
        M[:n,:n] = np.eye(n)
        if i in (A,B):
            for j in range(0,2*r,2):
                M[j:j+2,j:j+2] = a if i==A else b
        check("contractions", np.linalg.svd(M,compute_uv=False)[0]-1.)
        steps.append(M)
    counts["rectangular" if rect else "square"] += 1
    counts["multiple_blocks"] += int(r>1)
    counts["unmodified_coordinates"] += n-2*r
    for i,path in seen.items():
        factors = [j for j in path if j in (A,B)]
        tag = {(A,):"A",(B,):"B",(A,B):"AB",(B,A):"BA"}[tuple(factors)]
        counts["observed_"+tag] += 1
        M = np.eye(sizes[path[0]])
        for j in path:
            M = M @ steps[j]
        sv = np.linalg.svd(M,compute_uv=False)
        target = s if len(factors)==1 else mu
        tail = sv[n-r:] @ sv[n-r:]
        check("actual_rank_tail",abs(tail-float(r*target*target)))
        check("rank_n_padding",sum(sv[n:]))
        counts["surplus_singular_values"] += len(sv)-n
        if i in (P,Q):
            assert len(factors)==1
            counts["special_tail_budgets"] += 1
        if i in C:
            assert len(factors)==2
            check("covered_frobenius", abs(np.sum(M*M)-float(H)))
            counts["covered_tail_and_total"] += 1
        check("relaxed_total",np.sum(M*M)-n)
        for j in holes[i]:
            M = M @ steps[j]
        check("full_trace",abs(np.trace(M)-float(T)))
        counts["full_starts"] += 1


def controls(layout,n,r,t):
    k,g,A,B,P,Q,holes,seen,outside,C = layout
    s,mu,H,T = params(n,r,t)
    # Masks can overlap partially or completely. A separate control spends
    # both rank budgets exactly with disjoint masks and split spectral levels.
    for p in sorted({0,r//2,r}):
        M = [[ONE]*n for _ in range(k)]
        for j in range(r):
            # Overlap concentrates losses. Offset its excess total norm.
            M[A][j] = s-2*t*t/s if j<p else mu
            M[B][j+r-p] = s
        yield "masks",M
    if r%2==0:
        z = (2*s*s-mu*mu).sqrt()
        assert mu<z<1
        M = [[ONE]*n for _ in range(k)]
        for i in range(r):
            M[A][2*i] = M[B][2*i+1] = mu if i<r//2 else z
        yield "split",M
    for kind in ("coverage","zero"):
        M = [[ONE]*n for _ in range(k)]
        for j in range(r):
            M[A][j] = mu
            M[B][j+r] = s
        for i in sorted(outside):
            M[i][(i+g)%n] = ONE-t*(1+i%4)/4
        if kind=="zero":
            i=min(outside)
            M[i][0],M[i][1] = D(0),D("0.2")
        yield kind,M


def diagnostic(layout,n,r,t,kind,M,high):
    k,g,A,B,P,Q,holes,seen,outside,cover = layout
    C = len(cover)
    a = ONE/(64*(C+41))
    s,mu,H,T = params(n,r,t)
    def row(ix):
        return [prod((M[i][j] for i in ix),start=ONE) for j in range(n)]
    def bottom(v):
        return set(sorted(range(n),key=lambda j:(v[j],j))[:r])
    def sq(v):
        return sum(x*x for x in v)
    z,x,y,e = row(range(k)),row(seen[P]),row(seen[Q]),row(sorted(outside))
    I,J = bottom(x),bottom(y)
    p = len(I&J)
    counts["intersect_none" if p==0 else "intersect_full" if p==r else "intersect_some"] += 1
    counts["control_"+kind] += 1
    counts["small_t_controls" if high else "relaxed_t_controls"] += 1
    for V,indices in ((x,I),(y,J)):
        check("special_feasible",sq(V[j] for j in indices)-r*s*s)
        check("bottom_deficit",r*t-sum(1-V[j] for j in indices))
    u = [1-v for v in z]
    order = sorted(range(n),key=lambda j:(-u[j],j))
    v = [D(0)]*n
    for i,j in enumerate(order[:2*r]):
        v[j] = 3*t/2 if i<r else t/2
    U1,U2 = sum(u),sq(u)
    rt2 = r*t*t
    eta = max(D(0),T-a*rt2-sum(z))
    K = D("2.5")+2*a
    S = K*rt2+2*eta-U2
    check("U1",U1-(2*r*t-(ONE/4-a)*rt2+eta))
    check("S_nonnegative",-S)
    G = sum(z[j]*(1-e[j]) for j in range(n))
    Z = sq(u[j] for j in I&J)
    J0 = (3*C+9)*rt2+(2*C+6)*eta
    W = (2*a+(3*C+11)*t)*rt2+(2+(2*C+6)*t)*eta
    for i in cover:
        w,b = row(seen[i]),row(holes[i])
        check("covered_feasible_tail",sq(w[j] for j in bottom(w))-r*mu*mu)
        check("covered_feasible_total",sq(w)-H)
        check("total_slack",sq(w)-sq(z)-S)
        for j in range(n):
            if z[j]>=HALF:
                check("coverage_coordinate",z[j]*(1-b[j])-(w[j]**2-z[j]**2))
                counts["large_coordinates"] += 1
    for j in range(n):
        check("joint_identity",abs(x[j]*y[j]-z[j]*e[j]))
        if z[j]<HALF:
            counts["small_coordinates"] += 1
            check("small_entry",2*u[j]**2-3*(u[j]-v[j])**2)
    check("G_initial",G-(C*S+2*U2))
    check("R6_union",2*r*t-sum(u[j] for j in I|J)-G-Z)
    check("R6_budget",G+Z-J0)
    check("outside_union",sum(u[j] for j in range(n) if j not in I|J)-J0-eta)
    first = sum(u[j] for j in order[:r])
    both = sum(u[j] for j in order[:2*r])
    check("prefix_r",r*(1-mu)-first)
    check("prefix_2r",2*r*t-J0-both)
    lhs = sq(u[j]-v[j] for j in range(n))+S
    check("R7_identity",abs(lhs-((5+2*a)*rt2+2*eta-t*both-2*t*first)))
    check("R7_budget",lhs-W)
    assert len(set(order[:2*r])-(I|J))>=p
    check("intersection_count",p*t*t/4-W-t*(J0+eta))
    check("intersection_payment",t*(J0+eta)-W)
    check("Z_refined",Z-38*W)
    check("G_refined",G-C*S-3*W)
    check("necessary_gap",(ONE/4-a)*rt2-eta-G-Z)
    check("gap_upper",G+Z-(C+41)*W)
    if high:
        # Evaluate the very small difference after dividing by r*t^2.
        check("R5_scaled",a-(T-sum(z))/rt2)
        check("contradiction_constant",(C+41)*(2*a+(3*C+11)*t)-D(3)/64)
        assert ONE/4-a>D(3)/64 and eta>0
        if kind=="split":
            assert 0 < (T-sum(z))/rt2 < 1
            counts["quadratic_split"] += 1


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    with localcontext() as ctx:
        ctx.prec = 90
        for k,g in ((4,1),(6,2),(7,2),(8,3),(9,2),(12,5),(13,1),(17,4),(23,9)):
            for case in range(3):
                delta = (g+1,k//2,k-g-1)[case]
                L = layout(k,g,delta,(0,k-1,k//2)[case],case==2)
                C = len(L[-1])
                a = ONE/(64*(C+41))
                t0 = a/(3*C+11)
                for n,r in ((2,1),(4,2),(7,2),(9,3),(12,6),(17,5)):
                    for t in (t0,t0/1000,D("0.01")):
                        high = t<=t0
                        physical(L,n,r,t,case!=0)
                        for kind,M in controls(L,n,r,t):
                            diagnostic(L,n,r,t,kind,M,high)
                for n in (2,3,4,5,7,18,61,256,1001,1000003):
                    for scale in (Fraction(1,2),Fraction(1,4),Fraction(1,100),Fraction(1,10**16)):
                        # b/t0 is exact, including at integral ceiling boundaries.
                        r = ceil(n*scale/2)
                        b = t0*scale.numerator/scale.denominator
                        t = n*b/(2*r)
                        assert 1<=r<=n//2
                        check("small_signal_t",t-t0)
                        _,_,_,T = params(n,r,t)
                        check("trace_threshold",n*(1-b)-T)
                        check("uniform_lower",a/8*min(n*b*b,2*t0*b)-a*r*t*t/n)
                        counts["rank_rounding"] += 1
                        counts["quadratic_branch" if n*scale<=2 else "linear_branch"] += 1
    return dict(status="pass",counts=dict(counts),tolerance=TOL,
                max_absolute_or_excess=errors,decimal_precision=90,
                scope="Finite matrix and slack-extended diagonal checks. Scalar rank rounding up to n=1000003. No global optimization.")


if __name__=="__main__":
    print(json.dumps(main(),sort_keys=True,indent=2))
