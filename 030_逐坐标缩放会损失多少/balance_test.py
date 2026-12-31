"""Finite, offline checks for balanced cyclic products of real contractions.

Each observation starts immediately after the omitted factor. The full product
has Frobenius budget n*q^2 at omission 0. At every other omission its segment
has total squared budget q^2*(n-1+exp(2*L_i)) and squared rank-one residual
budget (n-1)*q^2. The diagonal witnesses are checked against the same budgets.
Includes independent sampled checks of the reduced scalar objective, not a
proof of its global optimum. All spectral computations are binary64.
"""
from collections import Counter
from fractions import Fraction as F
from math import exp, expm1, fsum, isfinite, log1p
from random import Random
import json
import numpy as np

TOL = 1e-8
SEED = 12302026
SCALES = (0.0002, 0.0125, 0.15, 0.9, 2.4, 4.0)


def check(err, key, x):
    x = float(x)
    assert isfinite(x) and x <= TOL, (key, x)
    err[key] = max(err.get(key, 0.0), x)


def packed(n, t):
    return np.array([float(max(0, min(1, t-i))) for i in range(n)])


def balanced(n, weights, L, count, err):
    """Downdate in the old eigenbasis, keeping exact rational step locations."""
    eye = np.eye(n)
    basis = eye.copy()
    X, invroot, prefix = eye.copy(), eye.copy(), eye.copy()
    factors = [eye.copy()]
    t = F(0)
    for w in weights:
        j = int(t)
        f = t-j
        z = np.zeros(n)
        if f+w <= 1:
            z[j] = (exp(-2*L*float(f))*(-expm1(-2*L*float(w))))**0.5
            newbasis = basis
            count['one_axis'] += 1
        else:
            # diag(a,1) - zz^T has eigenvalues c,d, where c<=a<=d<=1.
            a, c, d = [exp(-2*L*float(x)) for x in (f,1,f+w-1)]
            assert 0 < c <= a <= d < 1
            z[j] = ((a-c)*(d-a)/(1-a))**0.5
            z[j+1] = ((1-c)*(1-d)/(1-a))**0.5
            local = z[j:j+2]
            vals, Q = np.linalg.eigh(np.diag([a,1.])-np.outer(local,local))
            check(err,'interlacing',max(abs(vals-[c,d])))
            newbasis = basis.copy()
            newbasis[:,j:j+2] = basis[:,j:j+2] @ Q
            count['two_axes'] += 1
            count['two_axes_unit_step'] += int(w == 1)
        t += w
        newexp = packed(n,t)
        roots = np.exp(-L*newexp)
        root = (newbasis*roots) @ newbasis.T
        Xnext = root @ root
        v = basis @ z
        check(err,'rank_one_update',np.linalg.norm(X-Xnext-np.outer(v,v)))
        check(err,'prefix_spectrum',max(abs(np.linalg.eigvalsh(Xnext)-roots**2)))
        A = invroot @ root
        prefix = prefix @ A
        check(err,'actual_prefix',np.linalg.norm(prefix @ prefix.T-Xnext))
        target = np.ones(n)
        target[-1] = exp(-L*float(w))
        check(err,'single_step',max(abs(np.linalg.svd(A,compute_uv=False)-target)))
        factors.append(A)
        invroot = (newbasis/roots) @ newbasis.T
        X, basis = Xnext, newbasis
        count['positive_steps'] += 1
    assert t == n
    return factors


def audit(factors, weights, L, expected, tag, count, err):
    """Compute every cyclic segment directly, not by the inverse formula."""
    n, k = len(factors[0]), len(factors)
    q = exp(-L)
    for A in factors:
        check(err,'operator_excess',np.linalg.norm(A,ord=2)-1)
    full = np.eye(n)
    for A in factors:
        full = full @ A
    check(err,tag+'_product',np.linalg.norm(full/q-expected))
    check(err,tag+'_trace',abs(np.trace(full/q)-np.trace(expected)))
    for i in range(k):
        segment = np.eye(n)
        for j in range(1,k):
            segment = segment @ factors[(i+j)%k]
        sv = np.linalg.svd(segment/q,compute_uv=False)
        b = exp(L*float(weights[i-1])) if i else 1.0
        budget = (n-1)+b*b
        check(err,tag+'_frobenius_excess',float(sv @ sv)/budget-1)
        if i:
            check(err,tag+'_tail_excess',float(sv[1:] @ sv[1:])/(n-1)-1)
            count[tag+'_rank_checks'] += 1
        if tag == 'balanced':
            target = np.ones(n)
            target[0] = b
            check(err,'normalized_segment_spectrum',max(abs(sv-target)))
            check(err,'cyclic_product',np.linalg.norm(segment @ factors[i]/q-np.eye(n)))
        count[tag+'_observations'] += 1
    count[tag+'_cases'] += 1


def subset(weights):
    # The exact smaller side of a closest partition has total at most one.
    m = len(weights)
    best, team = F(0), set()
    for mask in range(1<<m):
        take = {i for i in range(m) if (mask>>i)&1}
        s = sum((weights[i] for i in sorted(take)), F(0))
        if best < s <= 1:
            best, team = s, take
    return 1-best, team


def mixed(weights, L, team, gap, count, err):
    m = len(weights)
    u = exp(-L*float(gap)/m)
    factors = [np.diag([u,1.])]
    for i,w in enumerate(weights):
        if i in team:
            factors.append(np.diag([u*exp(-L*float(w)),1.]))
        else:
            beta = exp(-L*float(w/(1+gap)))
            check(err,'second_axis_floor',exp(-L*float(w))-beta)
            factors.append(np.diag([u,beta]))
    audit(factors,weights,L,np.diag([u,1.]),'mixed',count,err)


def threshold(weights):
    small = F(0)
    for j,w in enumerate(sorted(weights)):
        h = len(weights)-j
        assert h > 1
        c = (1-small)/(h-1)
        if c <= w:
            assert sum(min(c,t) for t in weights) == 1+c
            return c
        small += w
    raise AssertionError('no threshold')

def scalar(x, lengths, L):
    u2m1 = expm1(2*x)
    S = -0.5*log1p(-u2m1)
    theta = [-0.5*log1p(expm1(2*a)-u2m1) if a < x else 0. for a in lengths]
    Y = (L+S+fsum(theta))/len(lengths)
    return max(S,Y),S,theta,Y


def same_direction(weights, L, count, err):
    m = len(weights)
    lengths = [L*float(w) for w in weights]
    c = float(threshold(weights))
    xc = 0.5*log1p(-expm1(-2*c*L))

    def stop(x):
        y,S,th,Y = scalar(x,lengths,L)
        derivative = (exp(2*(x+S))+fsum(exp(2*(x+t)) for t in th if t>0))/m
        return S >= Y or derivative >= exp(x+y)

    lo, hi = 0., xc
    for _ in range(75):
        x = (lo+hi)/2
        if stop(x):
            hi = x
        else:
            lo = x
    x = (lo+hi)/2
    y,S,theta,Y = scalar(x,lengths,L)
    assert 0 < x <= xc and x < c*L
    count['resource_stop' if Y > S+1e-10 else 'balance_stop'] += 1
    count['positive_thresholds'] += sum(t>0 for t in theta)
    # Proportional fill is a feasible split within both boxes.
    caps_x = [max(a-x,0.) for a in lengths]
    caps_y = [max(y-t,0.) for t in theta]
    check(err,'first_capacity',L-x-fsum(caps_x))
    check(err,'second_capacity',L+S-fsum(caps_y))
    factors = [np.diag([1.,exp(S-y)])]
    for cx,cy in zip(caps_x,caps_y):
        factors.append(np.diag([exp(-cx*(L-x)/fsum(caps_x)),
                                exp(-cy*(L+S)/fsum(caps_y))]))
    u,v = exp(x),exp(-y)
    audit(factors,weights,L,np.diag([u,v]),'same',count,err)
    # Sample both sides of the optimum and all activation boundaries.
    xs = [xc*i/200 for i in range(201)]+[a for a in lengths if a<xc]
    for t in xs:
        trial_y = scalar(t,lengths,L)[0]
        check(err,'sampled_scalar_excess',exp(t)+exp(-trial_y)-(u+v))
        count['scalar_samples'] += 1
    if exp(xc+c*L) < m/(m-1):
        check(err,'high_signal_branch',abs(Y-S))
        z = exp(-2*S)
        rhs = exp(-2*L)
        for a in lengths:
            rhs *= min(1.,expm1(2*a)+z)
        check(err,'high_signal_polynomial',abs(z**(m-1)-rhs))
        count['small_signal_cost'] += 1


def layouts(n,rng):
    # Positive rational weights, with both exact boundaries and crossings.
    yield [F(n,n+1)]*(n+1)
    yield [F(1,2),F(1),F(1,2)]+[F(1)]*(n-2)
    yield [F(1,3),F(2,3)]*n
    for m in (n+2,n+4,2*n+1):
        bins = [1]*m
        for _ in range(n*31-m):
            choices = [i for i,x in enumerate(bins) if x<31]
            bins[rng.choice(choices)] += 1
        yield [F(x,31) for x in bins]
    if n == 2:
        yield [F(19,20),F(19,20),F(1,10)]
        yield [F(4,5),F(4,5),F(2,5)]
        yield [F(1,8),F(1,8),F(3,4),F(1)]
        yield [F(3,4),F(3,4),F(1,2)]
        yield [F(2,9)]*9


def main():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    rng = Random(SEED)
    err, count = {}, Counter()
    for n in range(2,9):
        count['dimensions'] += 1
        for weights in layouts(n,rng):
            assert sum(weights) == n and all(0<w<=1 for w in weights)
            count['layouts'] += 1
            if n == 2:
                gap, team = subset(weights)
                count['exact_partition' if not gap else 'nonzero_gap'] += 1
            for L in SCALES:
                factors = balanced(n,weights,L,count,err)
                audit(factors,weights,L,np.eye(n),'balanced',count,err)
                if n == 2:
                    mixed(weights,L,team,gap,count,err)
                    same_direction(weights,L,count,err)
    assert min(count[k] for k in ('one_axis','two_axes','two_axes_unit_step',
                  'resource_stop','balance_stop','exact_partition','nonzero_gap')) > 0
    print(json.dumps(dict(status='pass',counts=count,tolerance=TOL,
             max_absolute_or_excess=err,seed=SEED,scales=SCALES),indent=2,sort_keys=True))


if __name__ == '__main__':
    main()

