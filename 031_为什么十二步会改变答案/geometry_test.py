"""Finite tests of cycle geometry, lifted factors, and the diagonal partition.

Only NumPy and the Python standard library are required.  All cases are
deterministic.  Matrix products are checked on the N-dimensional active
space.  Any larger ambient dimensions just add zero rows and columns.
"""
from collections import Counter
from itertools import combinations
import json
from math import ceil, log, sqrt

import numpy as np


TOL = 1e-8
SEED = 30123012
rng = np.random.default_rng(SEED)
counts = Counter()
errors = {}


def as_bound(name, excess):
    excess = float(np.max(np.asarray(excess)))
    if not np.isfinite(excess) or excess > TOL:
        raise AssertionError((name, excess))
    errors[name] = max(0., errors.get(name, 0.), excess)


def close(name, actual, target):
    target = np.asarray(target)
    rel = np.linalg.norm(np.asarray(actual) - target) / max(1., np.linalg.norm(target))
    as_bound(name, rel)


def cycles(k, d):
    """Canonicalize at the smallest vertex, retaining each arc length."""
    def grow(v, path, seen):
        for step in (d, 1):
            u = (v + step) % k
            more = path + ((v, step),)
            if u == start:
                yield more
            elif u > start and not seen & (1 << u):
                yield from grow(u, more, seen | (1 << u))
    for start in range(k):
        yield from grow(start, (), 1 << start)


def signature(cycle, k, d):
    p = sum(s == d for _, s in cycle)
    distance = sum(s for _, s in cycle)
    assert distance % k == 0
    return p, len(cycle) - p, distance // k


def mask(cycle):
    return sum(1 << v for v, _ in cycle)


def geometry():
    for k in range(4, 16):
        for d in range((k + 3) // 2, k):
            counts['graphs'] += 1
            all_c = list(cycles(k, d))
            assert len(set(all_c)) == len(all_c)
            pure_step = 0
            entries = []
            for c in all_c:
                assert c[0][0] == min(v for v, _ in c)
                assert mask(c).bit_count() == len(c)
                assert all((v+s) % k == w for (v, s), (w, _) in zip(c, c[1:]+c[:1]))
                p, s, w = signature(c, k, d)
                if p == 0:
                    pure_step += 1
                    continue
                assert p < 2*w <= 2*p
                assert (w == p) == (p == 1)
                entries.append((mask(c), (p, s, w)))
            assert pure_step == 1
            counts['observation_cycles'] += len(entries)
            for (a, sig), (b, other) in combinations(entries, 2):
                counts['distinct_pairs'] += 1
                if a & b:
                    continue
                assert sig == other, (k, d, a, b, sig, other)
                p, s, w = sig
                counts['disjoint_pairs'] += 1
                if p == 1:
                    counts['single_pairs'] += 1
                elif s == 0:
                    counts['pure_multi_pairs'] += 1
                else:
                    counts['mixed_multi_pairs'] += 1


def pick(k, d, sig, size):
    options = [c for c in cycles(k, d) if len(c) == sig[0]+sig[1] and signature(c,k,d) == sig]

    def visit(start, used, selected):
        if len(selected) == size:
            return selected
        for j in range(start, len(options)):
            c = options[j]
            m = mask(c)
            if not m & used:
                z = visit(j+1, used | m, selected + [c])
                if z is not None:
                    return z
        return None

    result = visit(0, 0, [])
    assert result is not None
    return result


def matrices(N, w):
    S = np.eye(N, k=1)
    eye = np.eye(N)
    U = np.linalg.inv(eye - .5*S)
    T = eye.copy()
    coeff = 1.
    for j in range(1, N):
        coeff *= (1/w+j-1)/(2*j)
        T += coeff * np.eye(N, k=j)
    close('root', np.linalg.matrix_power(T, w), U)
    return T, U


def saw(N, m, rate):
    lengths = [N//m + int(i < N % m) for i in range(m)]
    q = np.array([rate**j for l in lengths for j in range(1-l, 1)])
    assert len(q) == N
    close('minimum_Q', np.min(q)*rate**(ceil(N/m)-1), 1.)
    keep = np.ones(N, dtype=bool)
    keep[np.cumsum([0]+lengths[:-1])] = False
    if N % m:
        counts['uneven_blocks'] += 1
    return np.diag(q), keep


def idx(i, length, k):
    return [(i+j) % k for j in range(length)]


def segment(A, i, length):
    x = np.eye(A[0].shape[0])
    for j in idx(i, length, len(A)):
        x = x @ A[j]
    return x


def singular(A):
    return np.linalg.svd(A, compute_uv=False)


def diagonal_partition(k, d, N, K, n, ranks, selected, marks, factors, w, p, xlist):
    """Check the Holder bound with non-nested heads and the true cutoff K."""
    beta = 1 - p/(2*w)
    damp = float(np.prod(factors))
    for _ in range(6):
        # Work relative to the scalar damping in each segment.
        a = rng.uniform(.5, 1.2, (k,n))*rng.choice([-1.,1.], (k,n))
        a[:, K:] = 0.
        a = np.minimum(np.abs(a), 1/factors[:,None])*np.sign(a)
        P = {v: np.abs(np.prod(a[idx(v,d,k)], axis=0))
             for c in selected for v,step in c if step == d}
        penalty = 1.
        for i, c in enumerate(selected):
            for v, step in c:
                if step != d:
                    continue
                cap = sqrt(N)
                cut = 0
                if v == marks[i] and i == 0:
                    cap *= 2
                if v == marks[i] and i > 0:
                    cap /= xlist[i-1]-1
                    cut = ranks[i-1]
                norm = np.linalg.norm(np.sort(P[v])[::-1][cut:])
                penalty = min(penalty, (cap/max(1.e-100,norm))**(1/d))
        a *= penalty
        P = {v: y*penalty**d for v,y in P.items()}
        as_bound('diag_step', np.max(np.abs(a)*factors[:,None])-1.)
        whole = np.abs(np.prod(a, axis=0))
        close('diag_damping', np.prod(a*factors[:,None], axis=0)/damp, np.prod(a, axis=0))
        assigned = set(range(K,n))
        for i, c in enumerate(selected):
            if i < len(ranks):
                head = set(np.argsort(-P[marks[i+1]])[:ranks[i]].tolist())
                layer = head - assigned
                if i and any(j < K for j in assigned - head):
                    counts['nonnested_heads'] += 1
            else:
                layer = set(range(K)) - assigned
            assigned |= layer
            x = np.ones(n)
            for v, step in c:
                x *= P[v] if step == d else np.abs(a[v])
            close('diag_cycle_product', x, whole**w)
            bound = N**(p/(2*w))*ranks[0]**beta * (2**(1/w) if i == 0 else 1.)
            as_bound('diag_layer', np.sum(whole[sorted(layer)])/bound-1.)
        assert len(assigned) == n
        denom = N**(p/(2*w))*ranks[0]**beta*(len(ranks)+2**(1/w))
        as_bound('diag_trace', np.sum(whole)/denom-1.)
        counts['signed_diagonals'] += 1

def dense(k, d, sig, N, K, n, ranks, variant):
    p, s, w = sig
    assert 2*d >= k+2 and 1 <= ranks[0] <= ranks[-1] < N <= K <= n
    assert list(ranks) == sorted(set(ranks))
    selected = pick(k, d, sig, len(ranks)+1)
    T, U = matrices(N,w)
    eye = np.eye(N)
    Q, masks, xlist = [eye], [None], []
    for m, nxt in zip(ranks, ranks[1:]+(K,)):
        x = 1+(nxt/ranks[0])**(w-p/2)
        q, keep = saw(N, m, 2*x)
        Q.append(q)
        masks.append(keep)
        xlist.append(x)
    M = max(1/np.min(np.diag(q)) for q in Q)
    G = [None]*k
    used_steps = set()
    marks = []
    for a, c in enumerate(selected):
        choices = [j for j, (_,step) in enumerate(c) if step == d]
        mark = choices[(variant+a*(variant%2)) % len(choices)]
        if k == 12 and d == 9 and len(selected) == 3:
            mark = next(j for j,(v,_) in enumerate(c) if v == a+3)
        start = c[mark][0]
        marks.append(start)
        pos = start+d
        # Keep G equal to Q on the integer lift.  Its stored base-period
        # representative at v is T^(-floor(pos/k)) Q.
        for v, step in c[mark+1:]+c[:mark+1]:
            h, u = divmod(pos,k)
            assert u == v and 0 <= h <= w and G[v] is None
            G[v] = np.linalg.matrix_power(T, -h) @ Q[a]
            close('lifted_assignment', np.linalg.matrix_power(T,h) @ G[v], Q[a])
            if step == 1:
                used_steps.add(v)
            if v == start:
                assert pos == start+k*w and step == d
            else:
                pos += step
    assert len(used_steps) == len(selected)*s
    counts['unused_vertices'] += sum(x is None for x in G)
    G = [eye if x is None else x for x in G]
    G.append(T @ G[0])
    raw = [np.linalg.solve(G[j],G[j+1]) for j in range(k)]
    for j in used_steps:
        close('single_identity',raw[j],eye)
    factors = np.array([1. if j in used_steps else 1/(8*M) for j in range(k)])
    A = [raw[j]*factors[j] for j in range(k)]
    for a,b in zip(raw,A):
        as_bound('raw_norm', singular(a)[0]/(8*M)-1.)
        as_bound('step_contraction', singular(b)[0]-1.)
    t = float(np.prod(factors))
    assert t > 1.e-290
    close('signal_cost', -log(t), (k-len(used_steps))*log(8*M))
    for v in range(k):
        P = segment(A,v,k)/t
        close('normalized_trace', np.trace(P)/N, 1.)
        close('whole_product', P, np.linalg.solve(G[v],T@G[v]))
    for a,c in enumerate(selected):
        power = 0
        for v, step in c:
            if step == 1:
                continue
            ids = idx(v,d,k)
            power += sum(j not in used_steps for j in ids)
            f = np.prod(factors[ids])
            P = segment(A,v,d)/f
            if v != marks[a]:
                close('flat_segment',P,eye)
                counts['flat_segments'] += 1
                continue
            target = np.linalg.solve(Q[a], U @ Q[a])
            close('marked_segment',P,target)
            counts['marked_segments'] += 1
            if a == 0:
                as_bound('total_segment',np.linalg.norm(P)/(2*sqrt(N))-1.)
            else:
                m = ranks[a-1]
                x = xlist[a-1]
                # Check both the direct tail and the block inverse estimate.
                H = eye-.5*np.linalg.solve(Q[a],np.eye(N,k=1)@Q[a])
                close('inverse_residual',H@P,eye)
                as_bound('inverse_spread',1.-singular(H[:,masks[a]])[-1]/(x-1))
                as_bound('rank_tail',np.linalg.norm(singular(P)[m:])*(x-1)/sqrt(N-m)-1.)
                counts['measured_tails'] += 1
        # Damping factors can differ between segments, but over the
        # observation arcs their product is always the whole raised to w.
        assert power == (k-len(used_steps))*w
        counts['cycle_damping'] += 1
    counts['single_steps'] += len(used_steps)
    counts['all_starts'] += k
    counts['dense_cases'] += 1
    if p > 1 and s:
        counts['mixed_cases'] += 1
        if len(selected)>=3:
            counts['mixed_triples'] += 1
    if K<n:
        counts['rank_cutoffs'] += 1
    diagonal_partition(k,d,N,K,n,ranks,selected,marks,factors,w,p,xlist)
    return dict(k=k,d=d,p=p,s=s,w=w,N=N,K=K,n=n,ranks=list(ranks),marks=marks)


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    geometry()
    tests = [
        (4,3,(1,1,1),5,7,10,(1,)),
        (8,7,(1,1,1),8,9,9,(2,3,7)),
        (8,5,(3,1,2),7,8,8,(2,)),
        (9,6,(3,0,2),5,9,12,(1,3)),
        (12,9,(4,0,3),4,16,16,(1,2)),
        (12,7,(5,1,3),6,8,12,(2,)),
        (14,9,(3,1,2),9,10,12,(2,5)),
        (15,11,(4,1,3),7,11,11,(2,4)),
        (16,12,(4,0,3),7,10,11,(2,4,6)),
        (19,15,(5,1,4),8,9,12,(3,5)),
    ]
    cases = [dense(*args, variant=j) for j,args in enumerate(tests)]
    assert min(counts[k] for k in ('mixed_multi_pairs','mixed_triples','nonnested_heads','unused_vertices'))>0
    print(json.dumps(dict(status='pass', seed=SEED, counts=counts, tolerance=TOL,
        max_absolute_or_excess=errors, cases=cases),indent=2,allow_nan=False,sort_keys=True))


if __name__ == '__main__':
    main()
