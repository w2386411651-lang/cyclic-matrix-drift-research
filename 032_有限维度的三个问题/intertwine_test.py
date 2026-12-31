"""Finite checks on matched spectral subspaces and singular products.

Each triangular pair comes with nested invariant subspaces. Independent
unitary changes of basis hide those flags in the full matrices. Compress
using isometries for the flags, then form the resolvents only on the matched
nonzero spectra. Logarithms of products keep the tests at a natural scale.
"""
import json
from collections import Counter
import numpy as np

SEED = 312301
TOL = 1e-8
rng = np.random.default_rng(SEED)
counts = Counter()
errors = {}


def upper(key, value):
    value = float(np.max(value))
    assert np.isfinite(value) and value <= TOL, (key, value)
    errors[key] = max(errors.get(key, 0.0), value)


def close(key, a, b):
    upper(key, np.linalg.norm(a-b) / max(1.0, np.linalg.norm(a), np.linalg.norm(b)))


def sv(a):
    return np.linalg.svd(a, compute_uv=False)


def matrix(shape, complex_case):
    a = rng.uniform(-1, 1, size=shape)
    if complex_case:
        a = a + 1j*rng.uniform(-1, 1, size=shape)
    return a


def mix(n, complex_case):
    return np.linalg.qr(matrix((n, n), complex_case))[0]


def pair(nx, ny, complex_case, family):
    """Leading p coordinate columns map into each other for all p <= r."""
    r = min(nx, ny)
    x = np.triu(matrix((nx, ny), complex_case), 1) * (0.25/r)
    y = np.triu(matrix((ny, nx), complex_case), 1) * (0.19/r)
    if family == 'skew':
        # XY has a small off-diagonal part, unlike YX.
        dx = 1.7**np.arange(1-r, 1)
        sign = (0.6+0.8j) if complex_case else 1.
        x[:] = y[:] = 0
        x[:r, :r] = np.diag(dx)
        shift = np.eye(r, k=1)
        y[:r, :r] = (0.70*dx[0]*sign/dx[:, None]) * np.linalg.inv(np.eye(r)-0.32*shift)
    else:
        phase = np.exp(1j*np.linspace(.40, 1.25, r)) if complex_case else np.ones(r)
        np.fill_diagonal(x, np.linspace(.85, .52, r))
        np.fill_diagonal(y, np.linspace(.75, .46, r)*phase*(-1 if family == 'negative' else 1))
    x /= max(1., sv(x)[0])
    y /= max(1., sv(y)[0])
    eig = np.diag(x)*np.diag(y)
    upper('ordered_moduli', np.diff(abs(eig)))
    assert min(abs(eig)) > 0
    ux, uy = mix(nx, complex_case), mix(ny, complex_case)
    return ux@x@uy.conj().T, uy@y@ux.conj().T, ux, uy, eig


def test_shift(x, a, b, sx, sa, sb, u, skip):
    p = len(a)
    one = np.eye(p)
    # Right inverses obtained by linear solves.
    c = np.linalg.solve(a.T, (u*one-a).T).T
    q = np.linalg.solve((u*one-b).T, b.T).T
    close('CXQ', c@x@q, x)
    sc = sv(c)
    _, sq, vh = np.linalg.svd(q)
    assert np.all(sb[skip:] < u) and np.all(sb[:skip] >= u)
    upper('resolvent_tail', sq[skip:]*(u-sb[skip:])-sb[skip:])
    counts['tail_values'] += p-skip
    counts['shifts'] += 1
    if skip > 0:
        counts['partial_tail_shifts'] += 1
    for m in range(1, p):
        h = p-m
        v = vh[m:].conj().T
        lv = np.log(sv(x@v)).sum()
        lx = np.log(sx)
        lh = np.log(sc[:h]).sum() + np.log(sq[m:]).sum()
        # On the h trailing right singular vectors of Q, the volume
        # distortion of X lies between these two products.
        upper('subspace_lower', lx[m:].sum()-lv)
        upper('subspace_upper', lv-lx[:h].sum()-lh)
        upper('h_product', lx[m:].sum()-lx[:h].sum()-lh)
        upper('cancelled_m_product', lx[h:].sum()-lx[:m].sum()-lh)
        upper('bottom_m_A', np.log(sa[h:]).sum()-lx[h:].sum())
        upper('top_h_C', np.log(sc[:h]).sum() + np.log(sa[m:]).sum()
              - np.log(sv(u*one-a)[:h]).sum())
        counts['product_cases'] += 1
        if skip == m:
            counts['at_tail_boundary'] += 1


def check(nx, ny, complex_case, family):
    x0, y0, ux, uy, eig = pair(nx, ny, complex_case, family)
    upper('contraction', max(sv(x0)[0], sv(y0)[0])-1)
    counts['pairs'] += 1
    counts['rectangular' if nx != ny else 'square'] += 1
    counts['complex' if complex_case else 'real'] += 1
    counts[family] += 1
    for p in range(2, len(eig)+1):
        v, w = ux[:, :p], uy[:, :p]
        x, y = v.conj().T@x0@w, w.conj().T@y0@v
        a, b = v.conj().T@x0@y0@v, w.conj().T@y0@x0@w
        close('X_flag', x0@w, v@x)
        close('Y_flag', y0@v, w@y)
        close('XY_flag', a, x@y)
        close('YX_flag', b, y@x)
        close('matched_A', np.tril(a), np.diag(eig[:p]))
        close('matched_B', np.tril(b), np.diag(eig[:p]))
        sx, sa, sb = sv(x), sv(a), sv(b)
        upper('B_compression', sb-sv(y0@x0)[:p])
        test_shift(x, a, b, sx, sa, sb, 1.25*sb[0], 0)
        if family == 'negative':
            for j in range(1, p):
                test_shift(x, a, b, sx, sa, sb, (sb[j-1]+sb[j])/2, j)
        if family == 'skew':
            # Test a shift close to the common eigenvalue modulus.
            u = 1.28*abs(eig[0])
            skip = int(np.sum(sb >= u))
            assert 0 < skip < p
            test_shift(x, a, b, sx, sa, sb, u, skip)
        counts['matched_spaces'] += 1


if __name__ == '__main__':
    for r in (3, 5, 8, 12):
        for nx, ny in ((r, r), (r, r+3), (r+2, r)):
            for complex_case in (False, True):
                for family in ('positive', 'negative', 'skew'):
                    check(nx, ny, complex_case, family)
    print(json.dumps(dict(status='pass', seed=SEED, tolerance=TOL, counts=counts,
                          max_absolute_or_excess=errors), indent=2, sort_keys=True))
