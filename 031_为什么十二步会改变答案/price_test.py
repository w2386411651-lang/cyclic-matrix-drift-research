"""Finite checks of the weighted allocation lemma, using synthetic spectra.

Every simple directed cycle containing an observation is included. Inputs are
decreasing row spectra and sparse rank tests, not claims of simultaneous matrix
realizability. Each price vector gets its own allocation. No convex separation
theorem, infinite series, or all-price feasibility claim is tested numerically.
"""
from collections import Counter, defaultdict
from math import exp2, floor, fsum, isfinite, log2
from random import Random
import json


def cycles(k, d):
    # Each cycle starts at its smallest vertex. 'obs' stores observed arcs.
    def visit(vs, obs, length):
        i = vs[-1]
        for step in (d, 1):
            j = (i + step) % k
            rows = obs + ((i,) if step == d else ())
            distance = length + step
            if j == vs[0]:
                if rows:
                    assert distance % k == 0
                    yield rows, distance // k
            elif j > vs[0] and j not in vs:
                yield from visit(vs + (j,), rows, distance)
    for i in range(k):
        yield from visit((i,), (), 0)


def gm(xs):
    vals = list(xs)
    return exp2(fsum(log2(x) for x in vals) / len(vals))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    rng = Random(301230)
    counts = Counter()
    err = defaultdict(float)

    def le(name, x, y):
        # Relative excess with a tiny absolute floor, also for small prices.
        assert isfinite(x) and isfinite(y)
        e = max(0.0, x-y) / max(abs(x), abs(y), 1e-240)
        assert e <= 1e-8, (name, x, y, e)
        err[name] = max(err[name], e)

    def eq(name, x, y):
        le(name, x, y)
        le(name, y, x)

    for k in range(4, 14):
        for d in range((k+3)//2, k):
            cs = list(cycles(k, d))
            power = {}
            for rows, w in cs:
                p = len(rows)
                assert 0 <= k*w-d*p <= k-p
                q = 2*w/p
                assert 1 < q <= 2 and power.setdefault(p, q) == q
                le('sum_over_bin_gaps', 2/(p*(1-exp2(-1/p))), 4)
            assert len(set(power.values())) >= 2
            counts["graphs"] += 1
            counts["cycles"] += len(cs)
            counts["multiple_q_graphs"] += int(len(set(power.values())) >= 2)
            for trial, n in enumerate((9, 13, 18, 23)):
                # All ones bind the inequalities; other spectra span many bins.
                tests, spectra, prices, lambdas = [], [], [], []
                for i in range(k):
                    cuts = [0] + sorted(rng.sample(range(1, n), 2+trial))
                    tests.append(set(cuts))
                    assert len(cuts) < n
                    counts["sparse_rows"] += 1
                    spectra.append([1.]*n if trial == 0 else
                                   sorted((exp2(-rng.uniform(0, 26)) for _ in range(n)),
                                          reverse=True))
                    exponent = rng.randrange(-21, -7)
                    row, lam, prev = [], {}, 0.
                    for j in range(n):
                        val = prev
                        if j in cuts:
                            if j == 0 or rng.randrange(4) != 0:
                                exponent += rng.randrange(1, 12)
                                val = 1. if trial == 0 else exp2(exponent)*rng.choice((1.,1.25,1.5,1.75))
                            lam[j] = val-prev
                        assert val > 0 and val >= prev
                        counts["equal_neighbors"] += int(val == prev)
                        row.append(val)
                        prev = val
                    prices.append(row)
                    lambdas.append(lam)
                # Squares of the singular values are the actual row budgets.
                A = [[v*v for v in row] for row in spectra]
                W = prices
                bins = [[floor(log2(v)) for v in row] for row in W]
                counts["wide_rows"] += sum(row[-1]-row[0]>=10 for row in bins)
                u = ([1.]*n if trial == 0 else
                     sorted((rng.uniform(.1, 1.) for _ in range(n-trial)), reverse=True)+[0.]*trial)
                if trial == 3:  # The allocation itself does not need sorted u.
                    rng.shuffle(u)
                pool = []
                factors = []
                for rows, w in cs:
                    q = power[len(rows)]
                    union = set.union(*(tests[i] for i in rows))
                    values = [gm(A[i][l] for i in rows) for l in range(n)]
                    for r in union:
                        req = fsum(v**q for v in u[r:])
                        available = fsum(values[r:])
                        if req:
                            factors.append((available/req)**(1/q))
                    pool.append((rows, q, union, values))
                scale = min(factors)
                u = [scale*v for v in u]
                assert max(u) <= 1+1e-12
                violated = False
                for rows, q, union, values in pool:
                    for r in union:
                        demand = fsum(v**q for v in u[r:])
                        supply = fsum(values[r:])
                        le("common_tails", demand, supply)
                        violated |= demand*1.05**q > supply*(1+1e-8)
                        counts["common_tails"] += 1
                assert violated
                counts["rejected_raised_u"] += 1
                groups = defaultdict(list)
                ledger = [[] for _ in range(n)]
                b = [[0.]*n for _ in range(k)]
                actual = [fsum(W[i][l]*A[i][l] for i in range(k)) for l in range(n)]
                for j, uj in enumerate(u):
                    if not uj:
                        counts["zero_columns"] += 1
                        continue
                    score, ix = max((gm(W[i][j] for i in rows)*uj**q, h)
                                    for h,(rows,q,_,_) in enumerate(pool))
                    for i in range(k):
                        b[i][j] = score/W[i][j]
                    for rr, qq, _, _ in pool:
                        le("allocation_cones", uj**qq, gm(b[i][j] for i in rr))
                        counts["allocation_cones"] += 1
                    rows, q, union, values = pool[ix]
                    p = len(rows)
                    assert gm(b[i][j]*(0.5 if i == rows[0] else 1) for i in rows) < uj**q
                    counts["rejected_cut_weight"] += 1
                    # Zero-based s is the rank just before the suffix.
                    s, star = max((bins[i].index(bins[i][j]), i) for i in rows)
                    assert s <= j and s in union
                    counts["s_before_j"] += int(s<j)
                    den = fsum(v**q for v in u[s:])
                    f = uj**q/den
                    paid = []
                    for l in range(s, n):
                        gap = bins[star][l]-bins[star][j]
                        assert gap>=0 and all(bins[i][l]>=bins[i][j] for i in rows)
                        # Recover s uniquely from (l,star,gap) alone.
                        assert bins[star].index(bins[star][l]-gap)==s
                        bound = 2*exp2(-gap/p)/p * actual[l]
                        val = gm(W[i][j]*A[i][l] for i in rows)
                        le("geometric_bin", val, bound)
                        eq("geometric_split",val,gm(W[i][j] for i in rows)*values[l])
                        paid.append(val*f)
                        ledger[l].append(val*f)
                        groups[l,star,gap,p].append(f)
                        counts["columns_paid"] += 1
                        counts["l_before_j"] += int(l<j)
                        counts["positive_gaps"] += int(gap>0)
                    le("price_to_suffix",score,fsum(paid))
                    counts["positive_columns"] += 1
                for v in groups.values():
                    le("group_fraction",fsum(v),1.)
                    counts["groups"] += 1
                    counts["shared_groups"] += int(len(v)>1)
                for l in range(n):
                    le("group_charge",fsum(ledger[l]),4*k*k*actual[l])
                def priced(mat):
                    value = fsum(W[i][j]*mat[i][j] for i in range(k) for j in range(n))
                    tail = fsum(lambdas[i][r]*fsum(mat[i][r:])
                                for i in range(k) for r in tests[i])
                    eq("tail_prices",value,tail)
                    return value
                le("total_price",priced(b),4*k**3*priced(A))
                counts["cases"] += 1
    assert all(counts[key]>0 for key in ("shared_groups","l_before_j","wide_rows","positive_gaps"))
    return dict(status="pass", seed=301230, counts=counts, tolerance=1e-8,
                max_absolute_or_excess=dict(err))


if __name__=="__main__":
    print(json.dumps(main(),indent=2,sort_keys=True))
