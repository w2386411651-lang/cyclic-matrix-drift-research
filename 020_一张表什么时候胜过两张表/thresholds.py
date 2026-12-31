"""Enclose log(7/3) and verify the first G crossing each ratio."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json

def fmt(q,d=12):
    n=q.numerator*10**d//q.denominator
    return f"{n//10**d}.{n%10**d:0{d}d}"

if __name__=="__main__":
    if not __debug__:raise RuntimeError("Enable assertions")
    a=json.loads(Path(__file__).with_name('certify-results.json').read_bytes())['results']
    q=F(2,5)
    N=60
    L=2*sum(q**(2*i+1)/(2*i+1) for i in range(N))
    U=L+2*q**(2*N+1)/((2*N+1)*(1-q*q))
    M=10**40
    t=isqrt(3*M*M)
    low=F(14*t,3*M)*L
    high=F(14*(t+1),3*M)*U
    assert low<high and fmt(low,30)==fmt(high,30)
    intervals={t['G']:(F(t['coefficient_1e24'][0],10**24)/high,
                       F(t['coefficient_1e24'][1],10**24)/low) for t in a}
    assert all(l<h<1 and fmt(l)==fmt(h) for l,h in intervals.values())
    rows=[]
    for target in [5000,7500,9000,9500,9900,9990,9999]:
        hits=[g for g,(l,h) in intervals.items() if g-1 in intervals
              and intervals[g-1][1]<F(target,10000)<l]
        assert len(hits)==1
        g=hits[0]
        rows.append(dict(per_10000=target,first_G=g,
                   previous_floor12=fmt(intervals[g-1][0]),
                   first_floor12=fmt(intervals[g][0])))
    print(json.dumps(dict(status="pass",limit_floor30=fmt(low,30),thresholds=rows),indent=2))
