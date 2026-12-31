"""Rational checks of the constructed rows and a failed sliding argument."""
import json
from pathlib import Path
from fractions import Fraction as Q
from math import isqrt
def show(a,k=12,upper=False):
    d=10**k; u=a.numerator*d; v=a.denominator
    t=-((-u)//v) if upper else u//v
    return f"{t//d}.{t%d:0{k}d}"
def check(n,k,X,record):
    m=min(n-1,k)
    assert record['m']==m
    nodes=[X*(Q(l)+Q(h))/2 for l,h in record['x']]
    assert nodes[0]==0 and nodes[-1]==X and len(nodes)==m+1
    A=[]
    cost=Q(0)
    for l,b in zip(nodes,nodes[1:]):
        assert 0<=l<b
        v=max(Q(0),(X-l-1/b)/2)
        e=b*v*v
        z=(1+b*v)**2/b-e
        assert z>=X-l and e>=0 and v>=0
        cost+=e
        A.append((z,b))
    assert m<=k and m<n
    # Test at every positive threshold including ties, before adding the row.
    reach=Q(0)
    for t,b in sorted(A,reverse=True):
        if t<=0:break
        assert reach>=X-t
        reach=max(reach,b)
    assert reach>=X
    Cmin,Cmax=map(Q,record['coefficient'])
    s=isqrt(X)
    if s*s<X:s+=1
    lower=Cmin*(X-4*s-1)**3/4
    assert lower<=cost<=Cmax*X**3/4
    frac=4*cost/X**3
    d=(Cmin*X**3/4-cost)/X
    linear_L,linear_H=map(Q,record['linear'])
    assert 0<d<=linear_H
    return dict(n=n,k=k,X=X,used=m,normalized_cost=show(frac,18,True),
                lower_normalized=show(4*lower/X**3,18),linear_gain=show(d,18),
                guaranteed_saving_vs_two=show(1-cost/((X-4*s-1)**3*Q(1,4))) if n>=3 and k>=2 and X>=10**4 else None)
def slide():
    X=6
    a=Q(2001,1000);b=Q(601,1000);end=Q(144,25)
    energy=a*a+(end-1)*b*b
    def f(y):
        d=(1+a+(y-1)*b)**2/y-a*a-(y-1)*b*b+y-X
        deriv=1-((1+a-b)/y)**2
        return d,deriv
    l=Q(10001,10000);h=Q(5759,1000)
    assert f(l)[0]>0 and f(l)[1]<0 and f(h)[0]>0 and f(h)[1]>0
    assert f(Q(2))[0]<0
    assert end>2*l*end/h
    forced=2*((X-2-Q(1,2))/2)**2
    assert energy<forced
    return dict(energy=str(energy),needed_at_two=str(forced),d_left=str(f(l)[0]),d_right=str(f(h)[0]))
def main():
    if not __debug__:raise RuntimeError("Enable assertions")
    coeff=json.loads(Path(__file__).with_name('chains-results.json').read_bytes())
    tests=[check(n,k,X,coeff['rows'][min(n-1,k)-1]) for n in range(2,10)
           for k in range(1,9) for X in [128,10**3,10**4,10**6,10**9,10**12]]
    ex=next(r for r in tests if r['X']==10**6 and r['n']==3 and r['k']==2)
    assert Q(ex['guaranteed_saving_vs_two'])>Q(24,100)
    return dict(status='pass',tested=len(tests),counter=slide(),example=ex,rows=tests)
if __name__=='__main__':print(json.dumps(main(),indent=2))
