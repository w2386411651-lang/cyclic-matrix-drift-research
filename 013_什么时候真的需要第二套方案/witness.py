"""Construct a short rational witness; verify each threshold from the original slopes."""
from fractions import Fraction as F
from math import isqrt
import json
def rnd(x,q):
    return F(-((-q*x)//1),q)
def digits(x,d,up=False):
    n=(x.numerator*10**d+(x.denominator-1 if up else 0))//x.denominator
    return str(n//10**d)+'.'+str(n%10**d).zfill(d)
def bounds(lo,hi,d=24):
    assert 0<=lo<=hi
    return [digits(lo,d),digits(hi,d,True)]
def interval_sqrt(x):
    d=10**50
    n=isqrt(x.numerator*d*d//x.denominator)
    lo,hi=F(n,d),F(n+1,d)
    assert lo*lo<=x<hi*hi
    return lo,hi
def witness(X,a,q,expected):
    v=(X-1/a)/2
    m=v+1/a
    E=a*v*v
    Z=lambda y:(1+a*v)**2/y-E
    r=[X,rnd(X-1/X,q)]
    while True:
        prev=rnd(X-Z(r[-1]),q)
        if prev<=a:break
        assert prev<r[-1] and len(r)<expected
        r.append(prev)
    r.append(a)
    r=r[::-1]
    assert r[0]==a and r[-1]==X and len(r)==expected
    # Inspect all thresholds of the split path by direct integration.
    cost=[F(0),F(0)]
    length=[F(0),F(0)]
    total=[F(0),F(0)]
    out=[]
    prev=F(0)
    for j,y in enumerate(r):
        i=int(y==X)
        w=v if j==0 else F(0)
        assert y>prev
        total[i]+=(y-length[i])*w
        cost[i]+=(y-length[i])*w*w
        length[i]=y
        z=(1+total[i])**2/y-cost[i]
        assert z>=X-prev
        assert z==(1/X if i else Z(y))
        out.append(dict(end=digits(y,len(str(q))-1),table='AB'[i],required=str(X-prev),
                        Z=str(z),slack=str(z-X+prev)))
        prev=y
    assert min(cost)==0 and max(length)>=X+min(cost) and sum(cost)==E
    short=X-r[-2]-Z(X)
    assert short>0
    # Two binding constraints of the one-table optimum. Intervening rows only improve.
    L,H=interval_sqrt(X*r[-2]/(a*(X-a)))
    low,high=m-H,m-L
    assert 0<low<=high<v and a*L>1
    gain=bounds((X-a)*low**2,(X-a)*high**2)
    # Independent upper check: integrate a rational, slightly larger tail slope.
    for y,rec in zip(r,out):
        z=(1+a*v+(y-a)*high)**2/y-E-(y-a)*high*high
        assert z>=F(rec['required'])
    return dict(X=str(X),first=str(a),n=len(r),v=str(v),J=bounds(E,E),
        K=bounds(E+(X-a)*low**2,E+(X-a)*high**2),difference=gain,
        deficit=bounds(short,short),tail_slope=bounds(low,high),rows=out)
def main():
    if not __debug__:raise RuntimeError("Enable assertions")
    return dict(status="pass",cases=[witness(F('3.001'),F('1.0363'),10**5,21),
                                     witness(F('3.02'),F('1.174'),10**7,9)])
if __name__=="__main__":print(json.dumps(main(),indent=2))
