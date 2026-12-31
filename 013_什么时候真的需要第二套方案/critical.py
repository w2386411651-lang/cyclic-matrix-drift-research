"""Exact tests for the onset of a strict advantage from using two tables.
No floating point trig functions. All endpoint signs are proved by integer operations.
"""
from fractions import Fraction as F
from math import isqrt
import json
S=10**35
D=10**45
def target(s):
    return (2*s-1)*(s+1)/(s-1)  # X^2
def strdec(n,k):
    return str(n//10**k)+'.'+str(n%10**k).zfill(k)
def Xbounds(s,k=24):
    t=target(s)
    n=isqrt(t.numerator*(10**(2*k))//t.denominator)
    assert F(n*n,10**(2*k))<=t<F((n+1)**2,10**(2*k))
    return strdec(n,k),strdec(n+1,k)
def count(s,n):
    # z = y/X, z(0)=1, z(j+1) = A-B/z(j)
    p,q=s.numerator,s.denominator
    a=p*p*(p+q)
    b=p*p*(p-q)
    c=q*(2*p-q)*(p+q)
    lo=hi=D
    for j in range(1,n+1):
        lo=(D*(a*lo-b*D))//(c*lo)
        hi=-((-D*(a*hi-b*D))//(c*hi))
        if hi<0:return j
        if lo<=0:
            # Extremely close to zero. Use an exact recurrence instead.
            x,y=1,1
            for k in range(1,n+1):
                x,y=a*x-b*y,c*x
                if x<0:return k
                if x==0:return k+1
            return n+1
    return n+1
def sign_full(s,n):
    # Independent rational verification via scaled characteristic polynomials.
    p,q=s.numerator,s.denominator
    a=p*p*(p+q)
    b=p*p*(p-q)
    c=q*(2*p-q)*(p+q)
    u,v=1,c
    for j in range(1,n+1):
        u,v=v,a*v-b*c*u
        if v<0:return j
        if v==0:return j+1
    return n+1
def threshold(n):
    lo=2*S
    hi=2277*S//1000
    assert F(9)<target(F(hi,S))<F('3.02')**2
    assert count(F(hi,S),n)<=n
    while hi-lo>1:
        mid=(hi+lo)//2
        if count(F(mid,S),n)>n:lo=mid
        else:hi=mid
    l,h=F(lo,S),F(hi,S)
    assert sign_full(l,n)>n and sign_full(h,n)==n
    xl,xh=Xbounds(l)[0],Xbounds(h)[1]
    assert F(xh)-F(xl)<=F(2,10**24)
    return dict(n=n,s=[str(l),str(h)],X=[xl,xh])
def sample(x):
    X=F(x)
    # X^2 = 9+2*(s-2)^2/(s-1)
    w=X*X-9
    lower=2*S+(w*S+isqrt((w*(w+8)*S*S)//1))//4
    l,h=F(lower,S),F(lower+1,S)
    assert target(l)<=X**2<target(h)
    n=count(l,10000)
    assert 1<n<=10000 and count(h,n)==n
    assert sign_full(l,n)==sign_full(h,n)==n
    return dict(X=x,minimum_rows=n)
def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    z=F('2.277')
    assert 2*(z-1)**2<z+1 and count(z,12)==9
    bounds=[threshold(n) for n in (9,10,11,12,16,20,21,22,32,40,64,100,128,256,512,1000)]
    samples=[sample(x) for x in ('3.02','3.01','3.001','3.0001','3.00001','3.000001','3.00000001')]
    return dict(status='pass',thresholds=bounds,samples=samples)
if __name__=='__main__':print(json.dumps(main(),indent=2))
