"""Generate feasible trial vectors. Proof of the error bound is separate.
Python 3.12, standard library. No connection to external services.
"""
from decimal import Decimal as D, localcontext
from math import prod, sqrt
import json

def step(z,K,r):
    # Unknown corrections to terminal z and K are eliminated last.
    n=len(z)-1
    P=r-z[n]**2
    B=sum(2*u*v for u,v in zip(z,z[1:]))
    tab=[]
    h=g=m=0
    for i,v in enumerate(z[:-1]):
        t=1-v*v
        rhs=(z[i-1] if i else 0)+z[i+1]-K*v/t
        h=1/(K*(1+v*v)/(t*t)-h)
        g=h*(rhs+g)
        m=h*(m-v/t)
        tab.append((h,g,m))
    w=[(0,1,0)]
    for h,g,m in reversed(tab):
        u,v,a=w[-1]
        w.append((g+h*u,h*v,m+h*a))
    w.reverse()
    R=P*prod(1-u*u for u in z[:-1])
    # (R-1)/R and P*z[n-1]-(B+K)*z[n]
    a,b,c=0,0,(R-1)/R
    d,e,f=0,z[n],P*z[n-1]-(B+K)*z[n]
    for i,(u,v,y) in enumerate(w):
        q=2*z[i]/(P if i==n else 1-z[i]*z[i])
        a+=q*v; b+=q*y; c-=q*u
        q=(P if i==n-1 else 0)-2*z[n]*(
            (z[i-1] if i else 0)+(z[i+1] if i<n else 0))
        if i==n:q-=B+K+2*z[n]*z[n-1]
        d-=q*v; e-=q*y; f+=q*u
    det=a*e-b*d
    T=(c*e-b*f)/det
    M=(a*f-c*d)/det
    result=[val+(u+v*T+y*M) for val,(u,v,y) in zip(z,w)]
    if min(result)<=0 or max(result[:-1])>=1 or K+M<=0:
        raise ArithmeticError("Newton left the positive region")
    return result,K+M

def extend(z,n):
    k=len(z)-1
    # Interpolate from the previous grid, preserving endpoints.
    def lin(i):
        j,t=divmod(i*(k+1),n+1)
        return ((z[j-1] if j else 0)*(n+1-t)+z[j]*t)/(n+1)
    return [lin(i)*sqrt(k/n) for i in range(1,n+1)]+[z[-1]*k/n]

def trials(wanted):
    r=7/3
    z,K=[.664,.739],.623
    n=1
    with localcontext() as ctx:
        ctx.prec=65
        for N in sorted(wanted):
            while n<N:
                n=min(n+max(1,n//2),N)
                z=extend(z,n)
                for _ in range(8):z,K=step(z,K,r)
            a,b=list(map(D,z)),D(K)
            for _ in range(5):a,b=step(a,b,D(7)/3)
            yield n,[int(v*v*10**48) for v in a[:-1]]

if __name__=="__main__":
    ns=set(range(1,61))|{63,99,127,255,480,481,511,999,1023,2047,4095,4422,4423,8191}
    print(json.dumps(dict(trials(ns)),separators=(',',':')))
