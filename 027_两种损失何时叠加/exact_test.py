"""Exact arithmetic certificate for Sec. 16 and the polynomial in Sec. 08."""
import json
from fractions import Fraction as F
from math import isqrt

def add(*ps):
    return [sum(p[i] for p in ps if i < len(p)) for i in range(max(map(len,ps)))]
def prod(*ps):
    out=[1]
    for p in ps:
        if isinstance(p,int): p=[p]
        out=add(*([0]*j+[v*x for x in out] for j,v in enumerate(p)))
    return out
U,V=[2,3],[4,4]
W=add(V,prod(-1,U))
G=add(prod(24,U,add(prod(5,U),prod(-2,V))),prod(-5,W,W))
H0=add(prod(-1,U,U),prod(3,U,V),prod(-1,V,V))
poly=add(prod(4,621,G,add(prod(3,U),prod(-1,V)),V,V,V),prod(-360000,U,U,H0,H0))
assert poly==[1124352,25721856,116642304,206044416,160072704,51038208,4605120]
assert min(G+poly)>0
assert F("0.18")*F(".82")*F(".64")**2==F(".06045696")
assert F(".051642")+F(".00085")**2/4 < F(".05175")
assert F(".06045696") > F(".1242")*(F(".82")-F(1,3))
for n in (4,):
    assert max(F(25,64*n),F(625,384*n*n),F(5,192)/(F(1,2)-F(1,n)))*(F(".82")-F(1,n))<F(".06045696")

# Compute the input matrices and products independently.
def mm(A,B):
    return [[sum(a*b for a,b in zip(row,col)) for col in zip(*B)] for row in A]
def det(A):return A[0][0]*A[1][1]-A[0][1]*A[1][0]
def norm2(A):return sum(y*y for row in A for y in row)
def interval_sqrt(x):
    assert x>0
    scale=10**19
    k=isqrt(x.numerator*scale**2//x.denominator)
    low=F(k,scale)
    high=F(k+1,scale)
    assert low*low<=x<high*high
    return low,high
def sv(H):
    a,b=interval_sqrt(H+2*s*s)
    c,d=interval_sqrt(H-2*s*s)
    return (a-d)/2,(b-c)/2
q,r,p=F(4,5),F(1,5),F(2,5)
h=F(1,5)
a=h/2
u=F(9,2500)
s=1-a
al,be=(1-u*u)/(1+u*u),2*u/(1+u*u)
A=[[1-q*a,-a*p],[-a*p,1-r*a]]
B=mm([[1-q*a,a*p],[a*p,1-r*a]],[[al,be],[-be,al]])
for M in (A,B):
    assert det(M)==s and norm2(M)==1+s*s
Q,R=mm(A,B),mm(B,A)
T=Q[0][0]+Q[1][1]
H=norm2(Q)
assert H == 2*s*s+(1-s*s)**2*(q-r)**2
assert norm2(R)==2*s*s+(1-s*s)**2*((q-r)*al+2*p*be)**2
assert T>2-h and det(Q)==det(R)==s*s
l0=sv(H)
l=sv(norm2(R))
m=2498
# Supply a rational bracket for v, then prove both endpoints by integer powers.
v=(F(".84430614997023"),F(".84430614997024"))
assert s*s*v[0]**m < l[0]**(m+1) and s*s*v[1]**m > l[1]**(m+1)
x=(interval_sqrt(H-v[1]**2)[0],interval_sqrt(H-v[0]**2)[1])
assert s*s<l[0]<l[1]<s<x[0]<x[1]<1 and v[1]<=l0[0]
assert x[1]<=s*s/l[1] and (1+F(2,m))*v[1]**2 < x[0]*l[0]
gap=T-l[1]-x[1],T-l[0]-x[0]
for (lo,hi),base in zip((l,v,x,gap),(8442921354,8443061499,9592409108,547645)):
    assert F(base,10**10)<lo<hi<F(base+1,10**10)
scaled=3*gap[0]/((1+l[1]+x[1])*h**4)
assert scaled>F(".03662")>F(1,30)
print(json.dumps(dict(status="pass",n=3,k=2501,d=2500,m=m,polynomial=poly,
                       strict_scaled_lower="0.03662",trace_2=str(T),rational_bounds={
                       name:list(map(str,col)) for name,col in zip(("l","l_Q","v","x","gap"),(l,l0,v,x,gap))}),indent=2))
