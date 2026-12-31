"""Outward rational enclosures for both fixed-position examples and exact suprema."""
from fractions import Fraction as Q
from math import isqrt
from itertools import combinations,product
import json
T=10**40
def root(x):
    k=isqrt(x.numerator*T*T//x.denominator)
    l,h=Q(k,T),Q(k+1,T)
    assert l*l<=x<h*h
    return l,h
def out(x,d=12,up=False):
    n=(x.numerator*10**d+(x.denominator-1 if up else 0))//x.denominator
    assert n>=0
    return str(n//10**d)+'.'+str(n%10**d).zfill(d)
def pair(l,h):
    assert 0<=l<=h
    return [out(l),out(h,up=True)]
def f(x,a):
    return (a*x+1)**2/(4*a)
def single(x,a):
    return a*max(0,x-1/a)**2/4

def witness(x,a,b,c):
    x,a,b,c=map(Q,(x,a,b,c))
    assert 1<a<x<b<c and a*a>=1 and b*(b-a)>=1
    first=single(x,a)
    middle=single(x-a,b)
    J=first+middle
    assert x+min(first,middle)>b and c>=x+min(first,middle)
    v=(x-1/a)/2
    assert (1+a*v)**2/c-first>=x-b
    l,h=root(1-a/b)
    m0,m1=(x+1/a)/2-h,(x+1/a)/2-l
    assert (x+1/a)/2>=1/l and b*m0*l>a
    kl,kh=b*m0**2-x+a,b*m1**2-x+a
    assert kh>kl>J
    # Check the two AA slope costs directly.
    kl=max(kl,a*v*v+(b-a)*((x+1/a)/2-1/l)**2)
    kh=min(kh,a*v*v+(b-a)*((x+1/a)/2-1/h)**2)
    assert kl<=kh
    assert single(x-a,c)>kh
    q=(x-a+1/b)/2-h-1/c
    assert q>0 and c*q*q>kh
    cases={}
    for n in range(1,4):
        for subset in combinations('abc',n):
            for rest in product('AB',repeat=n-1):
                nodes=''.join(subset)
                tag='A'+''.join(rest)
                if nodes=='a':why='short'
                elif 'b' not in nodes:why='cost at c'
                elif nodes.startswith('b'):why='split b'
                elif tag.startswith('AA'):why='AA minimum'
                elif n==2:why='short under AB'
                elif tag=='ABB':why='cost at BB'
                else:
                    assert tag=='ABA' and nodes=='abc'
                    why='return minimum'
                cases[nodes+' '+tag]=why
    assert len(cases)==13
    abb=c*q*q
    # Move just the middle point to b0, leaving a and c unchanged.
    b0=f(x,a)
    assert b0==first+x and b<b0<c and single(x-a,b0)>first
    l,h=root(1-a/b0)
    m0,m1=(x+1/a)/2-h,(x+1/a)/2-l
    assert (x+1/a)/2>=1/l and b0*m0*l>a
    left_lo,left_hi=b0*m0*m0-x+a,b0*m1*m1-x+a
    both=first+single(x-a,b0)
    q=(x-a+1/b0)/2-h-1/c
    assert q>0 and c*q*q>left_hi and single(x-a,c)>left_hi
    assert left_lo>both
    jump=dict(b0=str(b0),K_left=pair(left_lo,left_hi),JK_at=pair(both,both),
              ratio=pair(left_lo/both,left_hi/both))
    return dict(X=int(x),jump=jump,nodes=list(map(str,[a,b,c])),cost_A=str(first),cost_B=str(middle),
                J=pair(J,J),K=pair(kl,kh),ratio=pair(kl/J,kh/J),
                AB_shortfall=str(x+min(first,middle)-b),ABB_lower=out(abb),
                cases=cases)

def supremum(x):
    x=Q(x)
    def g(a):
        return (a-x+2)*(a*x+1)**2-4*(a*(x-1)+1)
    lo,hi=x-2,x
    for i in range(180):
        m=(lo+hi)/2
        if g(m)>0:hi=m
        else:lo=m
    assert g(lo)<=0<g(hi)
    bl,bh=f(x,lo),f(x,hi)
    ml=(x+1/hi)/2-root(1-lo/bh)[1]
    mh=(x+1/lo)/2-root(1-hi/bl)[0]
    assert 0<ml<mh
    rl=(bl*ml**2-x+lo)/(2*(bh-x))
    rh=(bh*mh**2-x+hi)/(2*(bl-x))
    assert rl>x*x/10 and rh-rl<Q(1,10**20)
    return dict(X=int(x),a=pair(lo,hi),b=pair(bl,bh),ratio=pair(rl,rh))
def main():
    if not __debug__:raise RuntimeError("Enable assertions")
    cases=[(8,5,84,8000),(10,7,180,35000),
        (64,62,f(Q(64),Q(62))-Q(1,10**10),10**15),
        (64,Q('62.00099'),f(Q(64),Q('62.00099'))-Q(1,10**20),10**22)]
    return dict(status='pass',witnesses=[witness(*params) for params in cases],
                suprema=[supremum(x) for x in (64,100,1000)])
if __name__=='__main__':print(json.dumps(main(),indent=2))
