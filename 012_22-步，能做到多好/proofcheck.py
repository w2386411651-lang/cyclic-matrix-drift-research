"""Exact algebra and constants for M5--M14, finite checks only."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial
import json

def constants():
    checks=[(Q(7,3),Q('.8475')),(Q(2),Q('.694')),(Q(12,5),Q('.876')),(Q('3.56'),1+1/Q('3.56'))]
    for x,b in checks:
        assert sum(b**j/factorial(j) for j in range(13))>x
    r=Q(59,25)
    assert Q(1,2)+Q(1,6)+r/12+Q(13,144)<1
    p=Q('2.2')
    assert 10*(p+1)/64==Q(1,2)
    assert 5*(p+1)**2/64-Q('.694')-(p-2)/2==Q('.006')
    assert Q('3.82')**2*Q('.876')*5/64<1
    b=Q(12,5)
    assert 3+2*b<(Q('3.8')-1)**2
    assert Q('.876')**2/(b+1)+1/b<Q('.6425')
    w=Q('3.56')
    assert 2/w+1/w**2<Q('.6425')
    lower=1+Q('.3575')*b*(3*b+2)/(2*b+1)
    assert lower>r
    return str(lower)

def dual(z,weights):
    # X=1 throughout. Evaluate the same dual from slopes and from the integral.
    k=len(z)
    beta=Q(1)+sum(weights)
    p=[beta/(1+sum(weights[i:])) for i in range(k+1)]
    assert p[0]==1 and p[-1]==beta
    drop=[(b-a)/y for a,b,y in zip(p,p[1:],z)]
    v=sum(drop)
    last=mass=cost=raw=integral=Q(0)
    for i,(y,w) in enumerate(zip(z,weights)):
        mass+=(y-last)*v
        cost+=(y-last)*v**2
        raw+=w*((1+mass)**2/y-cost)
        assert 1+mass==p[i]+y*v
        left=sum(weights[:i+1])
        right=sum(weights[i+1:])
        integral+=(left+left**2/(1+right))*(1/y-(1/z[i+1] if i<k-1 else 0))
        v-=drop[i]
        last=y
    T=beta*sum(drop)
    assert v==0 and raw-cost==integral==T
    return T,beta,sum(drop)

def partitions(k,prev=()):
    if len(prev)==k:
        yield prev
    else:
        for v in range(max(prev,default=-1)+2):
            yield from partitions(k,prev+(v,))

def main():
    constant=constants()
    stats=dict(chains=0,partitions=0,strict=0,outside=0)
    for k in range(1,6):
        for inside in combinations([Q(i,6) for i in range(1,6)],k-1):
            z=inside+(Q(1),)
            options=(Q(0),Q(1,3),Q(1)) if k<=3 else (Q(1,3),Q(1))
            cache={}
            def val(w):
                if w not in cache:cache[w]=dual(z,w)
                return cache[w]
            for weights in product(options,repeat=k):
                stats['chains']+=1
                T,beta,B=val(weights)
                for groups in partitions(k):
                    stats['partitions']+=1
                    cross=sum(weights[i]*weights[j] for i,j in combinations(range(k),2)
                              if groups[i]!=groups[j])
                    split=sum(val(tuple(w if g==a else Q(0) for w,g in zip(weights,groups)))[0]
                               for a in set(groups))
                    assert T-split>=(beta+1-B)*cross
                    if cross>0 and B<beta+1:
                        assert T>split
                        stats['strict']+=1
                    if B>beta+1:
                        stats['outside']+=1
    return dict(status='pass',bound=constant,**stats,
                scope='Finite rational checks of M5 and M6. Rational estimates for M7 and M11-M14.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError("Enable assertions")
    print(json.dumps(main(),indent=2))
