"""Diagnostics only. Rebuild single-side solutions in length/slope variables.
Also test dual identities and the colour comparison off the optimal grid.
"""
from decimal import Decimal as D,localcontext
from math import sqrt
from pathlib import Path
from itertools import product
from random import Random
import json

def restore(nums,reference):
    k=len(nums)
    r=D(7)/3
    x=[D(q)/10**48 for q in nums]
    P=D(1)
    t=[]
    for v in x:
        P/=1-v
        t.append(P)
    x.append(r-P)
    s=[t[i]*(x[i]/x[i+1]).sqrt() for i in range(k)]
    slope=[None]*k
    v=D(0)
    for i in reversed(range(k)):
        v+=(t[i]-(t[i-1] if i else 1))/s[i]
        slope[i]=v
    last=B=E=err=D(0)
    for i in range(k):
        h=s[i]-last
        assert h>0 and slope[i]>0 and (i==0 or slope[i-1]>slope[i])
        B+=slope[i]*h
        E+=slope[i]**2*h
        Z=(1+B)**2/s[i]-E
        err=max(err,abs(Z+last-s[-1]))
        last=s[i]
    value=D(3).sqrt()*((r-1)*s[-1]-E)
    assert err<D('1e-30') and abs(value-D(reference)/10**24)<D('2.1e-24')
    return err

def test(word,lam,value):
    k=len(word)
    m=1+max(word)
    W=[sum(lam[i] for i in range(k) if word[i]==c) for c in range(m)]
    s=[.4+(i+1)**2/k for i in range(k)]
    U=[1.]*m
    V=[0.]*m
    slopes=[0.]*k
    dual=lam[-1]*s[-1]
    H=0.
    for i in reversed(range(k)):
        c=word[i]
        right=(1+W[c])/U[c]
        U[c]+=lam[i]
        left=(1+W[c])/U[c]
        V[c]+=(right-left)/s[i]
        slopes[i]=V[c]
        H+=2*sqrt(lam[i]*lam[i+1]*left*right)
        dual+=lam[i]*(left*right/s[i]+(s[i-1] if i else 0.))
    B=[0.]*m
    E=[0.]*m
    start=[0.]*m
    raw=lam[-1]*s[-1]
    for i,c in enumerate(word):
        v=slopes[i]
        h=s[i]-start[c]
        B[c]+=v*h
        E[c]+=v*v*h
        start[c]=s[i]
        raw+=lam[i]*((1+B[c])**2/s[i]-E[c]+(s[i-1] if i else 0))
    err=abs(raw-sum(E)-dual)
    penalty=sum(u*v for i,u in enumerate(W) for v in W[:i])/250
    assert H+penalty<=value+1e-12 and err<1e-12
    return err

if __name__=="__main__":
    if not __debug__:raise RuntimeError('Enable assertions')
    def read(n):return json.loads(Path(__file__).with_name(n+'-results.json').read_bytes())
    grids=read('solve')
    refs={a['G']-1:a['coefficient_1e24'][0] for a in read('certify')['results']}
    with localcontext() as ctx:
        ctx.prec=70
        res=max(restore(q,refs[int(n)]) for n,q in grids.items())
    rng=Random(135792468)
    count=0
    err=0.
    for k in range(1,9):
        for w in product(range(3),repeat=k):
            for v in ([1]*(k+1),[10**rng.uniform(-4,1) for _ in range(k+1)]):
                lam=[4*x/(3*sum(v)) for x in v]
                err=max(err,test(w,lam,refs[k]/1e24/sqrt(3)))
                count+=1
    print(json.dumps(dict(status='pass',profiles=len(grids),nodes=sum(map(len,grids.values())),
          coverage_residual_bound='1e-30',coloured_tests=count,dual_residual_bound='1e-12',
          note="Finite diagnostic comparisons, not interval proofs."),indent=2))
