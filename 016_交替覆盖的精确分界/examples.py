"""Enclose two-side optima and the saving of one explicit three-side chain.
Only rational comparisons. The analytic minimizer test is in Appendix 4.
Run this file beside threshold.py. No external dependencies.
"""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import json,runpy
aux=runpy.run_path(str(Path(__file__).with_name("threshold.py")))
logarithm=aux["logarithm"]
exp=aux["exp"]
def down(v,d=30):
    return Q((v*10**d)//1,10**d)
def up(v,d=30):
    return -down(-v,d)
def bracket(lo,hi,d=10):
    assert lo<=hi
    def show(x):
        n=int(x*10**d)
        assert n>=0 and x*10**d==n
        return str(n//10**d)+'.'+str(n%10**d).zfill(d)
    return [show(down(lo,d)),show(up(hi,d))]
def logs(x):
    assert 8<x<24
    a,b=logarithm(x/8)
    u,v=logarithm(Q(2))
    return down(a+3*u),up(b+3*v)
def point(X,s):
    # On the upper branch z(s)>0 at fixed X.
    z=(X-s+1/s)/2-1
    assert 0<z<2
    p,q=exp(z/2)
    elo,ehi=down(p*p),up(q*q)
    L,H=logs(s)
    cl,ch=X/2-1-H,X/2-1-L
    assert cl>0
    f=(s-1)**2/s
    return dict(der=(cl*cl-f*ehi,ch*ch-f*elo),
                T=(s*elo,s*ehi),logs=(L,H),z=z,one=(1+cl,1+ch))
def verify(n,sa,sb):
    X=Q(n)
    unit=10**23
    q=isqrt((n*n-4)*unit*unit)
    tl=(X+Q(q,unit))/2
    th=(X+Q(q+1,unit))/2
    assert tl+1/tl<=X<th+1/th
    a,b=Q(sa),Q(sb)
    assert 6<a<b<tl
    l,h=point(X,a),point(X,b)
    assert l['der'][1]<0<h['der'][0]
    # T(s)=R exp(-k(s)) decreases at fixed X.
    Tlo,Thi=h['T'][0],l['T'][1]
    assert Tlo>th
    lo=a*(1+h['one'][0]**2)+2*Tlo-2*X
    hi=b*(1+l['one'][1]**2)+2*Thi-2*X
    # z=log(T/s) decreases, and s increases.
    vmin=h['z']+l['logs'][0]-logs(th)[1]
    vmax=l['z']+h['logs'][1]-logs(tl)[0]
    assert 0<vmin<vmax
    savelo=2*Tlo-th*(1+(1+vmax)**2)
    savehi=2*Thi-tl*(1+(1+vmin)**2)
    assert 0<savelo<savehi<lo<hi
    return dict(X=n,s=[sa,sb],t=bracket(tl,th),T=bracket(Tlo,Thi),
                best_two=bracket(lo,hi),saving=bracket(savelo,savehi),
                percent=bracket(100*savelo/hi,100*savehi/lo))
def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    rows=[verify(14,'11.54458683309162','11.54458683309165'),
          verify(20,'16.04095730817429','16.04095730817432')]
    return dict(status='pass',rows=rows,scope='Saving of the cutoff construction, not the optimal gain.')
if __name__=='__main__':print(json.dumps(main(),indent=2))
