"""Directed rational enclosures for constants and the numerical table."""
from fractions import Fraction as F
from math import isqrt
import json
from pathlib import Path
if not __debug__:raise RuntimeError("Enable assertions")

def sqrtbox(x):
    N=10**34
    d=isqrt(x.numerator*N*N//x.denominator)
    assert F(d,N)**2<=x<F(d+1,N)**2
    return F(d,N),F(d+1,N)
def logbox(x):
    v=(x-1)/(x+1)
    assert 0<v<1
    n=35
    lo=2*sum(v**(2*k+1)/(2*k+1) for k in range(n))
    return lo,lo+2*v**(2*n+1)/((2*n+1)*(1-v*v))
def enc(a,b,digits):
    x=a*10**digits//1
    y=-((-b)*10**digits//1)
    assert x<=y
    return [x,y]
r=F(5,3)
u,v=logbox(r)
a,b=sqrtbox(F(2,3))
C=20*a*u,20*b*v
K=15*a*u*u,15*b*v*v
assert C[0]>F('8.341747505104') and C[1]<F('8.341747505105')
assert K[0]>F('3.195883779444') and K[1]<F('3.195883779445')
assert F(25,6)*v<F('2.13')
def entry(first):
    tlo,thi=sqrtbox(r) if first else (r,r)
    dist=sqrtbox(F(3,4))[0]-sqrtbox(1-1/thi)[1]
    low=(1-4*v/3)*dist**2
    high=r-1/r-2*u if first else sqrtbox(r)[1]-1/sqrtbox(r)[1]-u
    assert low>F('0.048' if first else '0.017')
    assert high<F('0.046' if first else '0.006')
    return [low*10**8//1,-((-high)*10**8//1)]
ref=json.loads(Path(__file__).with_name('tables_test-results.json').read_bytes())
entries=[]
for d in ref['rows']:
    if d['m']!=2:continue
    value=F(d['D'])
    assert d['r']=='5/3'
    g=d['G']
    U,V=6*a*value,6*b*value
    error=C[0]-V,C[1]-U
    assert error[0]>0 and error[0]*g>K[1]
    l,h=sqrtbox(F(g))
    entries.append(dict(G=g,value_1e11=enc(U,V,11),scaled_gap_1e8=enc(g*error[0],g*error[1],8),
        scaled_remainder_1e6=enc((error[0]*g-K[1])*l,(error[1]*g-K[0])*h,6)))
print(json.dumps(dict(status="pass",C_1e16=enc(*C,16),K_1e16=enc(*K,16),
    hit_comparisons_1e8=[entry(True),entry(False)],rows=entries),indent=2))
