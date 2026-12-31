"""Exact evaluation of finite endpoint tables. No optimization oracle."""
from fractions import Fraction as Q
from decimal import Decimal as D, getcontext
from random import Random
import json
getcontext().prec=50
if not __debug__:raise RuntimeError("Enable assertions")
def evaluate(tables,brute=False):
    events={}
    energies=[]
    for table in tables:
        s=B=H=Q(0);last=None
        for a,v in table:
            assert a>0 and v>=0
            s+=a
            B+=a*v
            H+=2*a*v*v
            val=2*(1+B)**2/s-H
            assert last is None or last>=val
            events[val]=events.get(val,Q(0))+a
            last=val
        energies.append(H)
    base=-min(energies)
    total=Q(0);cap=None
    for val in sorted(events,reverse=True):
        if val<=base:break
        bound=val/3+total/2
        cap=bound if cap is None else min(cap,bound)
        total+=events[val]
    bound=base/3+total/2
    cap=bound if cap is None else min(cap,bound)
    if brute:
        knots=[base]+[z for z in events if z>base]
        alt=min(z/3+sum((a for t,a in events.items() if t>z),Q(0))/2 for z in knots)
        assert alt==cap
    return 4*cap-sum(energies)
def grid(n):
    m=(D(2)/3).sqrt()
    rows=[]
    for j in range(n):
        s=D(3)*(2*j+1)/(2*n)
        v=max(D(0),(D(5)/3/max(D(1),s/m)).ln()/m)
        rows.append((Q(3,n),Q(int(v*10**9),10**9)))
    val=evaluate([rows,rows])
    return dict(G=2*n+1,fraction=str(val),floor_1e9=val*10**9//1)

rng=Random(719)
for _ in range(500):
    tables=[[(Q(rng.randint(1,15),8),Q(rng.randint(0,9),7)) for j in range(rng.randint(0,8))] for i in range(2)]
    evaluate(tables,True)
assert evaluate([[],[]])==0
assert evaluate([[(Q(2),Q(1,2))],[]])==3
vals=[grid(n) for n in (1,2,4,8,16,32,64,128,256,512,1024,2048,4096)]
assert vals[-1]['floor_1e9']>8338000000
lo=20*(D(2)/3).sqrt()*(D(5)/3).ln()
hi=8*D(10).sqrt()/3
x=((D(11)+2*D(37).sqrt())/27).sqrt()
C2=11*x/2-9*x**3/4-1/(4*x)
assert D('3.036470843')<C2<D('3.036470844')
assert D('8.34174')<lo<hi<D('8.43275')
print(json.dumps(dict(status="pass",random_checks=500,c2=str(C2),lower=str(lo),upper=str(hi),tables=vals),indent=2))
