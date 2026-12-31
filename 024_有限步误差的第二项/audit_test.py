"""Independent exact pass using merging from each ordered sequence.
Validate X by the first row of every block of tied thresholds and the left endpoint.
"""
import heapq, json
from fractions import Fraction as F
from pathlib import Path
if not __debug__:raise RuntimeError("Enable assertions")
p=Path(__file__).resolve().parent
data=json.loads((p/"integer_tables.json").read_bytes())
refs=json.loads((p/"tables_test-results.json").read_bytes())["rows"]
assert len(data)==len(refs)
def feed(table):
    s=B=E=F(0);last=None
    for length,slope in table:
        a,v=F(length,10**14),F(slope,10**14)
        assert a>0 and v>=0
        s+=a; B+=a*v; E+=a*v*v
        z=(1+B)**2/s-E
        assert last is None or z<=last
        last=z
        yield -z,a
active=knots=rows=tied=0
counts=[]
for (r,k,tables,correct,step),ref in zip(data,refs):
    m=len(tables);g=sum(len(t) for t in tables)+1;rows+=g-1
    assert step==ref["h"] and ref["corrected"]==correct
    assert m==ref["m"] and r==ref["r"] and g==ref["G"]
    energy=[F(sum(a*v*v for a,v in t),10**42) for t in tables]
    end=min(energy);X=F(ref["X"])
    assert X>0 and (F(r)-1)*X-sum(energy)/m==F(ref["D"])
    t=(F(r)-1)/(F(r)+1)
    lo=2+4*sum(t**(2*i+1)/(2*i+1) for i in range(32))
    hi=lo+4*t**65/(65*(1-t*t))
    ll,lh=1-hi,1-lo
    rl,rh=F(r)-hi,F(r)-lo
    left=right=0;total=F(0);last=None;equal=False
    for neg,length in heapq.merge(*(feed(t) for t in tables)):
        if neg<ll:left+=1
        elif neg>rh:right+=1
        else:assert lh<neg<rl
        if neg>=end:continue
        active+=1
        if neg!=last:
            knots+=1
            assert total>=m*(X+neg)
            equal|=(total==m*(X+neg))
        else:tied+=1
        total+=length
        last=neg
    assert total>=m*(X+end)
    assert equal or total==m*(X+end)
    counts.append(dict(G=g,m=m,r=r,corrected=correct,left=left,right=right))
# Boundary fixtures in exact units; each pair gives (length, slope).
unit=10**14
fixtures=[
    ([[],[]],F(0)),                         # both empty
    ([[(1,0)],[]],F(1,2)),                 # one side empty
    ([[(1,0)],[(1,0)]],F(1)),              # two ties at the threshold
    ([[(1,0),(1,1)]],F(1)),                # p=V on second row, both exit at z=1
    ([[(1,0),(1,1)],[(1,0)]],F(1)),
    ([[(1,2),(4,0)],[]],F(1,2)),           # final negative threshold, clipped by empty side
    ([[(1,1),(3,0)],[]],F(1,2)),           # exactly at left boundary z=0
    ([[(1,2),(4,0)],[(1,2),(4,0)]],F(-6,5)) # negative cap: infeasible even at zero
]

for raw,expected in fixtures:
    m=len(raw)
    events=[list(feed([(unit*a,unit*v) for a,v in t])) for t in raw]
    emin=min(sum(a*v*v for a,v in t) for t in raw)
    limits=[emin]+[n for t in events for n,_ in t if n<emin]
    exact=min(sum((d for t in events for u,d in t if u<n),F(0))/m-n for n in limits)
    assert exact==expected,(raw,exact,expected)
print(json.dumps(dict(status="pass",cases=len(refs),rows=rows,boundary_cases=len(fixtures),
    counted_rows=active,distinct_thresholds=knots,ties=tied,counts=counts),indent=2))

