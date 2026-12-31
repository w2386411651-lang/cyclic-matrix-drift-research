"""Independent rational pass over every row in the stored single tables.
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
counts=[];rows=0
for (k,table),ref in zip(data,refs,strict=True):
    g=len(table)+1;rows+=g-1
    assert k==ref["k"] and g==ref["G"]
    energy=F(sum(a*v*v for a,v in table),10**42)
    X=F(ref["X"]);r=F(7,3)
    assert X>0 and (r-1)*X-energy==F(ref["D"])
    t=(r-1)/(r+1)
    lo=2+4*sum(t**(2*i+1)/(2*i+1) for i in range(32))
    hi=lo+4*t**65/(65*(1-t*t))
    ll,lh=1-hi,1-lo
    rl,rh=r-hi,r-lo
    left=right=0;total=F(0);last=None;equal=False
    for neg,length in feed(table):
        if neg<ll:left+=1
        elif neg>rh:right+=1
        else:assert lh<neg<rl
        if neg>=0:continue
        if neg!=last:
            assert total>=X+neg
            equal|=(total==X+neg)
        total+=length
        last=neg
    assert total>=X
    assert equal or total==X
    counts.append(dict(G=g,k=k,left=left,right=right))
print(json.dumps(dict(status="pass",cases=len(refs),rows=rows,counts=counts),indent=2))
