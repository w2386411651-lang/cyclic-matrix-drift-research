"""Exact tests of the allocation step on integer diagonal losses. Python >=3.10.
Each position has zero or unit trace. For a fixed anchor window the prefix and
suffix feasibility problem is solved independently by enumerating subsets.
All checks below are exact integer comparisons, including the dual bound.
"""
from itertools import product
from collections import Counter
import json

counts = Counter()

def run(labels):
    k = len(labels)
    a = [int(v != 0) for v in labels]
    def r(J):
        vals = [labels[i] for i in J]
        return sum(a[i] for i in J) - max(vals.count(c) for c in (1, 2, 3))
    for d in range(1,k):
        W = tuple(range(d))
        pre = [r(W[:j]) for j in range(d+1)]
        suf = [r(W[j:]) for j in range(d+1)]
        R = min(x+y for x,y in zip(pre,suf))
        c = [min(R,b) for b in pre]
        w = [c[i+1]-c[i] for i in W]+[0]*(k-d)
        assert sum(w)==R and all(0<=w[i]<=a[i] for i in range(k))
        # Integer primal and cut upper certificate for the prefix/suffix LP.
        best = -1
        for bits in product(*[range(a[i]+1) for i in W]):
            total = sum(bits)
            if total<=best: continue
            if all(sum(bits[:j])<=pre[j] and sum(bits[j:])<=suf[j]
                   for j in range(d+1)):
                best = total
        assert R==best
        tr = sum(a[i] for i in W)
        p = sum(sum(labels[i]==b for i in W)**2 for b in (1,2,3))
        assert (tr-R)**2<=2*p
        for start in range(k):
            Q=tuple((start+j)%k for j in W)
            inter=set(W)&set(Q)
            assert any(inter==set(W[:j]+W[l:]) for j in range(d+1)
                       for l in range(j,d+1))
            assert sum(w[i] for i in Q)<=r(Q)
            counts["intervals"]+=1
        counts['anchor_problems']+=1
        counts['positive_allocations']+=int(R>0)
        counts['sharp_positive_energy']+=int(tr>0 and (tr-R)**2==2*p)
    counts["inputs"]+=1

for k in range(2,7):
    for labels in product(range(4),repeat=k):run(labels)
# Counterexample to imposing all local rank-two lower bounds at once.
triple=[(0,0,0),(0,0,1),(0,0,0),(0,0,0),(1,1,0),(1,1,0)]
def tail(J,m):
    diff=sorted(sum(triple[i][j] for i in J) for j in range(3))
    return sum(diff[:3-m])
assert tail([0,1,2,3],1)==0
assert tail([5,0,1,2],2)==tail([1,2,3,4],2)==tail(range(6),2)==1
assert 2>tail(range(6),2)
print(json.dumps(dict(status="pass",counts=counts,arithmetic="integer"),indent=2))
