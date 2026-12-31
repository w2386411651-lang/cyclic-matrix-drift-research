"""Independent rational trisection for the three-row, two-side ABA comparison.

No imports from the original checker or its certificates. Coordinates are
s=1/X and a,b,c = the three endpoints divided by X. A,B denote upper
interval bounds in the code. Energies are in units X**3/4.
"""
from fractions import Fraction as Rat
from math import isqrt
import json

# The trial with all three rows on A uses the same nonnegative slope
# (X-y)/2 on [0,1/y], [1/y,y/(y^2-1)], [y/(y^2-1),X].
# Each threshold follows from Z(endpoint) = X-y+1/endpoint.
TABLE = [(2, '2.2', '1.55'), ('2.2', '3.3', '1.50'), ('3.3', 4, '1.48'),
         (4, 8, '1.41'), (8, 16, '1.41'), (16, 32, '1.41')]
D = 1 << 48

def floor_rat(x):
    return Rat((D*x)//1, D)

def low_correction(B, R):
    # For b <= B, r <= R this underestimates
    # -b + max(sqrt(b)-sqrt(r),0)**2.
    if R >= B:
        return -B
    ub = Rat(1+isqrt((D*D*B*R)//1), D)
    return max(-B, R-2*ub)

def first(length, target, q):
    if not length:
        return Rat(0)
    return max(0, target*length-q)**2 / length

def lower(s, S, a, A, b, B, y):
    q = S*S
    trial = (1-y*s)**2
    l1 = first(a, 1, q)
    l2 = first(b, 1-A, q)
    if l1+l2>trial:
        return l1+l2-trial
    # Put Z(first endpoint)=X*(1+slack). Cauchy on this side up
    # to its return shows 2*m(last)/X >=
    # 1+slack+q/a-2*sqrt((b+slack)*q*(1/a-1/c)), at actual q.
    # Completing the square and applying Cauchy to the whole side
    # gives cost >= c*[1-b-q/c + (sqrt(b)-sqrt(q/a-q/c))_+^2]_+^2.
    # Dropping -q/c inside the square root only weakens this bound.
    h = 1 + (low_correction(B,q/a) if a else -B)
    current = l1
    for _ in range(7):
        c = max(b,1+min(current,l2)/(4*q))
        nxt = floor_rat(first(c,h,q))
        if nxt<=current:
            break
        current=nxt
        if current+l2>trial:
            break
    return current+l2-trial

def certify(start, end, y):
    left,right=1/end,1/start
    assert y>1 and 0 < 1/y < y/(y*y-1) < start
    assert y <= y/(y*y-1)+left
    # Under the assumption of no higher total cost than the trial,
    # E_A >= a-2/X^2 implies 1-a >= s*(2y-(y^2+2)*s) >= c0*s.
    # E_B >= b*(1-a)^2-2/X^2 then bounds b by the value below.
    c0=2*y-(y*y+2)*right
    assert c0>0
    bound=(end*end+2)/(c0*c0)
    # Cover b >= 1 by separate geometric shells. No conjectured
    # ordering of dual variables or active constraints is required.
    edges=[Rat(0),Rat(1)]
    while edges[-1]<bound:
        edges.append(3*edges[-1])
    stack=[((left,right,Rat(0),Rat(1),u,v),0) for u,v in zip(edges,edges[1:])]
    n=outside=depth=0
    gap=None
    while stack:
        box,d=stack.pop()
        depth=max(depth,d)
        s,S,a,A,b,B=box
        if a>B:
            outside+=1
            continue
        diff=lower(s,S,a,min(A,B),max(a,b),B,y)
        if diff>0:
            n+=1
            gap=diff if gap is None else min(gap,diff)
            continue
        assert d<60,(box,d,diff)
        # Trisect the broadest dimension; time measured in reciprocal
        # coordinates. Children share their endpoints, so no point is lost.
        i=2*max(range(3),key=[(S-s)/S, A-a, (B-b)/max(1,B)].__getitem__)
        l,r=box[i:i+2]
        cuts=(l,(2*l+r)/3,(l+2*r)/3,r)
        for pair in zip(cuts,cuts[1:]):
            stack.append((box[:i]+pair+box[i+2:],d+1))
    assert gap is not None and floor_rat(gap)>0
    return dict(X=[str(start),str(end)],y=str(y),accepted=n,outside=outside,
                depth=depth,strict_margin_floor=str(floor_rat(gap)))

def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    rows=[tuple(map(Rat,t)) for t in TABLE]
    assert rows[0][0]==2 and rows[-1][1]==32
    assert all(a<b for a,b,y in rows)
    assert all(a[1]==b[0] for a,b in zip(rows,rows[1:]))
    parts=[certify(*r) for r in rows]
    return dict(status="pass",scope="Two sides, three rows in order ABA, 2 <= X <= 32.",
                method="Rational trisection in reciprocal target; root bounds on a dyadic grid.",
                accepted=sum(r["accepted"] for r in parts),ranges=parts)
if __name__=="__main__":
    print(json.dumps(main(),indent=2))

