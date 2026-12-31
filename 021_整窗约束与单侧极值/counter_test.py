"""Exact three-cell counterexample and exhaustive short integer tests."""
from fractions import Fraction as F
from itertools import product
import json
if not __debug__:raise RuntimeError('Enable assertions')
def exact(n):
    mu=F(1,3);x=F(4,5);kappa=x/8
    eps=F(1,n);T=eps**2;rho=3*T*T;t=T-(x-kappa)*eps**3
    A=mu+t;c=mu-2*t
    u=[mu-2*x*eps/3,mu+x*eps/3,mu+x*eps/3]
    M=[A-3*t*v for v in u]
    assert min(u)>0 and sum(u)==1 and sum(M)==1
    # Two rows a=x, v=0 pass W7 by summation, fail the max rule at z=0+.
    assert 2/x>=3*x and 2*x>x
    y=7*x/4;w2=mu+y*eps**3;w=[1-w2-c,w2,c]
    assert w[0]>=A>=w[1]>=w[2]>0
    a=x*eps
    assert M[0]>2*a
    pos={0:(0,a),1:(0,M[0]-2*a),2:(0,a),6:(1,M[1]),10:(2,M[2])}
    z={1:[0,M[0]-a,0],6:[0,0,c]}
    assert all(sum(q[i] for q in z.values())<=w[i] for i in range(3))
    counts=0
    for j in range(-3,12):
        I=range(j,j+3)
        group={pos[i][0] for i in I if i in pos}
        assert len(group)<=1
        mass=sum((pos[i][1] for i in I if i in pos),F())
        rest=sorted([w[l]-sum(z[i][l] for i in I if i in z) for l in range(3)],reverse=True)
        # Rank-one deletion: one top eigenvalue A survives.
        # The other two have trace tr and determinant det by the rank-one formula.
        fraction=mass/M[next(iter(group))] if group else F()
        assert 0<=fraction<=1 and rest[0]>=A and sum(rest)>=1-mass
        tr=A+c-mass;det=A*c*(1-fraction)
        cap=sum(rest[:2])-A
        assert 2*cap>=tr and cap*cap-tr*cap+det>=0
        counts+=1
    gamma=1-sum(sum(row) for row in z.values())
    obj=gamma+(sum(v*v for v in w)-2*A*A-c*c)/(2*rho)
    old=2*mu-4*T+4*(x-kappa)*eps**3
    assert old-obj>0
    assert (old-obj)/eps==F(3,5)-F(747,100)*eps+F(29,5)*eps**2-F(28,25)*eps**3
    return dict(n=n,windows=counts,objective=str(obj),old_target=str(old),
                deficit_per_epsilon=str((old-obj)/eps))

def brute():
    cases=0
    for n in range(1,6):
        for a in product(range(3),repeat=n):
            total=sum(a)
            limits={}
            # Brute all nonnegative integer placements with total at most total.
            def search(i,prefix,alloc):
                if i<n:
                    for x in range(min(total,sum(a[:i+1]))-prefix+1):
                        search(i+1,prefix+x,alloc+[x])
                elif all(sum(alloc[j:])<=sum(a[j:]) for j in range(n)):
                    left=next((j for j in range(n) if alloc[j]),n)
                    right=next((j for j in range(n) if alloc[n-1-j]),n)
                    for l in range(min(left,n-1)+1):
                        for r in range(min(right,n-1-l)+1):
                            limits[l,r]=max(limits.get((l,r),0),prefix)
            search(0,0,[])
            for l in range(n):
                for r in range(n-l):
                    actual=limits[l,r]
                    expected=total-max(sum(a[:l]),sum(a[n-r:]))
                    assert actual==expected
                    cases+=1
    return cases
out=[exact(n) for n in (16,25,64,100,256,1000,10000,10**6)]
print(json.dumps(dict(status='pass',integer_cases=brute(),examples=out),indent=2))