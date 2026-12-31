"""Integer enclosures for chain coefficients. Python standard library only."""
from fractions import Fraction as Q
import json
DIG=110
S=10**DIG

def up(p,q):return -((-p)//q)
def show(x,d=76,upper=False):
    v=x.numerator*10**d
    n=up(v,x.denominator) if upper else v//x.denominator
    return str(n//10**d)+'.'+str(n%10**d).zfill(d)
def box(a,b,d=76):
    assert 0<=a<=b
    return [show(a,d),show(b,d,True)]
def bound(n):
    m=n-1
    lo=[S]+[0]*m
    hi=[S]
    for j in range(1,m):
        if j==1:hi.append(3*S//4)
        else:hi.append(up(S,3**(2**(j-2))))
    hi.append(0)
    # Every global minimizer lies in the initial box by the Hessian argument.
    def step(t,fn):
        return [S]+[fn(t[i-1]**2,2*(S-t[i+1])) for i in range(1,m)]+[0]
    for it in range(2000):
        a=step(lo,lambda p,q:p//q)
        b=step(hi,up)
        l=[max(u,v) for u,v in zip(a,lo)]
        h=[min(u,v) for u,v in zip(b,hi)]
        assert all(u<=v for u,v in zip(l,h))
        if l==lo and h==hi:break
        lo,hi=l,h
    assert max(v-u for u,v in zip(lo,hi))<=100
    assert all(lo[i]>hi[i+1] for i in range(m))
    den=S**3
    L=Q(sum((S-hi[i])*lo[i-1]**2 for i in range(1,m+1)),den)
    H=Q(sum((S-lo[i])*hi[i-1]**2 for i in range(1,m+1)),den)
    assert H-L<Q(1,10**102) and H<=1
    # finite-row linear improvement, continuous logarithmic improvement
    d=box(Q(sum(lo[:-1]),2*S),Q(sum(hi[:-1]),2*S))
    a=box(Q(S-hi[1],S)+Q(lo[m-1]**2,2*S*S),Q(S-lo[1],S)+Q(hi[m-1]**2,2*S*S))
    return dict(n=n,m=m,steps=it+1,coefficient=box(L,H),saving=box(1-H,1-L),
        x=[box(Q(S-r,S),Q(S-l,S)) for l,r in zip(lo,hi)],
        linear=d,logarithmic=a)
def main():
    if not __debug__:raise RuntimeError("Run with assertions enabled")
    rows=[bound(n) for n in range(2,10)]
    assert rows[0]['coefficient']==box(Q(1),Q(1))
    assert rows[1]['coefficient']==box(Q(3,4),Q(3,4))
    for a,b in zip(rows,rows[1:]):
        diff=Q(a['coefficient'][0])-Q(b['coefficient'][1])
        assert diff>0
        b['improvement']=box(diff,Q(a['coefficient'][1])-Q(b['coefficient'][0]))
    m=rows[-1]['m']
    L,H=map(Q,rows[-1]['coefficient'])
    rem=Q(1,3**(2**(m-1)))
    assert rem<Q(1,10**61)
    L-=rem
    # Display a conservative 60-place envelope.
    return dict(status='pass',rows=rows,unlimited=box(L,H,60),saving=box(1-H,1-L,60),
        remaining_after_nine=[0,str(rem)],integer_scale=DIG)
if __name__=='__main__':print(json.dumps(main(),indent=2))
