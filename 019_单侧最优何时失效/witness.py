"""Global one-table upper bounds versus feasible two-table lower bounds.
All inequalities are evaluated with integers, rational numbers and isqrt.
"""
import json
from fractions import Fraction as F
from pathlib import Path
from math import isqrt,prod
U=10**32

def digits(x,ceil=False,d=12):
    den=10**d
    n=-((-x.numerator*den)//x.denominator) if ceil else (x.numerator*den)//x.denominator
    assert n>=0
    return f"{n//den}.{n%den:0{d}d}"

def sqrt_bounds(x):
    m=isqrt(U*U*x.numerator//x.denominator)
    assert m>0
    return F(m,U),F(m+1,U)

def single_upper(r,x):
    assert 1<r<=5 and all(0<u<1 for u in x)
    P=1/prod(1-u for u in x)
    assert 1<P<r
    y=x+[r-P]
    lo,hi=map(list,zip(*(sqrt_bounds(u) for u in y)))
    # B is twice the sum of adjacent products.
    bl=2*sum(a*b for a,b in zip(lo,lo[1:]))
    bu=2*sum(a*b for a,b in zip(hi,hi[1:]))
    low=[P*lo[-2]/hi[-1]-bu]
    high=[P*hi[-2]/lo[-1]-bl]
    for i,v in enumerate(x):
        low.append((1-v)*(lo[i+1]+(lo[i-1] if i else 0))/hi[i])
        high.append((1-v)*(hi[i+1]+(hi[i-1] if i else 0))/lo[i])
    eta=max(high)-min(low)
    # log(r)<2, since exp(2)>1+2+2=5.
    return P*bl,P*bu+2*r*eta,eta

def split_value(r,ends,slopes,other):
    H=B=prev=F(0)
    caps=[]
    for s,v in zip(ends,slopes):
        assert s>prev and v>=0
        B+=v*(s-prev)
        H+=v*v*(s-prev)
        caps.append(prev+(1+B)**2/s-H)
        prev=s
    t,w=other
    assert w>=0 and t>prev
    h=t*w*w
    caps.extend([prev+1/t+2*w,t-h])
    X=min(caps)
    assert 0<h<H and 0<prev<X<t and X+h<=t
    # Independently check every threshold discontinuity of the two step functions.
    Z=[u-v for u,v in zip(caps[:-2],[0]+ends[:-1])]
    assert all(l>=m for l,m in zip(Z,Z[1:]))
    last=1/t+2*w
    for gate in [z for z in Z+[last] if z>-h]:
        a=max([s for s,z in zip(ends,Z) if z>gate]+[0])
        b=t if last>gate else 0
        assert max(a,b)>=X-gate
    return (r-1)*X-H-h,X,H,h

def main():
    if not __debug__:raise RuntimeError("Enable assertions.")
    trials=json.loads(Path(__file__).with_name('trials.json').read_bytes())
    S=trials['scale']
    assert S==10**14
    out=[]
    for w in trials['rows']:
        k=w['k']
        r=F(w['num'],w['den'])
        xs,ends,slopes,other=[[F(j,S) for j in w[l]] for l in ['x','ends','slopes','other']]
        assert len(xs)==k==len(ends)+1==len(slopes)+1 and len(other)==2
        l,u,eta=single_upper(r,xs)
        v,X,A,B=split_value(r,ends,slopes,other)
        assert v>u>l
        out.append(dict(r=str(r),k=k,one_lo=digits(l),one_hi=digits(u,True),
             two_lo=digits(v),gap_lo=digits(v-u),eta_hi=digits(eta,True,16),
             X_floor=digits(X),Eleft_floor=digits(A),Eright_floor=digits(B)))
    return dict(status="pass",rows=out)
if __name__=='__main__':print(json.dumps(main(),indent=2))
