"""Generate numerical proposals; recheck all finite threshold constraints with integers.
Run with no arguments for the stored cases, or --example for the small input.
"""
import json,math,sys
from pathlib import Path
from fractions import Fraction as F
S=10**14
if not __debug__:raise RuntimeError("Enable assertions")

def bump(x):
    """g(x) = w^2 - 1 - min(x,0)^2, w*tanh(w+x)=1."""
    if x>18:return 0.0
    lo=max(1.,-x); hi=lo+1.
    for _ in range(48):
        w=(lo+hi)/2
        if w*math.tanh(w+x)>1:hi=w
        else:lo=w
    return (w+min(0,x))*(w-min(0,x))-1

def make(m,r,h,correct=True):
    assert m==1 and r==7/3
    L=math.log(r);X=2+2*L
    lam=m/sum(math.exp(-h*j) for j in range(1,m+1))
    v=(X-1-1/lam)/2
    p=1/lam+v-L/math.sqrt(lam)
    d=math.sqrt((m+1)*h/2)
    def reciprocal(t):
        if t<1:y=1+1/lam-t
        elif t<=r:y=1/(lam*t)
        else:y=1/(lam*r)-(t-r)/(lam*r*p)**2
        if correct:y-=d*d*(bump((t-1)/d)+bump((r-t)/(r*d))/r)
        return y
    tables=[[] for _ in range(m)]
    length=[0.]*m; mass=[1.]*m; en=[0.]*m; ts=[None]*m
    end=1.25*r
    for j in range(2000000):
        t=sum(length)/m
        if t>=X:break
        i=j%m
        a=length[i]; prev=ts[i]
        if prev==end:
            slope=0.
            s=min(4*m+4,mass[i]**2/(X+en[i]-t))
        else:
            t=min(t,end)
            y=reciprocal(t); s=1/y
            if not a:slope=(X-t-y)/2
            else:
                assert t>prev and s>a
                slope=(mass[i]-math.sqrt((t-prev)/(1/a-y)))/a
        k=round(S*s)-round(S*a)
        assert k>0
        slope=max(slope,0.)
        tables[i].append([k,round(S*slope)])
        mass[i]+=(s-a)*slope;en[i]+=(s-a)*slope*slope
        ts[i]=t if prev!=end else end
        length[i]=s
    else:raise ArithmeticError("Iteration cap")
    return tables

def propose():
    for k in [4,6,8,10,12,14,16,18]:
        yield [k,make(1,7/3,2.**(-k))[0]]

def check(k,table):
    # Single nonempty table; the opposite one is empty, lower threshold 0.
    a=B=E=0;best=None;last=None;positive=0
    for d,v in table:
        assert d>0 and v>=0
        a+=d;B+=d*v;E+=d*v*v
        z=F((S*S+B)**2-a*E,a)  # in units S^(-3)
        assert last is None or last>=z
        if z>0:
            bound=z+(a-d)*S*S
            best=bound if best is None else min(bound,best)
            positive=a
        last=z
    assert positive>0
    X=min(positive*S*S,best)/S**3
    D=F(4,3)*X-F(E,S**3)
    assert D>0
    return dict(k=k,G=len(table)+1,X=str(X),D=str(D))

if __name__=='__main__':
    if '--generate' in sys.argv:
        print(json.dumps(list(propose()),separators=(',',':')))
    elif '--example' in sys.argv:
        print(json.dumps(dict(scale=S,table=make(1,7/3,1/16)[0]),indent=2))
    else:
        items=json.loads(Path(__file__).with_name('integer_tables.json').read_bytes())
        rows=[check(k,t) for k,t in items]
        print(json.dumps(dict(status='pass',scale=S,rows=rows),indent=2))