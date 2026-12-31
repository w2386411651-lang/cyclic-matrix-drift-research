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
        if t>=X+min(en):break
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

def control(target,initial):
    # Tune the control's step for the very same number of rows.
    h=initial
    lo,hi=0.,float("inf")
    for _ in range(36):
        tbl=make(2,5/3,h,False)
        n=sum(map(len,tbl))
        if n==target:return tbl,h
        if n>target:lo=h
        else:hi=h
        h*=n/target
        if not lo<h<hi:h=(lo+hi)/2
    raise ArithmeticError("Row count not reached")

def propose():
    for m,r in [(1,F(6,5)),(2,F(5,3)),(3,F(3,2)),(6,F(5,3))]:
        for k in ([6,8,10,12,14,16,18] if m==2 else [8,10,12]):
            h=2.**(-k)
            tbl=make(m,float(r),h)
            yield [str(r),k,tbl,True,h]
            if m==2:
                other,hc=control(sum(map(len,tbl)),h)
                yield [str(r),k,other,False,hc]

def check(tables,r,brute=False):
    m=len(tables);events={};energy=[]
    for table in tables:
        a=B=E=0
        last=None
        for d,v in table:
            assert d>0 and v>=0
            a+=d;B+=d*v;E+=d*v*v
            value=F((S*S+B)**2-a*E,a) # units S^(-3)
            assert last is None or last>=value
            events[value]=events.get(value,0)+d
            last=value
        energy.append(E)
    base=F(-min(energy))
    total=0;bound=None
    for z in sorted(events,reverse=True):
        if z<=base:break
        x=m*z+total*S*S
        if bound is None or x<bound:bound=x
        total+=events[z]
    last=m*base+total*S*S
    if bound is None or last<bound:bound=last
    if brute:
        knots=[base]+[k for k in events if k>base]
        all_limits=[m*z+S*S*sum(l for k,l in events.items() if k>z) for z in knots]
        assert min(all_limits)==bound
    assert bound>=0
    return bound/(m*S**3),((r-1)*bound-sum(energy))/(m*S**3)

def example(m,r,h,tables,correct):
    G=sum(map(len,tables))+1
    X,D=check(tables,r,G<230)
    return dict(m=m,r=str(r),h=h,G=G,corrected=correct,
            X=str(X),D=str(D),floor_1e12=D*10**12//1)

if __name__=='__main__':
    if '--example' in sys.argv:
        print(json.dumps(dict(scale=S,tables=make(2,5/3,1/64)),indent=2))
    else:
        samples=Path(__file__).with_name('integer_tables.json')
        if '--generate' in sys.argv:
            proposed=list(propose())
            print(json.dumps(proposed,separators=(',',':')))
            sys.exit()
        sets=json.loads(samples.read_bytes())
        rows=[example(len(tables),F(r),h,tables,correct) for r,k,tables,correct,h in sets]
        print(json.dumps(dict(status='pass',scale=S,rows=rows),indent=2))

