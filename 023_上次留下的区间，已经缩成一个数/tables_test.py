"""Generate numerical proposals; recheck all finite threshold constraints with integers.
Run with no arguments for the stored cases, or --example for the small input.
"""
import json,math,sys
from pathlib import Path
from fractions import Fraction as F
S=10**12
if not __debug__:raise RuntimeError("Enable assertions")

def make(m,r,h):
    L=math.log(r);X=2+2*L
    lam=m/sum(math.exp(-h*j) for j in range(1,m+1))
    v=(X-1-1/lam)/2
    p=1/lam+v-L/math.sqrt(lam)
    E=lam*r*p*p-X+r
    eta=2*max((1-1/math.sqrt(lam))**2,r*(math.sqrt(lam)*p-1)**2)
    assert p>=1/math.sqrt(lam)
    def primitive(t):
        if t<=1:return lam*t*v
        b=min(t,r)
        return lam*b*(1/lam+v-math.log(b)/math.sqrt(lam))-1
    def inv(z):
        if z<=1:return 1/(1+lam*(1-z))
        if z<=r:return z
        if z>=X+E:return 4*m+4
        return min(4*m+4,lam*r*r*p*p/(X+E-z))
    nodes=[0.]*m
    tables=[[] for _ in nodes]
    left=right=0
    for i in range(1000000):
        M=lam*sum(nodes)/m
        if M>=X-eta+E:break
        j=i%m
        t=inv(M+eta)
        assert t>max(nodes)
        if t<1:left+=1
        if t>r:right+=1
        slope=(primitive(t)-primitive(nodes[j]))/(lam*(t-nodes[j]))
        k=round(S*lam*t)-round(S*lam*nodes[j])
        assert k>0 and slope>=-1e-13
        tables[j].append([k,max(0,round(S*slope))])
        nodes[j]=t
    else:raise ArithmeticError("Iteration cap")
    return tables,left,right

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

def example(m,r,h,tables,lo,hi):
    G=sum(map(len,tables))+1
    X,D=check(tables,r,G<230)
    return dict(m=m,r=str(r),h=h,G=G,left=lo,right=hi,
            X=str(X),D=str(D),floor_1e12=D*10**12//1)

if __name__=='__main__':
    if '--example' in sys.argv:
        print(json.dumps(dict(scale=S,tables=make(2,5/3,1/64)[0]),indent=2))
    else:
        samples=Path(__file__).with_name('integer_tables.json')
        if '--generate' in sys.argv:
            proposed=[[str(r),k,*make(m,float(r),2.**(-k))] for m,r in [(1,F(6,5)),(2,F(5,3)),(3,F(3,2)),(6,F(5,3))]
            for k in ([4,6,8,10,12,14,16,18] if m==2 else [4,6,8,10,12])]
            print(json.dumps(proposed,separators=(',',':')))
            sys.exit()
        sets=json.loads(samples.read_bytes())
        rows=[example(len(tables),F(r),2.**(-k),tables,lo,hi) for r,k,tables,lo,hi in sets]
        print(json.dumps(dict(status='pass',scale=S,rows=rows),indent=2))
