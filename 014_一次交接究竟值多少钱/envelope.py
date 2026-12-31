"""Optimal slopes for one fixed table. Input integer, Decimal or str, at chosen precision.
For use as numerical code, inspect residuals and allow for rounding near a threshold.
The exact rational examples are verified separately by sharp.py.
"""
from decimal import Decimal as D, localcontext
from itertools import product,combinations
import json
ZERO,ONE=D(0),D(1)

def solve(X,rows):
    """rows = list of (end, previous global endpoint). See (D9)-(D11).
    Empty tables may be passed in. Returns cost and list of slopes.
    """
    X=D(X)
    if not rows:return ZERO,[]
    stack=[]
    r=[D(t) for t,s in rows]
    a=[D(s) for t,s in rows]
    k=len(rows)
    for i in range(k):
        if not 0<=a[i]<r[i] or (i and r[i-1]>a[i]):raise ValueError("Invalid positions")
        while stack:
            j,start=stack[-1]
            p=((a[i]-a[j])*r[i]*r[j]/(r[i]-r[j])).sqrt()
            if p>start:break
            stack.pop()
        stack.append((i,p if stack else ONE))
    j=stack[0][0]
    left=X-a[j]-1/r[j]
    slopes=[ZERO]*k
    if left<=0:return ZERO,slopes
    for h,(i,p) in enumerate(stack):
        delta=left*r[i]/2
        if h+1<len(stack):delta=min(delta,stack[h+1][1]-p)
        if delta<=0:break
        slopes[i]=delta/r[i]
        cost=a[i]+(p+delta)**2/r[i]-X
        left-=2*slopes[i]
        if h+1==len(stack) or p+delta<stack[h+1][1]:break
    for i in range(k-2,-1,-1):slopes[i]+=slopes[i+1]
    return cost,slopes

def schedule(X,endpoints,labels,available):
    """Compute (D5) cost, slopes by label and end slack for one assignment.
    A negative end slack makes it infeasible. Check nearly zero slack separately.
    """
    if not endpoints or len(labels)!=len(endpoints):raise ValueError("Invalid assignment")
    rows={j:[] for j in available}
    previous=ZERO
    for end,j in zip(endpoints,labels):
        end=D(end)
        if end<=previous:raise ValueError("Invalid endpoints")
        rows[j].append((end,previous))
        previous=end
    tables={j:solve(X,r) for j,r in rows.items()}
    costs=[v[0] for v in tables.values()]
    return sum(costs),{j:v[1] for j,v in tables.items()},previous-D(X)-min(costs)

def check(X,rows):
    cost,v=solve(X,rows)
    # Independently recompute m,H,Z from (D3).
    x=H=F=ZERO
    m=[]
    err=ZERO
    inactive=0
    tol=D('1e-52')
    for i,(end,prev) in enumerate(rows):
        H+=(end-x)*v[i]**2
        F+=(end-x)*v[i]
        x=end
        m.append((1+F)/x)
        slack=x*m[-1]**2-H+prev-X
        err=max(err,-slack,-v[i])
        if slack>tol:inactive+=1
        # The recovered slopes determine all multipliers, even for inactive rows.
        p=ONE+sum(rows[j][0]*(v[j]-(v[j+1] if j+1<len(v) else 0)) for j in range(i))
        q=p+end*(v[i]-(v[i+1] if i+1<len(v) else 0))
        err=max(err,p-q,abs(slack*(q-p)))
    beta=q
    p=ONE
    mult=[]
    for i,(end,prev) in enumerate(rows):
        q=p+end*(v[i]-(v[i+1] if i+1<len(v) else 0))
        mult.append(beta*(1/p-1/q))
        p=q
    for i in range(len(rows)):
        g=(1+sum(mult[i:]))*v[i]-sum(a*b for a,b in zip(mult[i:],m[i:]))
        err=max(err,abs(g))
    err=max(err,abs(H-cost))
    assert err<tol,(X,rows,v,err)
    return err,inactive

def main():
    if not __debug__:raise RuntimeError("Enable assertions")
    with localcontext() as ctx:
        ctx.prec=80
        peak=ZERO
        tests=inactive=0
        grid=list(map(D,('0.03125','0.25','0.5','1','2','5','10','100','128','35000')))
        for X in map(D,('0.5','1','1.5','2','4','7','10','64','1024')):
            for mask in product([0,1],repeat=len(grid)):
                rows=[(t,grid[i-1] if i else ZERO) for i,t in enumerate(grid) if mask[i]]
                if not rows:continue
                e,k=check(X,rows)
                tests+=1
                peak=max(peak,e)
                inactive+=k
        enum=[]
        for X,points in [(8,[5,84,8000]),(10,[7,180,35000])]:
            best={}
            for n in (1,2,3):
                for endpoints in combinations(points,n):
                    for letters in product('AB',repeat=n-1):
                        name='A'+''.join(letters)
                        cost,_,gap=schedule(X,endpoints,name,'AB')
                        if gap<-D('1e-55'):continue
                        for cat in ['any']+(['block'] if name!='ABA' else []):
                            if cat not in best or cost<best[cat][0]:
                                best[cat]=(cost,name,endpoints)
            assert best['any'][1]=='ABA' and best['block'][1]=='AA'
            enum.append(dict(X=X,J=str(best['any'][0]),K=str(best['block'][0])))
        return dict(status='pass',tests=tests,slack_rows=inactive,peak_error=str(peak),examples=enum)
if __name__=='__main__':print(json.dumps(main(),indent=2))
