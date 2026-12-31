"""Finite single-table optimum. Newton is used only to find trial points.
Global certificates use integer interval arithmetic and no numerical solver.
"""
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from math import isqrt, prod
import json

def small_solve(M):
    for j,row in enumerate(M):
        assert row[j]
        M[j]=row=[x/row[j] for x in row]
        for i,b in enumerate(M):
            if i!=j:M[i]=[x-b[j]*y for x,y in zip(b,row)]
    return [r[-1] for r in M]

def step(k,X,a,t,q):
    z=[x.sqrt() for x in q]+[D(0)]
    c=D(4)/3
    P=X*a*prod(1-x for x in q[1:])
    eq1=X+a-2*t-2*sum(z[i-1]*z[i] for i in range(1,k))
    eq2=t*(X-a)+t*t-q[-1]-c
    eq3=1-1/P
    norm=max(abs(eq1),abs(eq2),abs(eq3))
    w=[None]
    for i in range(1,k):
        b=1/(1-q[i])
        p=(z[i-1]+z[i+1])/z[i]
        f=a*b-p-(1/t if i==k-1 else 0)
        norm=max(norm,abs(f))
        diag=a*b*b+p/(2*q[i])
        row=[-f,-b,-1/(t*t) if i==k-1 else D(0)]
        if i>1:
            left=-1/(2*z[i-1]*z[i])
            diag+=left*w[-1][3]
            row=[v-left*u for v,u in zip(row,w[-1])]
        row.append(1/(2*z[i]*z[i+1]) if i<k-1 else D(0))
        assert diag>0
        w.append([v/diag for v in row])
    M=[[D(1),D(1),D(-2),-eq1],
       [t,-t,X-a+2*t,-eq2],
       [1/X,1/a,D(0),-eq3]]
    for i in range(k-1,0,-1):
        r,s,u,v=w[i]
        if i<k-1:
            r+=v*w[i+1][0]
            s+=v*w[i+1][1]
            u+=v*w[i+1][2]
        w[i]=(r,s,u)
        for j,b in ((0,-(z[i-1]+z[i+1])/z[i]),(1,-1 if i==k-1 else 0),(2,-1/(1-q[i]))):
            M[j][1]+=b*s
            M[j][2]+=b*u
            M[j][3]-=b*r
    dx,da,dt=small_solve(M)
    dq=[D(0)]+[r+s*da+u*dt for r,s,u in w[1:]]
    f=D(1)
    while not (X+f*dx>0 and a+f*da>0 and t+f*dt>0 and all(0<b+f*d<1 for b,d in zip(q[1:],dq[1:]))):
        f/=2
    return norm,X+f*dx,a+f*da,t+f*dt,[v+f*d for v,d in zip(q,dq)]
def trial(k,digits):
    with localcontext() as ctx:
        ctx.prec=digits+12
        r=D(7)/3
        X=2+2*r.ln()
        a=D(2)
        t=r/X
        q=[D(1)]+[max(1/D(i)**2,1/(1/(1-t)+k-i)**2,r.ln()/k) for i in range(2,k+1)]
        for j in range(60):
            e,X,a,t,q=step(k,X,a,t,q)
            if e<D(10)**(-digits):
                return X,a,t,q,j
        raise ArithmeticError((k,e,X,a,t))

GRID=38
S=10**GRID
def ceil(n,d):
    return -((-n)//d)
def low(x):
    return x.numerator*S//x.denominator
def root(x):
    assert x>=0
    return Q(isqrt((x.numerator*S*S)//x.denominator),S)
def fmt(v,d):
    return str(v//10**d)+'.'+str(v%10**d).zfill(d)
def enclosure(a,b,d=28):
    assert 0<a<=b and b-a<Q(1,10**d)
    return [fmt(a.numerator*10**d//a.denominator,d),fmt(ceil(b.numerator*10**d,b.denominator),d)]
def exact(k,X,q):
    assert S<X<9*S and len(q)==k and q[0]==S and all(0<x<S for x in q[1:])
    # Units of the integer grid, with directed rounding.
    L=S*S//X
    H=ceil(S*S,X)
    for y in q[1:]:
        L=L*S//(S-y)
        H=ceil(H*S,S-y)
    assert 0<L<=H<X
    z=[isqrt(y*S) for y in q]+[0]
    Z=[v+1 for v in z[:-1]]+[0]
    # Use the smallest grid t that is certified feasible by these bounds.
    sl=sum(z[i]*z[i-1] for i in range(1,k))
    sh=sum(Z[i]*Z[i-1] for i in range(1,k))
    T=ceil((X+H)*S-2*sl,2*S)
    assert T>0 and (X+H-2*T)*S<=2*sl
    g=Q((X+L-2*T)*S-2*sh,S*S)
    x,t,e=Q(X,S),Q(T,S),Q(q[-1],S)
    lamlo=t*(1-Q(H,X))
    lamhi=t*(1-Q(L,X))
    assert 0<lamlo<=lamhi and e<t*t<e+Q(4,3)
    D0=x*(Q(4,3)+e-t*t)
    # d_i in units of 1/S; accumulate the worst possible linear error.
    err=0
    for i in range(1,k):
        d=S if i==k-1 else 0
        lo=d+T*(z[i-1]+z[i+1])//Z[i]-ceil(T*H,S-q[i])
        hi=d+ceil(T*(Z[i-1]+Z[i+1]),z[i])-T*L//(S-q[i])
        assert lo<=hi
        err+=max(-lo*q[i],hi*(S-q[i]))
    B=lamhi*x+Q(4,3)+e-t*t-t*g+Q(err,S*S)
    D1=B*B/(4*lamlo)
    assert 0<D0<=D1 and D1-D0<Q(1,10**26)
    return dict(k=k,G=k+1,score=enclosure(D0,D1,24),
                coefficient=enclosure(root(3*D0**2),root(3*D1**2)+Q(1,S),24),
                trial=dict(X=X,q=q))
def run(k):
    X,_,_,q,_=trial(k,GRID+2)
    return exact(k,low(Q(X)),[low(Q(x)) for x in q])
def main():
    if not __debug__:raise RuntimeError("Enable assertions")
    from pathlib import Path
    import sys
    source=Path(__file__).resolve().with_name("trials.json")
    rows=[]
    if '--search' in sys.argv:
        for k in range(1,403):rows.append(run(k))
        source.write_bytes(json.dumps([x["trial"] for x in rows],separators=(',',':')).encode())
    else:
        trials=json.loads(source.read_bytes())
        assert len(trials)==402
        for k,w in enumerate(trials,1):rows.append(exact(k,w['X'],w['q']))
    for row in rows:del row['trial']
    a=[Q(0)]+[Q(r['score'][0]) for r in rows]
    b=[Q(0)]+[Q(r['score'][1]) for r in rows]
    d=[x-y for x,y in zip(a[1:],b[:-1])]
    e=[x-y for x,y in zip(b[1:],a[:-1])]
    assert all(w>0 for w in d)
    assert all(x>y for x,y in zip(d,e[1:]))
    return dict(status='pass',digits=GRID,rows=rows,
                steps=len(d),concavity=len(d)-1,smallest_lower=str(min(x-y for x,y in zip(d,e[1:]))))
if __name__=='__main__':print(json.dumps(main(),separators=(',',':')))
