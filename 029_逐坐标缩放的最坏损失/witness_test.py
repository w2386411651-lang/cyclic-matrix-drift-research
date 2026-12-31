"""Build witnesses for (T9). Check (T10) by solving the scalar problem.
No general-purpose nonlinear optimizer or global-search claim.
"""
from decimal import Decimal as D,localcontext
import numpy as np
import json
from collections import Counter
cnt=Counter()
peak=0.
def check(error):
    global peak
    v=float(np.max(error))
    assert np.isfinite(v) and v<1e-10
    peak=max(peak,v)
def case(k,d,t):
    s=1-t; g=k-d; m=2*d-k
    def seg(i,l):return [(i+j)%k for j in range(l)]
    if m<=0:
        separate=[seg(1-d,d),seg(1,d)]
        joint=[seg(0,d)]
        points=[]
    else:
        C=(m+g-1)//g
        separate=[seg(1+g,d),seg(1,d)]
        joint=[seg(min(g+1+j*g,k-g)+g,d) for j in range(C)]
        points=[g+1+j*g for j in range(C)]
    assert all(len(set(W)&{0,1})==1 for W in separate)
    assert all({0,1}<=set(W) for W in joint)
    assert all(set(points)<=set(W) for W in separate)
    assert not points or all(len(set(points)-set(W))==1 for W in joint)
    A=np.diag([1,s]); root=np.sqrt(1-t*t)
    U=np.array([[t,-root],[root,t]])
    B=U@A@U.T
    L,sv,Rh=np.linalg.svd(A@B)
    rotated=B@(L@Rh).T
    nu,mu=sv
    H=2*s*s+t*t*(1-s*s)**2
    check(abs(np.trace(A@rotated)-sv.sum()))
    check(abs(sum(sv*sv)-H))
    check(abs(np.linalg.svd(rotated,compute_uv=False)-[1,s]))
    for W in joint:
        assert W.index(0)+1==W.index(1)
    cnt["budgets"]+=1
    def diagonal(Z,expected):
        check(Z-1)
        check(-Z)
        check(abs(Z.prod(axis=0).sum()-expected))
        for W in separate:check(min(Z[W].prod(axis=0))-s)
        for W in joint:
            pair=Z[W].prod(axis=0)
            check(min(pair)-mu)
            check(pair@pair-H)
            cnt["joint_windows"]+=1
        cnt["witnesses"]+=1
    Z=np.ones((k,2)); Z[0,0]=s; Z[1,1]=mu
    diagonal(Z,s+mu)
    for v in np.linspace(s*s,mu,6 if m>0 else 1):
        Z=np.ones((k,2))
        r=(s*s/v)**(1/(len(points)+1))
        Z[points,0]=r
        e=r**len(points)
        Z[:2,0]=s/e
        Z[0,1]=np.sqrt(H-v*v)
        diagonal(Z,s*s/e+np.sqrt(H-v*v))
def transition(rho,j):
    t=D(10)**(-j); s=1-t
    # g=1, eta=1/(C+1), xi=2t
    M=(1/(2*t*rho)).to_integral_value() if rho else (1/t**2)
    alpha=1/M
    H=2*s*s+t*t*(1-s*s)**2
    mu=((4*s*s+t*t*(1-s*s)**2).sqrt()-t*(1-s*s))/2
    nu=(H-mu*mu).sqrt()
    lo=s*s; hi=mu
    for _ in range(135):
        z=(lo+hi)/2
        if (1-alpha)*(s*s/z)**alpha>z/(H-z*z).sqrt():lo=z
        else:hi=z
    v=(lo+hi)/2
    gap=(mu+nu-max(s+mu,v*(s*s/v)**alpha+(H-v*v).sqrt()))/(t*t)
    cnt['curve']+=1
    theory=1-max(D(0),1-rho)**2
    assert abs(gap-theory)<80*t
    return str(gap.quantize(D("1e-12")))
for k in range(3,34):
    for d in range(2,k):
        for t in (.25,.1,.01,.0001):case(k,d,t)
with localcontext() as ctx:
    ctx.prec=76
    curve={str(r):[transition(D(r),j) for j in [3,6,12,18]] for r in ["0",".1",".25",".5",".75","1","2"]}
print(json.dumps(dict(status="pass",counts=cnt,max_excess=peak,examples=curve),indent=2))
