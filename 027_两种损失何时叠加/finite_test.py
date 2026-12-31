"""Check all omitted positions of finite mixed examples and their limiting coefficients."""
import json,math
from decimal import Decimal as D, localcontext
import numpy as np
def case(g,k,q,h):
    global worst
    r=1-q
    p=math.sqrt(q*r)
    a=h/2
    s=1-a
    u=1.5*(q-r)*p*a*a
    A=np.eye(2)-a*np.array([[q,p],[p,r]])
    B=(np.eye(2)-a*np.array([[q,-p],[-p,r]]))@np.array([[1-u*u,2*u],[-2*u,1-u*u]])/(1+u*u)
    Q,R=A@B,B@A
    l0=np.linalg.svd(Q,compute_uv=False)[1]
    sr,l=np.linalg.svd(R,compute_uv=False)
    m=(k-2*g-1)//g
    assert m==math.ceil((k-3*g)/g)
    v=l*(l/s**2)**(1/m)
    x=math.sqrt(np.linalg.norm(Q)**2-v*v)
    assert s*s<l<s<x<=1 and v<=l0 and x<=sr and (1+2/m)*v*v<=x*l,(g,k,q,h,v,l0,s*x)
    Z=np.ones((k,2))
    Z[[0,g+1],0]=l/s
    Z[2*g+1+g*np.arange(m),0]=(s*s/l)**(1/m)
    Z[0,1]=x
    full=Z.prod(axis=0)
    assert np.max(abs(full-[l,x]))<3e-12
    # Iterate positions in actual cyclic order, deleting each gap once.
    sv=[np.linalg.svd(M,compute_uv=False) for M in (A,B,Q,R)]
    logprefix=np.r_[np.zeros((1,2)),np.log(np.vstack((Z,Z))).cumsum(axis=0)]
    z=np.exp(logprefix[k]-logprefix[g:g+k]+logprefix[:k])
    start=(np.arange(k)+g)%k
    a0=(-start)%k
    a1=(g+1-start)%k
    which=np.where(a0>=k-g,1,np.where(a1>=k-g,0,np.where(a1<a0,3,2)))
    assert np.count_nonzero(which==3)==1 and np.count_nonzero(which<2)==2*g
    dif=np.cumsum(np.sort(z)**2-np.sort(np.array(sv)[which])**2,axis=1)
    worst=max(worst,float(dif.max()))
    assert dif.max()<2e-11
    # Check cover and sharpness of the concavity bound.
    covered=np.zeros(k,dtype=int)
    for i in [k-g+1,1,g+1]+[min(2*g+1+g*j,k-g) for j in range(m)]:
        covered[(i+np.arange(g))%k]+=1
    assert covered.min()>=1
    ys=np.linspace(0,l,101)
    w=ys*(ys**2/(s*s*l))**(1/m)
    assert (ys+np.sqrt(np.sum(Q**2)-w**2)).max()<=l+x+1e-12
    counts["cases"]+=1
    counts["windows"]+=k
    counts["tail_sums"]+=2*k
def limit(q,h,g,extra):
    r=1-q
    t=q-r
    a=h/2
    p=(q*r).sqrt()
    u=D('1.5')*t*p*a*a
    al,be=(1-u*u)/(1+u*u),2*u/(1+u*u)
    s=1-a
    H=2*s*s+(1-s*s)**2*t*t
    T=(2*s+t*t*a*a)*al+2*t*p*a*a*be
    def sv(z):
        b=(1-s*s)*z
        return ((4*s*s+b*b).sqrt()-b)/2
    l=sv(t*al+2*p*be)
    d=int(20*g/h**3)+extra
    m=(d-g-1)//g
    v=l*((l/s**2).ln()/m).exp()
    x=(H-v*v).sqrt()
    assert s*s<l<s<x<=1 and v<=sv(t) and x<=s*s/l and (1+D(2)/m)*v*v<=x*l
    val=(T-l-x)/h**4
    goal=D('.05')*r+t*t*q*r/2
    return float(h),float(val),float(goal),float(abs(goal-val))
counts={"cases":0,"windows":0,"tail_sums":0}
worst=0
for g in (1,2,3,5,8,13):
    for extra in range(g):
        for q in (.76,.8,.82,.85):
            case(g,2501*g+extra,q,.2)
tables=[]
with localcontext() as ctx:
    ctx.prec=75
    for q in ('.76','.8','.82','.85'):
        for g,extra in ((1,0),(7,4)):
            rows=[limit(D(q),D(10)**(-j),g,extra) for j in range(1,9)]
            assert rows[-1][-1]<1e-8 and all(b[-1]<a[-1] for a,b in zip(rows,rows[1:]))
            tables.append(dict(q=q,g=g,extra=extra,rows=rows))
print(json.dumps(dict(status="pass",counts=counts,max_tail_excess=worst,
                      fields=['xi','scaled_gap','target','absolute_error'],convergence=tables),indent=2))
