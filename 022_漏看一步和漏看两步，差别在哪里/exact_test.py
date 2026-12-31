"""Four occupied positions, one split. Rational checks without eigensolvers."""
from fractions import Fraction as Q
from math import isqrt
import json
if not __debug__:raise RuntimeError("Enable assertions")

def calc(n):
    e=Q(1,n)
    mu=Q(1,3)
    rho=3*e**4
    t=e**2*(1-Q(9,20)*e)
    c=mu-2*t
    A=mu+t
    m=e**3
    N=mu+m
    M=mu-m/2
    p=e
    assert 0<p<N<A and 0<c<M and 2*c>A and 3*t>2*rho
    # Three basis directions have bottom weights b_i summing to 1.
    b1=(A-N)/(3*t)
    b2=(A-M)/(3*t)
    assert min(b1,b2)>0 and b1+2*b2==1
    z=c*b1/N
    # d(p) is the smaller root of u^2-(p+3t)u+3tp(1-z)=0.
    def poly(u):return u*u-(p+3*t)*u+3*t*p*(1-z)
    assert poly(0)>0 and poly(M-c)<0
    # All 3 whole windows require axis 1, since w1 >= A > N >= M.
    # v=c-w3 and y=w2-mu. No-switch bound has derivative >=0 in v.
    # gamma >= mu-4t-y-2v or mu+p-m-4t-2v in the two other branches.
    # Their spectral charge is (t-y)^2+(4t-y)v+v^2.
    assert t>m and 4*t-m>2*rho
    base=2*rho*c
    branch1=rho*(mu-4*t+m/2)+(t+m/2)**2
    branch2=rho*(mu+p-m-4*t)+(t-m)**2
    assert branch1>base and branch2>base
    # Layer construction gives equality. Check comparison with the 3-site family.
    assert t*t < rho*(mu-4*t) and rho<Q(1,15)
    root=4*rho**2+rho/3
    scale=10**50
    j=isqrt(root.numerator*scale**2//root.denominator)
    Tlo=Q(j,scale)-2*rho
    assert Tlo>t
    return dict(inverse_epsilon=n,rho=str(rho),value=str(base),
        branch1_margin=str(branch1-base),branch2_margin=str(branch2-base),
        gap_vs_three_sites_floor_1e40=4*rho*(Tlo-t)*10**40//1,
        scaled_coefficient=str((base/rho-2*mu+4*e**2)/e**3))
rows=[calc(n) for n in [100,200,500,1000,2000,5000,10000]]
assert all(r["scaled_coefficient"]=="9/5" for r in rows)
print(json.dumps(dict(status="pass",rows=rows),indent=2))
