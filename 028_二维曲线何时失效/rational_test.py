"""Exact rational check of the margins for the explicit 3-dimensional counterexample.
No allocation of length k. Uses the proven necessary inequalities, not a
floating-point subtraction of two traces. Also checks the scalar bound L.
"""
from fractions import Fraction as F
from math import comb
import json
h=F(1,10**6)
d=3*10**9
k=d+1
a=F(73,210)
b=F(64,210)
rho=F(1,d)/h
beta=a-F(1,3)
c=F(1,5000)
assert 2*a+b==1 and beta==F(1,70) and rho==F(1,3000)
assert h<1/32 and h*(c+2*h*h)<h
assert 1+h-(F(1,3)+6*h)<F(2,3)-4*h
assert 1+h-(F(2,3)-4*h)==F(1,3)+5*h
assert a-b-4*h>2*rho
assert 1-2*h*(1+h)>0
# The sum lost over pure positions >= (1-2hY)(Y-y3) - 1 -15h+3y3 >= 2y3 -22h.
assert 2*h+2*h*(1+h)**2+15*h<=22*h
branch1=(beta-8*h)**2-2*h*h
branch2=rho*(2*b-26*h)-2*h*h
ref=rho/((2-h)*(1-h))
assert min(branch1,branch2)>c and ref<F(1,5999)
assert c/ref>F(1199,1000)
# Uniform fourth-order scalar inequality, exact polynomial constants.
q=F(41,50); r=1-q
def A(q,b):return q*q*b+(1-2*q-2*q*q)*b*b+(2*q-1)*b**3
def D(q,b):return q*q+2*(1-2*q-2*q*q)*b+3*(2*q-1)*b*b
assert A(q,r)==F(6045696,10**8)
assert D(q,r)==F(2008,10**5)>0
assert A(q,r)+D(q,r)**2/4<F(1,16)
assert 2*(1-2*q-2*q*q)+2*(2*q-1)<=-2
assert -8+32*r<0
assert F(5,24)*F(2,3)**3==F(5,81)<F(1,16)
# Interpolation check of polynomial identities of degree at most 3 in each variable.
for j in range(5):
    p=F(j,4)
    assert D(p,1-p)==1-8*(1-p)+16*(1-p)**2-10*(1-p)**3
    assert A(p,1-p)==p*(1-p)*(1-4*p*(1-p))
    for i in range(5):
        x=F(i,4); s=1-p-x
        assert A(p,x)==p*x*(p-x)**2+p*p*x*s+s*x*x*(1-p)
print(json.dumps(dict(status="pass",arithmetic="exact rational",k=k,d=d,h=str(h),
                      rho=str(rho),first=str(branch1),second=str(branch2),old_upper=str(ref),
                      guaranteed_lower=str(c),relative_factor_lower=str(c/ref),
                      scalar_margin=str(F(1,16)-A(q,r)-D(q,r)**2/4)),indent=2))
