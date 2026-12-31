"""Directed rational enclosures for constants and the numerical table."""
from fractions import Fraction as F
from math import isqrt
import json
from pathlib import Path
if not __debug__:raise RuntimeError("Enable assertions")

def sqrtbox(x):
    N=10**34
    d=isqrt(x.numerator*N*N//x.denominator)
    assert F(d,N)**2<=x<F(d+1,N)**2
    return F(d,N),F(d+1,N)
def logbox(x):
    v=(x-1)/(x+1)
    assert 0<v<1
    n=145
    lo=2*sum(v**(2*k+1)/(2*k+1) for k in range(n))
    return lo,lo+2*v**(2*n+1)/((2*n+1)*(1-v*v))
def enc(a,b,digits):
    x=a*10**digits//1
    y=-((-b)*10**digits//1)
    assert x<=y
    return [x,y]
r=F(7,3)
u,v=logbox(r)
a,b=sqrtbox(F(3))
C=2*a*r*u,2*b*r*v
K=a*r*u*u,b*r*v*v
J=8*a*r*u*sqrtbox(u)[0]/3,8*b*r*v*sqrtbox(v)[1]/3
A=1
# Scalar estimates used to separate the mixed-side case.
def quad(m,d):
    # Minimum of 2r ln r + (X-2)^2/4 + m*(X-d)^2/4 - (r-1)*X over R.
    x=(2+m*d+2*(r-1))/(1+m)
    return 2*r*u+(x-2)**2/4+m*(x-d)**2/4-(r-1)*x
assert quad(1,F(2))>F("0.14") and quad(r,r+1/r)>F("0.14")
assert 2*r*u-(r-1)*(r+1/r)>F("0.14")
assert r*r-1-(2+2*v)*2*(r-1-u)>F("0.8")
assert r*r*v/(r-1)<F("3.47")
# The root is sandwiched by two explicit rational points.
w=F("1.1996786402577338")
z=w+F(1,10**16)
assert logbox((w+1)/(w-1))[0]>2*w and logbox((z+1)/(z-1))[1]<2*z
B=w*sqrtbox(A/v)[0],z*sqrtbox(A/u)[1]
ref=json.loads(Path(__file__).with_name('tables_test-results.json').read_bytes())
entries=[]
counts=json.loads(Path(__file__).with_name("audit_test-results.json").read_bytes())["counts"]
for d,q in zip(ref["rows"],counts,strict=True):
    g=d["G"];assert q["G"]==g
    value=F(d['D'])
    U,V=a*value,b*value
    error=C[0]-V,C[1]-U
    assert error[0]>0 and error[0]*g>K[1]
    l,h=sqrtbox(F(g))
    entries.append(dict(G=g,outside=[q["left"],q["right"]],value_1e11=enc(U,V,11),scaled_gap_1e8=enc(g*error[0],g*error[1],8),
        scaled_remainder_1e6=enc((error[0]*g-K[1])*l,(error[1]*g-K[0])*h,6)))
print(json.dumps(dict(status="pass",C_1e14=enc(*C,14),K_1e14=enc(*K,14),
    J_1e14=enc(*J,14),B_1e14=enc(*B,14),rows=entries),indent=2))