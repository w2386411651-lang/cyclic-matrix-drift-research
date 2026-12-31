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
r=F(5,3)
u,v=logbox(r)
a,b=sqrtbox(F(2,3))
C=20*a*u,20*b*v
K=15*a*u*u,15*b*v*v
assert C[0]>F('8.341747505104') and C[1]<F('8.341747505105')
assert K[0]>F('3.195883779444') and K[1]<F('3.195883779445')
A=F(3,2)
J=16*a*r*A*u*sqrtbox(A*u)[0],16*b*r*A*v*sqrtbox(A*v)[1]
# The root is sandwiched by two explicit rational points.
w=F("1.1996786402577338")
z=w+F(1,10**16)
assert logbox((w+1)/(w-1))[0]>2*w and logbox((z+1)/(z-1))[1]<2*z
B=w*sqrtbox(A/v)[0],z*sqrtbox(A/u)[1]
ref=json.loads(Path(__file__).with_name('tables_test-results.json').read_bytes())
entries=[];paired=[]
counts=json.loads(Path(__file__).with_name("audit_test-results.json").read_bytes())["counts"]
for d,q in zip(ref["rows"],counts,strict=True):
    assert all(q[x]==d[x] for x in ["G","m","r","corrected"])
    if d['m']!=2:continue
    value=F(d['D'])
    assert d['r']=='5/3'
    g=d['G']
    U,V=6*a*value,6*b*value
    error=C[0]-V,C[1]-U
    assert error[0]>0 and error[0]*g>K[1]
    l,h=sqrtbox(F(g))
    entries.append(dict(G=g,corrected=d["corrected"],outside=[q["left"],q["right"]],value_1e11=enc(U,V,11),scaled_gap_1e8=enc(g*error[0],g*error[1],8),
        scaled_remainder_1e6=enc((error[0]*g-K[1])*l,(error[1]*g-K[0])*h,6)))
    if d["corrected"]:
        new=value;gap=error
    else:
        assert entries[-2]["G"]==g and entries[-2]["corrected"] and new>value
        gain=6*a*(new-value),6*b*(new-value)
        paired.append(dict(G=g,gain_1e14=enc(*gain,14),
             gain_over_gap_1e9=enc(gain[0]/error[1],gain[1]/error[0],9),
             gain_over_residual_1e6=enc(g*gain[0]/(g*error[1]-K[0]),g*gain[1]/(g*error[0]-K[1]),6)))
print(json.dumps(dict(status="pass",C_1e16=enc(*C,16),K_1e16=enc(*K,16),
    J_1e14=enc(*J,14),B_1e14=enc(*B,14),rows=entries,paired=paired),indent=2))

