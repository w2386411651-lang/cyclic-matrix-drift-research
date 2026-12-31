"""Cross-check the action and the stationarity remainder using only the standard library."""
from math import atanh, sqrt, fsum, sin, cos, exp
import json
if not __debug__:raise RuntimeError("Enable assertions")

def f(x):
    # Solve in z=1/w. The integration grid below avoids log singularities.
    a,b=0.,1.
    for _ in range(52):
        z=(a+b)*.5
        if atanh(z)-1/z<x:a=z
        else:b=z
    z=(a+b)*.5
    return 1/(z*z),2*(z-1/z)

def mid(n,a,b,fun):
    h=(b-a)/n
    return fsum(fun(a+(i+.5)*h) for i in range(n))*h
w=sqrt(f(0)[0])
def exterior(z):
    return (1+(1-atanh(z)/z)**2)/(1-z*z)
def interior(z):
    return 2*(1-z*z)/z**4
out=[]
for n in [1024,4096,16384,65536]:
    neg=mid(n,0,1/w,exterior)
    pos=mid(n,1/w,1,interior)
    mass=mid(n,0,1/w,lambda z:1/(1-z*z))
    reduction=mid(n,1/w,1,lambda z:1/(z*z))
    out.append(dict(n=n,negative=neg,positive=pos,total=neg+pos,
                    exterior_mass=mass,net_mass=mass-reduction))
assert abs(out[-1]["total"]-4/3)<1e-9
assert abs(mass-w)<1e-9 and abs(mass-reduction-1)<1e-9

# Integrate the cost difference two ways for positive and negative perturbations.
def cost(x,u,v):
    return ((v-2*min(x,0))**2/4+1/u+(u-2 if x>=0 else 0))
grid=[]
for j in range(-10240,10240):
    x=(j+.5)/2048
    y,v=f(x)
    grid.append((x,y,v,cost(x,y,v)))
errors=[];gains=[]
for freq in (0,1,3,5):
    for amp in (-.65,-.03,.05,.48):
        lhs=[];rhs=[]
        for x,y,v,base in grid:
            a=amp*(1-x*x/25)**3
            da=-6*amp*x/25*(1-x*x/25)**2
            shift=a*cos(freq*x)
            diff=da*cos(freq*x)-freq*a*sin(freq*x)
            assert y+shift>0
            lhs.append(cost(x,y+shift,v+diff)-base)
            rhs.append(diff**2/4+shift**2/((y+shift)*y**2))
        gains.append(fsum(lhs)/2048)
        errors.append(abs(fsum(lhs)-fsum(rhs))/2048)
assert min(gains)>0 and max(errors)<1e-10
print(json.dumps(dict(status="pass",root=w,quadrature=out,variations=len(gains),
    min_increment=min(gains),worst_identity_error=max(errors)),indent=2))
