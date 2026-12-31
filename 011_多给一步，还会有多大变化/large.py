"""Certify C_G and C_(G+1) without constructing G-1 rows.
Newton supplies rational trial boxes only. Bounds use integer arithmetic.
"""
from decimal import Decimal as D,localcontext
from math import isqrt
from fractions import Fraction as Q
from pathlib import Path
import sys,json

def branch(n,r):
    # Solve the two implicit equations for U=h**2 and v by Newton iteration.
    U = r.ln()/n
    v = r*U/(2+2*r.ln()-r)
    for j in range(20):
        h = U.sqrt()
        beta = r-v*v
        X = 2*(1+(n-1)*U-2*h+v)
        f = -n*(1-U).ln()-((1+h)/(1-h)).ln()-(beta/(1+v)).ln()
        g = v*(1+v)*X-beta*(v+U)
        if max(abs(f),abs(g))<D('1e-170'):
            return U,v,f,g
        a = (n-1/h)/(1-U)
        b = 2*v/beta+1/(1+v)
        c = 2*v*(1+v)*(n-1-1/h)-beta
        d = (1+2*v)*X+2*v*(1+v)+2*v*(v+U)-beta
        det = a*d-b*c
        U,v = U+(b*g-d*f)/det,v+(c*f-a*g)/det
    raise ArithmeticError(n)



R=Q(7,3)
S=10**120
def ceil(n,d):return -((-n)//d)

def logratio(z):
    # outward bounds on 2 atanh(z), using 220 positive summands.
    assert 0<=z<=Q(1,2)
    a,b=z.numerator,z.denominator
    l=a*S//b
    h=ceil(a*S,b)
    x,y=l,h
    u=v=0
    for i in range(220):
        j=2*i+1
        u+=2*x//j
        v+=ceil(2*y,j)
        x=x*l*l//(S*S)
        y=ceil(y*h*h,S*S)
    assert Q(8,3)*Q(1,2)**441<1/Q(S)
    return Q(u,S),Q(v+1,S)

def signs(g,h,p):
    y=h*h
    v=y*p
    beta=R-v*v
    t=p*(1+v)/(1+p)
    z=beta/(2*t)-1-v+y+2*h
    assert z>0
    a,b=logratio((beta-1-v)/(beta+1+v))
    c,d=logratio(h)
    m,n=logratio(y/(2-y))
    # enclosures for -log(1-y)*f and -log(1-y)*(N(h,p)-g)
    return (y*(a+c)-z*n,y*(b+d)-z*m),(a+c-g*n,b+d-g*m)

def guess(g):
    with localcontext() as ctx:
        ctx.prec=210
        y,v,_,_=branch(g,D(7)/3)
        return [int(x*D(10)**75) for x in (y.sqrt(),v/y)]

def box(g,seed):
    assert g>=10000
    h,p=[Q(x,10**75) for x in seed]
    hh=[h-Q(1,10**69),h+Q(1,10**69)]
    pp=[p-Q(1,10**68),p+Q(1,10**68)]
    assert 0<hh[0]<hh[1]<=Q(1,20)
    assert Q(3,2)<pp[0]<pp[1]<2
    for i,x in enumerate(hh):
        for j,z in enumerate(pp):
            f,a=signs(g,x,z)
            assert f[1]<0 if j==0 else f[0]>0
            assert a[0]>0 if i==0 else a[1]<0
    # Anchor at h, and use |p'(h)| < 2.9 throughout the box.
    assert signs(g,h,p-Q(1,10**70))[0][1]<0
    assert signs(g,h,p+Q(1,10**70))[0][0]>0
    l,u=hh
    vl,vu=l*l*pp[0],u*u*pp[1]
    fl,fu=g*l*l-2*u+vl,g*u*u-2*l+vu
    assert fl>0
    err=Q(1,10**74)
    lo=2*(R-vu*vu)*fl-err
    hi=2*(R-vl*vl)*fu+err
    s=isqrt(3*S*S)
    assert 0<lo<hi
    return lo*Q(s,S),hi*Q(s+1,S)

def bounds(l,u,n=56):
    def show(z):
        x,y=divmod(z,10**n)
        return str(x)+'.'+str(y).zfill(n)
    assert 0<l<u
    return [show(l*10**n//1),show(-(-u*10**n//1))]

def run(g):
    seeds=[guess(i) for i in (g,g+1)]
    x,y=box(g,seeds[0])
    a,b=box(g+1,seeds[1])
    assert a>y and (b-x)-(a-y)<Q(1,10**57)
    return dict(G=g,centers_1e75=seeds,C=bounds(x,y),next_C=bounds(a,b),
                gain=bounds(a-y,b-x),scaled=bounds((a-y)*g*g,(b-x)*g*g,16))
def main():
    if not __debug__:raise RuntimeError("Enable assertions")
    # 1.8 sqrt(G-1) > 179, so J7 is less than 10^-74.
    t=Q(1)
    s=t
    for j in range(1,221):
        t=t*179/j
        s+=t
    assert 179**2<Q('1.8')**2*9999 and s>10**76
    cases=[int(i) for i in sys.argv[1:]] or [10**i for i in (4,5,6,8,10,12,15,18)]
    assert all(10000<=g<=10**18 for g in cases)
    return dict(status='pass',cases=[run(g) for g in cases])
if __name__=='__main__':print(json.dumps(main(),indent=2))
