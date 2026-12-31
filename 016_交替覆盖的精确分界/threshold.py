"""Enclose the zero in the appendix with exact rational series bounds."""
from fractions import Fraction as Q
import json

def exp(z):
    assert 0<z<1
    a=u=Q(1)
    for i in range(1,30):
        u*=z/i
        a+=u
    return a,a+u*z/30/(1-z/31)

def logarithm(s):
    q=(s-1)/(s+1)
    assert 0<q<1
    q2=q*q
    a=0;u=q
    for j in range(180):
        a+=2*u/(2*j+1)
        u*=q2
    return a,a+2*u/361/(1-q2)

def check(s0,l0,h0,pairs,interval):
    s,l,h=map(Q,(s0,l0,h0))
    loglo,loghi=logarithm(s)
    p2=(s-1)**2/s
    a=(s-1/s)/2-loghi
    b=(s-1/s)/2-loglo
    assert a>0 and a*a>p2 and p2>4
    out=[]
    for z,(pmin,pmax) in zip((l,h),pairs):
        f,g=exp(z)
        lo=((a+z)**2-p2*g)*10**18
        hi=((b+z)**2-p2*f)*10**18
        assert pmin<lo<=hi<pmax
        dlo=(s*(f-1)+(1/g-1)/s-2*(1-1/s+z))*10**14
        dhi=(s*(g-1)+(1/f-1)/s-2*(1-1/s+z))*10**14
        assert Q(interval[0])<dlo<=dhi<Q(interval[1])
        out.append(dict(psi_scale18=[pmin,pmax],z=str(z)))
    assert pairs[0][0]>0>pairs[1][1]
    return dict(s=s0,bounds=out,D_scale14=interval),s+2-1/s+2*l,s+2-1/s+2*h
def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    a,lo,_=check("11.25917206504150","0.17793649404903489","0.17793649404903490",
        [(34,36),(-11,-9)],["-6.56","-6.52"])
    b,_,hi=check("11.25917206504152","0.17793649404904198","0.17793649404904199",
        [(25,26),(-20,-19)],["1.87","1.91"])
    L="13.52622857585125";H="13.52622857585129"
    assert Q(L)<lo<hi<Q(H)
    return dict(status="pass",X3=[L,H],brackets=[a,b],scope="one interval per side")
if __name__=="__main__":print(json.dumps(main(),indent=2))
