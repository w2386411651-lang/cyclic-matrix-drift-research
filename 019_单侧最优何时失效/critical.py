"""Rational sign enclosures. All endpoints use exact integer arithmetic."""
from fractions import Fraction as Q
from math import isqrt
import json
S=10**42
def ceil(a,b):return -((-a)//b)
class I:
    def __init__(self,n,b=None):
        if b is None:
            q=Q(n)
            self.l=q.numerator*S//q.denominator
            self.u=ceil(q.numerator*S,q.denominator)
        else:
            self.l=n
            self.u=b
        assert self.l<=self.u
    def __neg__(self):return I(-self.u,-self.l)
    def __add__(self,x):
        t=iv(x)
        return I(self.l+t.l,self.u+t.u)
    __radd__=__add__
    def __sub__(self,x):return self+(-iv(x))
    def __rsub__(self,x):return iv(x)+(-self)
    def __mul__(self,x):
        t=iv(x)
        a=[v*w for v in (self.l,self.u) for w in (t.l,t.u)]
        return I(min(a)//S,ceil(max(a),S))
    __rmul__=__mul__
    def __truediv__(self,x):
        y=iv(x)
        assert y.l>0
        return self*I(S*S//y.u,ceil(S*S,y.l))
    def __rtruediv__(self,x):return iv(x)/self
    def out(self,d=18):
        assert self.l>0
        def show(a):return f"{a//10**d}.{a%10**d:0{d}d}"
        return [show(self.l//10**(42-d)),show(ceil(self.u,10**(42-d)))]
def iv(x):return x if isinstance(x,I) else I(x)
def sq(x):return iv(x)*x
def ln(x):
    x=iv(x)
    assert S<=x.l<=x.u<=10*S
    q=(x-1)/(x+1)
    v=q
    y=I(0)
    q2=q*q
    N=180
    for i in range(N):
        y+=v/(2*i+1)
        v*=q2
    tail=v/(2*N+1)/(1-q2)
    return 2*(y+I(0,tail.u))
def root(a,b,f):
    l=I(a).l;u=I(b).u
    assert f(I(l,l)).u<0 and f(I(u,u)).l>0
    while u-l>10**13:
        m=(l+u)//2
        v=f(I(m,m))
        if v.l>0:u=m
        else:
            assert v.u<0
            l=m
    return I(l,u)

def main():
    if not __debug__:raise RuntimeError('Enable assertions.')
    rc=root(3,4,lambda r:r-1-2*ln(r))
    r0=root(5,6,lambda r:r+1/r-2-2*ln(r))
    r1=root(5,6,lambda r:r-2-2*ln(r))
    X0=r0+1/r0
    E0=2*r0-X0
    J=(1-2/(r0-1/r0))
    cubic=J*J*J/(3*r0*r0)
    cutoff=I('6.8')
    assert (1+ln(r0)+sq(ln(r0))-r0).l>0
    assert ((r0-1)+r0*(cutoff-X0)/4-6).l>0
    x=I(Q(19,3))
    assert (sq(x-2)/4+sq(x-I('2.5'))/2-E0-6*(x-X0)).l>I('0.59').u
    assert (I(7)-r0).l>0 and (I('0.8')-(cutoff/2-1-ln(5))).l>0
    values=[]
    for rt in ('5.04','5.1','5.25','5.5','6','6.5','7'):
        r=I(rt)
        def terms(s):
            h=(s+1/s)/2-1-ln(s)
            c=(r/s-1+h)/2
            w=c-h
            X=s+1/s+2*w
            F=sq(c)+sq(w)-(s-1/s)*w
            return c,w,X,F
        s=root('5.034','6',lambda z:terms(z)[3])
        c,w,X,_=terms(s)
        assert s.l>r0.u and X.l>X0.u and X.u<cutoff.l and w.l>0
        E=s*(1+sq(1+c)+sq(w))-X
        joint=(r-1)*X-E
        if r.u<r1.l:alone=2*r*ln(r)
        else:
            assert r.l>r1.u
            def d1(x):
                m=x/2-ln(x)
                return m*(m+x-2)-(r-1)
            x=root('5.35','9',d1)
            assert x.l>r1.u
            alone=(r-1)*x-x*sq(x/2-ln(x))
        values.append(dict(r=rt,s=s.out(),X=X.out(),tail_slope=w.out(),one=alone.out(),
                           two=joint.out(),advantage=(joint-alone).out()))
    return dict(status='pass',rc=rc.out(),r0=r0.out(),r1=r1.out(),
        X0=X0.out(),cubic=cubic.out(),values=values)
if __name__=='__main__':print(json.dumps(main(),indent=2))
