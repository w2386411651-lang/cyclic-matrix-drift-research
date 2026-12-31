"""Rational sign enclosures. All certified endpoints use exact integer arithmetic."""
from fractions import Fraction as Q
from math import isqrt
import json,math,sys
S=10**48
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
        return [show(self.l//10**(48-d)),show(ceil(self.u,10**(48-d)))]
def iv(x):return x if isinstance(x,I) else I(x)
def sq(x):return iv(x)*x
def sqrt(x):
    v=iv(x)
    assert v.l>=0
    return I(isqrt(v.l*S),isqrt(v.u*S)+1)
def log_core(x):
    q=(x-1)/(x+1)
    assert 0<=q.l and q.u<S//2
    y=I(0);v=q;q2=q*q
    for j in range(60):
        y+=v/(2*j+1)
        v*=q2
    tail=v/121/(1-q2)
    return 2*(y+I(0,tail.u))
ln2=log_core(I(2))
def ln(x):
    x=iv(x)
    assert x.l>=S
    n=0
    while x.l>2*S:
        x=x/2;n+=1
    return n*ln2+log_core(x)
def root(a,b,f):
    l=I(a).l;u=I(b).u
    assert f(I(l,l)).u<0 and f(I(u,u)).l>0
    while u-l>10**18:
        m=(l+u)//2
        v=f(I(m,m))
        if v.l>0:u=m
        else:
            assert v.u<0
            l=m
    return I(l,u)

def p(s):return (s-1)/sqrt(s)
def k(s):return (s-1/s)/2-ln(s)
R0=root(5,6,lambda y:y+1/y-2-2*ln(y))
R1=root(5,6,lambda y:y-2-2*ln(y))
S2=root(10,11,lambda y:k(y)-p(y))
R2=S2*(2+p(S2))-1

def rough(r):
    # Only used to locate a narrow starting bracket.
    lo=5.033610469357736;hi=max(12.,2*math.sqrt(r))
    for _ in range(65):
        s=(lo+hi)/2
        u=math.log(s)
        q=1+u-1/s; h=(s+1/s)/2-1-u
        if s<10.832098065252517:
            w=h*h/(q+math.sqrt(q*q-2*h*h))
            rho=s*(1+h+2*w)
        else:
            f=(s-1)/math.sqrt(s);m=(s-1/s)/2-u
            a=0;b=u
            for _ in range(60):
                z=(a+b)/2
                if f*math.exp(z/2)<m+z:a=z
                else:b=z
            rho=s*(1+m+z+math.exp(z))-1
        if rho<r:lo=s
        else:hi=s
    return (lo+hi)/2

def evaluate(rt):
    r=I(rt)
    assert r.l>S and r.u<=10**6*S
    if r.u<R1.l:alone=2*r*ln(r)
    else:
        assert r.l>R1.u
        def d1(x):
            m=x/2-ln(x)
            return m*(m+x-2)-(r-1)
        x=root(5,2000,d1)
        assert x.l>R1.u
        alone=(r-1)*x-x*sq(x/2-ln(x))
    if r.u<R0.l:
        return dict(r=rt,branch=1,X=(2+2*ln(r)).out(),value=alone.out(),
                alone=alone.out(),K=(r*sq(ln(r))).out(),fraction_B=['0','0'])
    assert r.l>R0.u
    u=Q(str(rough(float(Q(rt)))))
    dx=Q(1,10**9)
    if r.u<R2.l:
        def terms(s):
            h=k(s)-1+1/s
            w=(r/s-1-h)/2
            c=w+h
            return sq(c)+sq(w)-(s-1/s)*w,c,w
        s=root(u-dx,u+dx,lambda x:terms(x)[0])
        _,c,w=terms(s)
        assert s.l>R0.u and s.u<S2.l and 0<w.l and w.u<(1-1/s).l
        T=s
        X=s+1/s+2*w
        B=s*sq(w);b=I(0)
        branch=2
    else:
        assert r.l>R2.u
        def terms(s):
            f=p(s)
            y=(r+1)/s-1
            c=2*y/(1+sqrt(1+4*y/sq(f)))
            z=c-k(s)
            return 2*ln(c/f)-z,c,z
        s=root(u-dx,u+dx,lambda x:terms(x)[0])
        _,c,z=terms(s)
        assert s.l>S2.u and z.l>0
        w=1-1/s+z;X=s+1/s+2*w
        T=s*sq(c/p(s))
        B=2*T-X;b=sqrt(T)*z
        branch=3
    A=s*(1+sq(1+c))-X
    joint=(r-1)*X-A-B
    a=sqrt(s*(1+c))*ln(s)
    assert c.l>0 and (joint-alone).l>0
    return dict(r=rt,branch=branch,X=X.out(),s=s.out(),T=T.out(),
           value=joint.out(),alone=alone.out(),advantage=(joint-alone).out(),
           K=sq(a+b).out(),fraction_B=(b/(a+b)).out() if branch==3 else ['0','0'])

def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    s=S2
    dk=sq(1-1/s)/2
    dp=p(s)*(s+1)/(2*s*(s-1))
    dz=(dk-dp)/(p(s)/2-1)
    dr=2+p(s)+s*(dk+2*dz)
    magnitude=2*s*sq(dz/dr)*(dz/dr)
    jump0=1-2/(R0-1/R0)
    jump0=2*jump0*sq(jump0/R0)
    params=sys.argv[1:] or ['7/3','4','5.04','5.1','5.25','5.5','6','6.5','7',
            '8','10','20','50','53','53.03','54','60','100','250','1000','10000','1000000']
    return dict(status='pass',r0=R0.out(),s2=s.out(),X2=(s+2-1/s).out(),r2=R2.out(),
        jump0=jump0.out(),abs_jump2=magnitude.out(),values=[evaluate(q) for q in params])
if __name__=='__main__':print(json.dumps(main(),indent=2))
