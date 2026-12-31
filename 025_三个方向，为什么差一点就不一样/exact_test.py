"""Integer/rational certificate for a finite 3D table. No numerical eigensolver."""
from fractions import Fraction as F
from math import isqrt
import json
n=3
h=F(1,10**6)
eta=h/10
rho=eta/h
d=1//eta
assert eta*d==1

s=h/3

def mm(A,B):
    return [[sum(a*b for a,b in zip(row,col)) for col in zip(*B)] for row in A]
def tr(A):return sum(A[i][i] for i in range(n))
def det(A):
    a,b,c=A[0]
    d,e,f=A[1]
    g,h,i=A[2]
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
def eye():return [[F(i==j) for j in range(n)] for i in range(n)]
def sub(A,t):return [[v-t*(i==j) for j,v in enumerate(row)] for i,row in enumerate(A)]
def factor(i):
    M=eye()
    for j in range(n):M[i][j]-=s*(1 if i==j else c)
    return M
def mult(ix):
    Q=eye()
    for i in ix:Q=mm(Q,factor(i))
    return Q
def loss(ix):
    R=mm(mult(ix),mult(ix[::-1]))
    return [[-u/(2*h) for u in row] for row in sub(R,1)]
def bisect(poly,a,b):
    sa=poly(a)
    assert sa*poly(b)<0
    for j in range(190):
        z=(a+b)/2
        val=poly(z)
        if val==0:return z,z
        if val*sa<0:b=z
        else:a=z
    assert poly(a)*poly(b)<0
    return a,b
def bounds(M):
    p=lambda t:det(sub(M,t))
    B=tr(M)
    # Isolate the small root, then use the trace for a separator of the two larger ones.
    l,r=bisect(p,F(1,10),F(1,3)-h/18)
    z=(B-(l+r)/2)/2
    return [bisect(p,z,F(1)),bisect(p,F(1,3)-h/18,z),(l,r)]
def sqrtbr(x):
    assert x>0
    scale=10**35
    k=isqrt(x.numerator*scale*scale//x.denominator)
    return F(k,scale),F(k+1,scale)
def psi_lo(x):return sqrtbr(1-2*h*x)[0]
def psi_hi(x):return sqrtbr(1-2*h*x)[1]
def show(q,places=15):
    # Downward integer truncation, for presentation only.
    i=q*10**places//1
    return str(i//10**places)+"."+str(i%10**places).zfill(places)
def check(ratio):
    global c
    tau=h*ratio
    c=-3*tau
    assert -F(1,2)<c<0
    Q=mult([0,1,2])
    T=tr(Q)
    assert T==3-3*s+3*s*s*c*c-s**3*c**3 and T>=3-h
    M=loss([0,1,2])
    B=tr(M)
    v=bounds(M)
    vl=[p[0] for p in v]
    vu=[p[1] for p in v]
    Nhi=sum(psi_hi(t) for t in vl)
    Nlo=sum(psi_lo(t) for t in vu)
    assert T<=Nhi and 0<B<=1
    P=loss([0,1])
    P2=tr(P)
    assert det(P)==0
    P1=bisect(lambda x:det(sub(P,x)),P2/2,F(1))
    assert P2-P1[1]>0
    # Lower certificate for (N-D)/h^2. E0 <= eta or already done.
    beta=1-2*h*(B+eta)
    C=B+eta-P2
    V=sum(t*t for t in vu)
    def loss2(x):return (sum(t*t for t in x)-V)/2
    z=(B-2*rho*(3-beta))/3
    p=[(B-z)/2,(B-z)/2,z]
    assert p[0]>=p[2]>0
    g0=rho*(3*P2-(3-beta)*(B+eta-z))+loss2(p)
    z=(B-C-rho*(2-beta))/2
    p=[B-C-z,C,z]
    assert p[0]>C>p[2]>0
    g1=rho*(3*P2-(3-beta)*(B+eta)+(2-beta)*z)+loss2(p)
    glocal=(P1[0]+P2-B)/h
    low=min(rho,g0,g1,glocal)-(Nhi-T)/h**2
    # Assignment A. Place each full loss on a different special step.
    a=max(P1[1],vu[0])
    b=max(F(0),P2-a,B-2*a)
    assert 0<b<=a and 2*a>=B-vl[2] and a+b>=P2
    D0=2*psi_lo(a)+psi_lo(b)
    # Assignment B. Distribute across the first two special steps, then switch.
    w1=F(1,3)+rho/2
    w2=B-P2
    w3=P2-w1
    assert w1>=w2>=w3>0 and w1>=vu[0] and w3<=vl[2]
    y1=min(w1-P1[1],w1+w2-P2,w1/2)
    assert y1>=0 and B-y1-w3/2>=P2 and w1>=P1[1]
    assert w1-y1>=P1[1] and w1+w2-y1>=P2
    w=[w1,w2,w3]
    D1=sum(psi_lo(t) for t in w)-eta*h*(sum(t/(1-2*h*t) for t in w)-2*y1-w2-w3)
    Dl=max(D0,D1)
    assert 0<Dl<=T<=Nhi
    high=3*(Nhi-Dl)/(Dl*h*h)
    target=min(ratio,F(37,1200))
    assert 0<low<=high and target-F(1,1000000)<low and high<target+F(1,1000000)
    return dict(ratio=str(ratio),tau=str(tau),target=str(target),
        floor_1e10=low*10**10//1,ceil_1e10=-((-high*10**10)//1),
        lower_at_no_switch=show(g0),lower_at_switch=show(g1),
        lower_concentrated=show(glocal),higher_D="local" if D0>D1 else "switch",
        brackets=[[str(x) for x in p] for p in v],pair=[str(t) for t in P1])
    
rows=[check(r) for r in (F(1,100),F(1,40),F(37,1200),F(1,25),F(1,10))]
print(json.dumps(dict(status='pass',h=str(h),k=d+1,rho=str(rho),rows=rows),indent=2))
