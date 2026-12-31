"""Integer/rational certificate for a finite 3D table. No numerical eigensolver."""
from fractions import Fraction as F
from math import isqrt
import json
n=3
h=F(1,10**6)
eta=h/100
rho=eta/h
d=1//eta
assert eta*d==1
tau=F(41101009,10**9)
s=h/3
c=-3*tau
assert -F(1,2)<c<0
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
    for j in range(100):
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
    l,r=bisect(p,F(1,10),F(3,10))
    z=(B-(l+r)/2)/2
    return [bisect(p,z,F(1)),bisect(p,F(3,10),z),(l,r)]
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
g0=beta*(B-vl[2])-3*(B+eta-vl[2]-P2)
assert vl[1]-vu[2]>=rho*(3-beta) and beta>0
C=B+eta-P2
p3=vu[2]+eta
p1=B-C-p3
assert C<P1[0] and p1-C>=rho*(3-beta) and p1-p3>=rho*(2-beta)
assert p1>C>p3>0
g1=(beta-3)*(p1+eta)+2*P1[0]+P2-p3
energy=(p1**2+C**2+p3**2-sum(t*t for t in vu))/2
low=min(rho,rho*g0,rho*g1+energy)-(Nhi-T)/h**2
assert low>0
# Upper certificate using a common diagonal assignment (rounded OUTwards).
w1=max(vu[0],P1[1])
w3=vl[2]
w2=B-w1-w3
assert w1>w2>w3>0
y2=min(w2/3,w1+w2-P2)
y3=w3/3
assert y2>0 and B-y2-y3>=P2
Elow=sum(psi_lo(t) for t in [w1,w2,w3])
Dl=Elow-eta*h*(sum(t/(1-2*h*t) for t in [w1,w2,w3])-3*(y2+y3))
assert 0<Dl<T<=Nhi
high=3*(Nhi-Dl)/(Dl*h*h)
assert F('.0050226107')<low<=high<F('.0050226346')
print(json.dumps(dict(status="pass",k=d+1,d=d,h=str(h),tau=str(tau),lo_display=show(low),hi_display=show(high),
    lower_floor_1e12=low*10**12//1,upper_ceiling_1e12=-((-high*10**12)//1),
    no_switch=show(rho*g0),switch=show(rho*g1+energy),polar_upper=show((Nhi-T)/h**2),
    v_brackets=[[str(t) for t in pair] for pair in v],P1=[str(t) for t in P1],
    v_trace=str(B),P2=str(P2),T=str(T)),indent=2))
