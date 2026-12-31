"""Exact, standalone certificate for the 512-step three-dimensional example.
All decimals consumed by this script are rationals. No external dependency.
"""
from fractions import Fraction as F
from itertools import permutations
import json
def mm(A,B):return tuple(tuple(sum(a*b for a,b in zip(row,col)) for col in zip(*B)) for row in A)
def matrix(f):return tuple(tuple(f(i,j) for j in range(3)) for i in range(3))
I=matrix(lambda i,j:F(int(i==j)))
def determinant(M):
    return sum((-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))*
               M[0][p[0]]*M[1][p[1]]*M[2][p[2]] for p in permutations(range(3)))
def minus(A,B,c=1):return matrix(lambda i,j:A[i][j]-c*B[i][j])
def trace(A):return sum(A[i][i] for i in range(3))
def floor_sqrt(a,scale):
    from math import isqrt
    return F(isqrt(a.numerator*scale*scale//a.denominator),scale)
G=matrix(lambda i,j:F(1) if i==j else F(-1,8))
steps=[matrix(lambda i,j:I[i][j]-(G[m][j]/6 if i==m else 0)) for m in range(3)]
assert determinant(G)>0 and 1-G[0][1]**2>0
A,B,C=steps
for U in steps:assert mm(G,U)==mm(tuple(zip(*U)),G)
Q=mm(mm(A,B),C)
H=minus(I,mm(Q,mm(mm(C,B),A)))
T=trace(Q)
def f(x):return determinant(minus(H,I,x))
def isolate(left,right):
    lo,hi=F(left),F(right)
    assert f(lo)*f(hi)<0
    for _ in range(48):
        mid=(lo+hi)/2
        if f(mid)*f(lo)<0:hi=mid
        else:lo=mid
    assert f(lo)*f(hi)<0
    return lo,hi
ranges=[isolate(*pair) for pair in [('.33668','.33669'),('.33659','.33660'),('.23894','.23896')]]
assert ranges[0][0]>ranges[1][1]>ranges[2][1]
Nmax=sum(floor_sqrt(1-x,10**15)+F(1,10**15) for x,_ in ranges)
assert T>F('2.5') and Nmax<F('2.502') and Nmax-T<F('.000011')
p=1-F(5,6)**2
L=2*p-p*p/64
for i in range(3):
    U,V=steps[i],steps[(i+1)%3]
    H2=minus(I,mm(mm(U,V),mm(V,U)))
    assert determinant(H2)==0 and trace(H2)==L
v1,v2,v3=ranges
S2=v1[1]+v2[1]; S3=S2+v3[1]
assert S2<F('.67329') and S3<F('.91224') and L>F('.60965')
limit=F('.00035')
assert F('.053')**2>8*limit
assert v3[0]-F('.053')>F('.185') and v1[1]+F('.053')<F('.39')
assert (1-v3[0])*F('1.14')**2<1
assert (1-F('.185'))**3*F('1.35')**2<1
assert v2[0]-v3[1]>F('.097')
switch=F('.33659')+F('.60965')-F('.91224')-2*limit
assert switch==F('.03330') and F('1.35')*switch**2/4>limit
t=F('.39')
assert (1-t)*(1+t/2+t*t/3+t**3/4)>F('.76')
assert F('.097')/4>F('.57')*F('2.24')/512
fixed=F('.57')*(3*F('.60965')-F('2.24')*F('.67329'))/512
assert fixed>limit
assert (limit-F('.000011'))/F('2.502')>F('.000135')
# Old reference. mu is the positive root of x²+b*x−s²=0.
s=F(3,4); b=(1-s*s)/4
u=F('.698'); log=F('.216')
assert u*u+b*u>s*s and 1+log+log**2/2+log**3/6+log**4/24>u/(s*s)
lost=u*log/511
assert 4*s*s+b*b>(F('1.5')+lost)**2 and lost/F('2.5')<F('.00012')
assert F('.000135')/F('.00012')==F(9,8)
print(json.dumps(dict(status='pass',arithmetic='rational',size=512,nonidentity=3,
                      spectrum_bounds=[[str(a),str(b)] for a,b in ranges],
                      N_upper=str(Nmax),T=str(T),L=str(L),switch_cost=str(F('1.35')*switch**2/4),
                      fixed_cost=str(fixed),new_lower='0.000135',old_upper='0.000120',
                      factor='9/8'),indent=2))
