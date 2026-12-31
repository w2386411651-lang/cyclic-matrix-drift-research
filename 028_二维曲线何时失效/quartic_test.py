"""Complete rotations, derivatives, prefix envelope and fourth-order examples.
U11 is checked at the level of polynomial coefficients, including complex entries.
"""
import numpy as np
import json
from collections import Counter
from decimal import Decimal as D, localcontext
seed=901222
rng=np.random.default_rng(seed)
cnt=Counter()
errors={}
def check(key,x):
    z=float(np.max(x))
    assert np.isfinite(z) and z<1.e-8,(key,z)
    errors[key]=max(errors.get(key,0.),z)
def adj(A):
    return A.conj().T
def expm(A,t):
    val,U=np.linalg.eigh(A)
    return (U*np.exp(t*val))@adj(U)
def tr(A):return np.trace(A).real
def eig(A):return np.linalg.eigvalsh(A)[::-1]
def mul(A,B):return [sum(A[j]@B[i-j] for j in range(i+1)) for i in range(4)]
def poly(X,K):
    I=np.eye(len(K))
    Z=0*I
    Q=[I,Z,Z,Z]
    for x in X:Q=mul(Q,[I,-x,x@x/2,-x@x@x/6])
    return mul(Q,[I,Z,K,Z])
def hull(b):
    H=np.r_[0,np.cumsum(b,axis=1).max(axis=0)]
    points=[]
    for i in range(len(H)):
        while len(points)>=2:
            l,j=points[-2:]
            if (H[j]-H[l])*(i-j)>(H[i]-H[j])*(j-l):break
            points.pop()
        points.append(i)
    return np.diff(np.interp(np.arange(len(H)),points,H[points]))
def trial(n,k,case,real):
    def draw(r):
        a=rng.normal(size=(r,n))
        return a if real else a+1j*rng.normal(size=(r,n))
    q=np.linalg.qr(draw(n*k))[0]
    Fs=np.array([adj(w)@w for w in np.split(q,k)])
    L=[np.ones(n),np.linspace(1,1-1e-10,n),np.geomspace(1,1.e-5,n),
       np.sort(rng.random(n))[::-1],np.r_[.5+.5/np.sqrt(2),.5-.5/np.sqrt(2),np.zeros(n-2)]][case]
    L=L/sum(L)
    X=Fs*(np.sqrt(L[:,None]*L[None,:]))
    cnt["real" if real else "complex"]+=1
    Y=draw(n)
    K0=(Y-adj(Y))*.04/n
    I=np.eye(n); Z=np.zeros_like(K0)
    Q=poly(X,K0)
    K=(Q[2]-adj(Q[2]))/2
    B=mul(Q,[adj(M) for M in Q])
    h=.013
    factors=[expm(x,-h) for x in X]
    factors[-1]=factors[-1]@expm(-1j*K0,1j*h*h)
    vlist=[]
    slopes=[]
    for r in range(k):
        C=X[:r].sum(axis=0)
        # Direct Taylor multiplication in a different cyclic order.
        q1=poly(X[r:],K0)
        q2=poly(X[:r],Z)
        rot=mul(q1,q2)
        diff=mul(rot,[adj(M) for M in rot])
        for p in (0,1,2):check("lower_terms",abs(diff[p]-B[p]))
        formula=2*(C.conj()*K).real+(L[:,None]-L[None,:])*abs(C)**2
        lhs=np.cumsum(np.diag((B[3]-diff[3])/2).real)[:-1]
        rhs=np.array([formula[:j,j:].sum() for j in range(1,n)])
        check("third_coefficient_U11",abs(lhs-rhs))
        cnt['cut_rotation_pairs']+=len(rhs)
        slopes.append(rhs)
        A=np.linalg.multi_dot(factors[r:]+factors[:r])
        vlist.append(eig((I-A@adj(A))/(2*h)))
    b=np.array(vlist)
    v=hull(b)
    check("prefix_dominance",np.cumsum(b-v,axis=1))
    check("monotone",np.diff(v))
    check("mass",abs(sum(v)-max(b.sum(axis=1))))
    grid=np.unique(np.r_[np.linspace(0,1,13),b.ravel(),v])
    for t in grid:
        check("hinge_identity",abs(np.maximum(v-t,0).sum()-np.maximum(b-t,0).sum(axis=1).max()))
        cnt['hinges']+=1
    gaps=L[:-1]-L[1:]
    scalar=0.
    for m in range(1,n):
        scalar+=gaps[m-1]*sum(max(x*L[m:]*(x-L[m:])) for x in L[:m])
    check("scalar_U13",scalar-1/16)
    check("entrywise_bound",np.dot(gaps,np.max(slopes,axis=0))-np.linalg.norm(K)**2/2-scalar/2)
    if case==4:check("scalar_attained",abs(scalar-1/16))
for n in [2,3,5,9,16]:
    for k in [2,3,5,9]:
        for case in range(5):
            for real in [True,False]:trial(n,k,case,real)
rows=[]
with localcontext() as ctx:
    ctx.prec=134
    for j in range(2,24):
        xi=D(10)**(-j)
        u=xi/4;c=1-u;f=3*u*u/c;x=(c*c-f*f).sqrt()
        t=2*c*x
        a=1-2*u
        H=x*x*(1+a*a)+(u-f)**2+(u+f)**2*a*a
        H2=x*x*(1+a*a)+(u+f)**2+(u-f)**2*a*a
        det=a*(x*x-(u-f)*(u+f))
        sm=(H2+2*det).sqrt()
        l=(sm-(H2-2*det).sqrt())/2
        assert abs(H2-H-48*u**4)<D('1e-125')
        assert abs(sm**2-t*t-64*u**4)<D('1e-125')
        gap=(t-l-(H-l*l).sqrt())/(xi**4)
        assert t>=2-xi and gap>=(24-32/t)/256-D('1e-35')
        assert abs(gap-1/D(32))<=xi
        if j in (2,4,8,16,23):rows.append([str(xi),str(gap.quantize(D('1e-26')))])
        cnt['quartic_reals']+=1
print(json.dumps(dict(status='pass',counts=cnt,seed=seed,tolerance=1e-8,
                      max_absolute_or_excess=errors,quartic=rows),indent=2))
