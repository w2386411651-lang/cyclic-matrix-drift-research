"""Direct tests of spectral allocation and squared singular tails.
Uses actual products for real/complex positive contractions with an end unitary.
Python 3.12 + NumPy. All arrays are generated locally.
"""
import numpy as np
from collections import Counter
import json
cnt=Counter(); errs={}
seed=301227
rng=np.random.default_rng(seed)
def ck(name,x):
    v=float(np.max(x))
    assert np.isfinite(v) and v<1e-8,(name,v)
    errs[name]=max(errs.get(name,0.),v)
def eig(A):return np.linalg.eigvalsh(A)[::-1]
def exp(A,t):
    v,U=np.linalg.eigh(A)
    return (U*np.exp(t*v))@U.conj().T
def product(A,W):
    M=np.eye(len(A[0]))
    for i in W:M=M@A[i]
    return M
def parts(k,n,cmplx,mode):
    def normal(a,b):
        x=rng.normal(size=(a,b))
        return x+1j*rng.normal(size=(a,b)) if cmplx else x
    if mode==0:L=np.ones(n)
    elif mode==1:L=np.array([1.,.6]+[0.]*(n-2))
    elif mode==2:L=np.linspace(1,1-1e-10,n)
    elif mode==3:L=np.geomspace(1,1e-6,n)
    elif mode==4:L=np.array([1.]*(n-1)+[.83])
    else:L=np.sort(rng.random(n))[::-1]
    L=L/sum(L)
    # Frame coefficients F_i add to I, and may include a zero position.
    r=max(1,(n+k-2)//(k-1))
    m=(k-1)*r if mode%2 else k*r
    Q=np.linalg.qr(normal(m,n))[0]
    F=np.array([Q[j*r:j*r+r].conj().T@Q[j*r:j*r+r] for j in range(k)])
    X=F*(np.sqrt(L)[:,None]*np.sqrt(L)[None,:])
    h=[.018,.009,.0008][mode%3]
    A=[exp(Y,-h) for Y in X]
    U=np.eye(n)
    if mode in (1,2,5):
        R=normal(n,n)
        K=R-R.conj().T
        U=exp(-1j*K,1j*h/np.linalg.norm(K))
    trace=np.trace(product(A,range(k))@U)
    U=U*(trace.conjugate()/abs(trace))
    z=np.linalg.norm(U-np.eye(n))
    A[-1]=A[-1]@U
    return F,X,L,h,A,z,abs(trace)
def run(k,n,cmplx,mode):
    F,X,L,h,A,z,T=parts(k,n,cmplx,mode)
    cnt["complex" if cmplx else "real"]+=1
    delta=L-np.r_[L[1:],0]
    layer=np.cumsum(F.diagonal(axis1=1,axis2=2).real,axis=1)*delta
    a=layer.sum(axis=1)
    ck("trace",abs(a-X.trace(axis1=1,axis2=2).real))
    ck("layer",abs(layer.sum(axis=0)-delta*np.arange(1,n+1)))
    capacity=L.copy()
    Y=np.zeros((k,n))
    for i in reversed(range(n)):
        todo=layer[:,i].copy()
        for j in range(i,n):
            mass=sum(todo)
            if mass<=0:break
            amount=min(capacity[j],mass)
            Y[:,j]+=todo*(amount/mass)
            todo*=max(0.,1-amount/mass)
            capacity[j]-=amount
    beta=max(np.arange(n)*L)
    ck("greedy",abs(1-Y.sum()-beta))
    ck("capacity",Y.sum(axis=0)-L)
    E=2*z+2*h*h
    v=np.diff(np.r_[0,np.minimum(1,np.cumsum(L)+E)])
    Y=Y*np.minimum(1,v/np.maximum(Y.sum(axis=0),1.e-100))
    kappa=5*h*h*E
    rem=v-np.exp(-2*h)*Y.sum(axis=0)
    for d in range((k+1)//2,k):
        eta=(k-d)/d
        logs=h*(np.exp(-2*h)*Y+rem/d)
        logs[:,0]+=kappa/d
        ck("contraction",-logs)
        D=sum(np.exp(-logs.sum(axis=0)))
        ck("cost",sum(np.exp(-h*L))-eta*h*(beta+E+2*h)-(1+eta)*kappa-D)
        cnt["budgets"]+=1
        for j in range(k):
            W=[i%k for i in range(j,j+d)]
            G=[i%k for i in range(j+d,j+k)]
            P=product(A,W)
            B=np.linalg.svd(P,compute_uv=False)[::-1]
            b=-np.log(B)/h
            mu=eig(sum(X[W]))
            ck("actual_log",sum(abs(b-mu))-E)
            ck("ky_fan",np.cumsum(mu+layer[G].sum(axis=0)-L))
            ck("retained",np.cumsum(Y[G].sum(axis=0)+b-v))
            diag=np.exp(-2*logs[W].sum(axis=0))
            ck("ordered_square",np.cumsum(diag-B**2))
            ck("tail",np.cumsum(np.sort(diag)-B**2))
            cnt["tails"]+=n
            # Two separated masses in the second construction.
            if n>=3:
                g=k-d
                start=min(range(k),key=lambda j:sum(a[(i+j)%k] for i in range(g)))
                v0=L[-1]; w=np.full(n,v0); w[0]=1-(n-1)*v0
                Z=np.zeros((k,n))
                left=0.
                for r in range(d):
                    i=(start+g+r)%k
                    right=left+a[i]
                    for shift,coord in ((0,-1),(2*v0,-2)):
                        Z[i,coord]=max(0,min(right,shift+v0)-max(left,shift))
                    left=right
                ck("two_mass",2*v0-g/k-Z.sum())
                kept=w-Z[G].sum(axis=0)
                ck("two_prefix",np.cumsum(mu-np.sort(kept)[::-1]))
                cnt["two_windows"]+=1
            else:
                q=.43*L[-1]
                coef=q/L[-1]
                kept=1-q-sum(coef*layer[G,0]+(1-coef)*a[G])
                ck("binary_axis",mu[0]-kept)
                cnt["binary_windows"]+=1
for n in [2,3,4,8,13]:
    for k in [3,4,7,11,17]:
        for z in [False,True]:
            for mode in range(6):run(k,n,z,mode)
print(json.dumps(dict(status="pass",counts=cnt,seed=seed,tolerance=1e-8,
                      max_absolute_or_excess=errs),indent=2))
