"""Stress tests. Compare with actual products, not with Taylor polynomials.
All squared singular tails j<n. No optimizer is assumed. Requires NumPy.
"""
from collections import Counter
import json
import numpy as np
SEED=301226
TOL=1e-9
rng=np.random.default_rng(SEED)
counts=Counter()
errors={}
def check(label,err):
    v=float(np.max(err))
    assert np.isfinite(v) and v<=TOL,(label,v,counts)
    errors[label]=max(0.,errors.get(label,0),v)
def trace(A):return np.trace(A).real
def val(A):return np.linalg.eigvalsh(A)[::-1]
def expm(A,c):
    v,U=np.linalg.eigh(A)
    return (U*np.exp(c*v))@U.conj().T
def prod(A,J):
    X=np.eye(len(A[0]))
    for i in J:X=X@A[i]
    return X
def data(n,k,kind,h,cplx):
    def rnd(r):
        A=rng.standard_normal((n,r))
        if cplx:A=A+1j*rng.standard_normal((n,r))
        return A
    X=[]
    for j in range(k):
        if kind in ('pure','two','sharp','flat'):
            R=np.eye(n)
            if kind=='pure':R=R[:,:1]
            if kind=='two':R=R[:,j%2:j%2+1]
            if kind=='sharp':
                R=R[:,:1] if j==0 else (np.eye(n)[:,1:2]+(1-np.exp(-h/2))*R[:,:1])
                if j>1:R=0*R
                if j==1:R=R/np.linalg.norm(R)
        else:
            R=rnd(1 if kind=='line' else n)
            if kind=='sparse' and j%3:R=0*R
        X.append(R@R.conj().T)
    X=np.array(X)/trace(sum(X))
    U=np.eye(n)
    if kind in ('line','mixed','sparse'):
        R=rnd(n)
        K=R-R.conj().T
        U=expm(-1j*K,1j*rng.choice([.005,.044,.157])/np.linalg.norm(K))
    A=[expm(Y,-h) for Y in X]
    raw=np.trace(prod(A,range(k))@U)
    U=U*(raw.conjugate()/abs(raw))
    A[-1]=A[-1]@U
    return X,A,U,abs(raw)
def test(n,k,kind,h,cplx):
    X,A,U,V=data(n,k,kind,h,cplx)
    z=np.linalg.norm(U-np.eye(n))
    S=sum(X); p=trace(S@S)
    a=np.array([trace(Y) for Y in X])
    delta=n-V
    assert 0<delta<=1/32 and z<.29
    counts["complex" if cplx else "real"]+=1
    def arc(j,d):return tuple((i+j)%k for i in range(d))
    r={():0.}
    obs={}
    spectra=[]
    E=2*z+2*h*h
    for j in range(k):
        for d in range(1,k+1):
            W=arc(j,d)
            P=prod(A,W)
            sv=np.linalg.svd(P,compute_uv=False)
            ell=-np.log(sv[-1])/h
            M=sum(X[i] for i in W)
            t=trace(M)
            v=val(M)
            if d==k:
                b=-np.log(sv[::-1])/h
                spectra.append(b)
                check("log_spectrum_l1",sum(abs(b-val(S)))-E)
                continue
            check("loss",ell-v[0]-(2*z+h)*t)
            r[W]=max(0,t-max(v[0],ell))
            obs[W]=np.cumsum(sv[::-1]**2)[::-1]
    v=np.diff(np.r_[0,np.minimum(1,np.cumsum(val(S))+E)])
    for b in spectra:check("prefix",np.cumsum(b)-np.cumsum(v))
    log=h*v
    log[0]+=5*h*h*E
    for d in range(1,k):
        allW=[arc(j,d) for j in range(k)]
        def score(Q):return min(r[Q[:i]]+r[Q[i:]] for i in range(d+1))
        anchor=max(allW,key=score)
        R=score(anchor); q=R/2
        x=np.zeros(k)
        x[list(anchor)]=np.diff([min(R,r[anchor[:i]]) for i in range(d+1)])/2
        B1=a-np.array([trace(M@S) for M in X])-2*(1-q)*x
        B2=(.5+q)*a-x
        check("cost_sum",abs(sum(B1+B2)-(1.5-p-2*q*(1-q))))
        counts["problems"]+=1
        if d*2>=k:
            D0=sum(np.exp(-(k/d)*log))
            check("long_gap",V-D0-(k/d-1)*h-250*h**4)
            counts["long_problems"]+=1
        for W in allW:
            ii=list(W)
            t=sum(a[ii]); y=sum(x[ii]); M=sum(X[ii])
            pw=trace(M@M)
            check("allocation",2*y-r[W])
            check("cut",t-R-np.sqrt(2*pw)-(2*z+h)*t)
            G=(t-y)**2+y*y-pw
            check("A",G-sum(B1[ii]))
            check("B",G-sum(B2[ii])-(2*z+h)*t*t)
            if d*2>=k:
                check("long_tail",np.cumsum(np.exp(-2*log))[::-1]-obs[W])
                counts["long_tails"]+=n
        values=[]
        for beta in [B1,B2]:
            C=beta+(6*z+10*h)*a
            L=np.column_stack([h*x,h*(a-x)+h*h*C,np.zeros((k,n-2))])
            check("contraction",-L)
            for W in allW:
                diag=np.exp(-2*L[list(W)].sum(axis=0))
                check("squared_tails",np.cumsum(np.sort(diag))[::-1]-obs[W])
                counts["two_axis_tails"]+=n
            values.append(sum(np.exp(-L.sum(axis=0))))
        gap=V-max(values)
        check("gap",gap-delta**2/4-15*delta**3)
        check("gap_refined",gap-h*h*(.25-.5*abs(p+2*q*(1-q)-.5))-13*h**3)

for n in (2,3,5,9):
    for k in (2,3,4,5,7,10,14):
        for cplx in (False,True):
            for kind in ('pure','flat','sharp','two','line','sparse','mixed'):
                for h in (.0002,.018):
                    test(n,k,kind,h,cplx)
print(json.dumps(dict(status='pass',seed=SEED,tolerance=TOL,counts=counts,
                      max_absolute_or_excess=errors),indent=2))
