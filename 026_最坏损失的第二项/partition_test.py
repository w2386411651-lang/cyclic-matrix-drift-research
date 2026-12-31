"""Test the interval partition and the lifted budgets on small real and complex rings."""
import json, numpy as np
rng=np.random.default_rng(6123109)
def draw(n,rank,cplx):
    a=rng.normal(size=(n,rank))
    if cplx:a=a+1j*rng.normal(size=(n,rank))
    return a@a.conj().T
def eig(M):
    return np.linalg.eigvalsh((M+M.conj().T)/2)[::-1]
def concave(v):
    st=[]
    for val in np.diff(v):
        st.append((val,1))
        while len(st)>1 and st[-1][0]/st[-1][1]>st[-2][0]/st[-2][1]:
            x,k=st.pop()
            y,m=st.pop()
            st.append((x+y,k+m))
    return np.array([a/k for a,k in st for _ in range(k)])
def splitcost(DS,j):
    if not j:
        yield 0.
        return
    for i in range(max(0,j-g),j):
        for rest in splitcost(DS,i):yield rest+DS[i,j]
errors=dict(partition=0.,capacity=0.,difference=0.,tail=0.)
counts=dict(rings=0,partitions=0,windows=0,tails=0,intervals=0)
for n in (3,4,5,8):
 for k,g in ((7,1),(9,2),(12,3),(14,4)):
  for trial in range(12):
    cplx=trial%2==1
    h=(.02,.0005,.00003)[trial%3]
    I=np.eye(n,dtype=complex)
    X=[draw(n,1 if trial%4<2 else n,cplx) for i in range(k)]
    # Add a small full-rank component; ensure the total is invertible.
    X=np.array([A+.01*I for A in X])
    X/=np.trace(sum(X)).real
    A=[]
    for Xi in X:
        lam,U=np.linalg.eigh(Xi)
        A.append((U*np.exp(-h*lam))@U.conj().T)
    H=draw(n,n,cplx)
    K=1j*H if cplx else rng.normal(size=(n,n))
    K=K-K.conj().T
    e,U=np.linalg.eigh(1j*K)
    A[-1]=A[-1]@((U*np.exp(-1j*h*e/max(abs(e))))@U.conj().T)
    masses=np.trace(X,axis1=1,axis2=2).real
    ps=[]; spectra=[]; data=[]
    for p in range(k):
        R=I
        Z=np.zeros_like(X,dtype=complex)
        order=(np.arange(k)+p)%k
        for t,i in enumerate(order):
            Z[i]=R@(I-A[i]@A[i].conj().T)@R.conj().T/(2*h)
            R=R@A[i]
            if t+1==k-g:
                P=R
        B=(I-R@R.conj().T)/(2*h)
        b=eig(B)
        errors['difference']=max(errors['difference'],float(np.linalg.norm(sum(Z)-B)))
        ps.append((Z,B,b))
        spectra.append(b.cumsum())
        data.append((P,order[:k-g]))
    v=concave(np.r_[0,np.max(spectra,axis=0)])
    end=min(range(k),key=lambda i:sum(masses[(np.arange(g)+i)%k]))
    line=(end+g+np.arange(k-g))%k
    DP=[0.]
    DS={}
    for j in range(1,k-g+1):
        for i in range(max(0,j-g),j):
            dvals=[]
            for Z,B,b in ps:
                F=Z[line[i:j]].sum(axis=0)
                dvals.append(np.trace(F).real-b[-1]+eig(B-F)[-1])
            DS[i,j]=max(0.,min(dvals))
            counts['intervals']+=1
        DP.append(min(DP[i]+DS[i,j] for i in range(max(0,j-g),j)))
    costs=list(splitcost(DS,k-g))
    errors['partition']=max(errors['partition'],abs(float(min(costs)-DP[-1])))
    counts['partitions']+=len(costs)
    u=np.diff(DP)
    assert u.min()>-1.e-10
    for (i,j),cap in DS.items():
        errors['capacity']=max(errors['capacity'],float(sum(u[i:j])-cap))
    limits=np.min([np.trace(Z,axis1=1,axis2=2).real for Z,_,_ in ps],axis=0)
    Y=np.zeros((k,n))
    L=-np.log1p(-2*h*v)/2
    Y[line,-2]=np.maximum(0.,np.minimum(u,limits[line]))
    Y[line,-2]*=min(1.,v[-2]/max(1e-14,Y[:,-2].sum()))
    Y[line,-1]=np.maximum(0.,limits[line]-Y[line,-2])
    Y[line,-1]*=min(1.,v[-1]/max(1e-14,Y[:,-1].sum()))
    logloss=h*Y+(L-h*Y.sum(axis=0))/(k-g)
    assert logloss.min()>=-1.e-12
    for P,W in data:
        real=np.linalg.svd(P,compute_uv=False)[::-1]**2
        diag=np.sort(np.exp(-2*logloss[W].sum(axis=0)))
        errors['tail']=max(errors['tail'],float(np.cumsum(diag-real).max()))
        counts['windows']+=1
        counts['tails']+=n
    counts['rings']+=1
assert max(errors.values())<1.e-8
print(json.dumps(dict(status='pass',counts=counts,max_absolute_or_excess=errors),indent=2))
