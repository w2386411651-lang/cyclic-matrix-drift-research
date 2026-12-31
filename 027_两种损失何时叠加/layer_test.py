"""Numerical check of the local-retention construction on random contractions."""
import json, numpy as np
rng=np.random.default_rng(129115)
def mat(n):
    return rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
def eigh(M):
    e,U=np.linalg.eigh((M+M.conj().T)/2)
    return e[::-1],U[:,::-1]
def concave(values):
    blocks=[]
    for v in np.diff(values):
        blocks.append((v,1))
        while len(blocks)>1 and blocks[-2][0]/blocks[-2][1]<blocks[-1][0]/blocks[-1][1]:
            u,m=blocks.pop()
            w,l=blocks.pop()
            blocks.append((w+u,l+m))
    return np.array([a/k for a,k in blocks for _ in range(k)])
stats=dict(instance=0,windows=0,prefixes=0)
errors=dict(layer=0.0,feasibility=0.0,identity=0.0)
ratios=[]
for n in (2,3,5,8):
 for k,g in ((9,1),(12,3),(17,5)):
  for trial in range(5):
    I=np.eye(n)
    X=[]
    for j in range(k):
        M=mat(n)[:,:1 if trial%2 else n]
        X.append(M@M.conj().T)
    X=np.array(X)
    X/=np.trace(X.sum(axis=0)).real
    H=mat(n)
    w,V=eigh(H)
    w/=abs(w).max()
    for h in (.05,.005,.0005):
        steps=[]
        for Xi in X:
            vals,U=eigh(Xi)
            steps.append((U*np.exp(-h*vals))@U.conj().T)
        steps[-1]=steps[-1]@((V*np.exp(1j*h*h*w))@V.conj().T)
        allw=[]
        spectra=[]
        actual=[]
        d=k-g
        for p in range(k):
            R=I
            Z=[None]*k
            inds=(np.arange(k)+p)%k
            for j,i in enumerate(inds):
                M=steps[i]
                Z[i]=R@(I-M@M.conj().T)@R.conj().T/(2*h)
                R=R@M
                if j+1==d:
                    P=R
            B=(I-R@R.conj().T)/(2*h)
            BW=(I-P@P.conj().T)/(2*h)
            errors['identity']=max(errors['identity'],float(np.linalg.norm(BW+sum(Z[i] for i in inds[d:])-B)))
            b,E=eigh(B)
            assert min(b)>1e-9
            gaps=b-np.r_[b[1:],0.]
            weights=np.array([np.cumsum(np.diag(E.conj().T@A@E).real/b)*gaps for A in Z])
            mu,_=eigh(BW)
            actual.append((mu,inds[:d]))
            errors['layer']=max(errors['layer'],float(np.max(np.cumsum(weights[inds[d:]].sum(axis=0)-b+mu))))
            spectra.append(b.cumsum())
            allw.append(weights)
        v=concave(np.r_[0,np.max(spectra,axis=0)])
        L=-np.log1p(-2*h*v)/2
        # Finite common lower envelope in place of an asymptotic epsilon.
        y=np.maximum(0,np.min(allw,axis=0))/np.arange(1,n+1)
        y*=np.minimum(1,L/h/np.maximum(y.sum(axis=0),1.e-40))
        logloss=h*y+(L-h*y.sum(axis=0))/d
        assert logloss.min()>-1.e-12
        for mu,chosen in actual:
            t=np.exp(-2*logloss[chosen].sum(axis=0))
            errors['feasibility']=max(errors['feasibility'],float((np.sort(t)-1+2*h*mu).cumsum().max()))
        ratios.append(float(y.sum()/eigh(X.sum(axis=0))[0][0]))
        stats['instance']+=1
        stats['windows']+=k
        stats['prefixes']+=n*k
assert max(errors.values())<1.e-9
print(json.dumps(dict(status="pass",counts=stats,max_absolute_or_excess=errors,
                      range_retained_over_q=[min(ratios),max(ratios)]),indent=2))
