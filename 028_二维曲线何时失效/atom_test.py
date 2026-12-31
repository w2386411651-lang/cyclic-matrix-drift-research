"""Real witnesses and coverage for (U1), (U3) and the finite example."""
import numpy as np
import json
from collections import Counter
cnt=Counter(); errors={}
def ck(name,x):
    v=float(np.max(x))
    assert np.isfinite(v) and v<1e-8,(name,v)
    errors[name]=max(errors.get(name,0.),v)
def trial(n,h,theta,g):
    a=1/n+theta;b=1/n-(n-1)*theta
    lam=np.r_[np.full(n-1,a),b]
    I=np.eye(n)
    u=I[-1]-np.ones(n)/np.sqrt(n)
    H=I-2*np.outer(u,u)/(u@u)
    P=H*np.sqrt(lam)
    X=np.array([np.outer(v,v) for v in P])
    ck("resolution",abs(X.sum(axis=0)-np.diag(lam)))
    ck("mass",abs(X.trace(axis1=1,axis2=2)-1/n))
    A=[I+n*np.expm1(-h/n)*Y for Y in X]
    k=n*g+2*g+1
    special={g*i:i for i in range(n)}
    cells=[A[special[i]] if i in special else I for i in range(k)]
    Q=np.linalg.multi_dot(A)
    T=np.trace(Q)
    N=np.linalg.norm(Q,ord='nuc')
    ck("trace",n-h-T)
    ck("residual",N-T-2*h**4)
    for j in range(k):
        gap={(j+i)%k for i in range(g)}
        seen=set(special)&gap
        assert len(seen)<=1
        W=[(j+i)%k for i in range(g,k)]
        R=np.linalg.multi_dot([cells[i] for i in W])
        sv=np.linalg.svd(R,compute_uv=False)[::-1]
        y=(1-sv**2)/(2*h)
        if not seen:
            ck("pure_start",abs(R-Q))
            ck("pure_spectrum",abs(y-lam)-2*h)
            cnt["pure"]+=1
        else:
            L=np.diag(lam)-X[special[next(iter(seen))]]
            desired=np.r_[np.full(n-2,a),b+theta,0.]
            ck("deleted_spectrum",abs(np.linalg.eigvalsh(L)[::-1]-desired))
            ck("omitted",sum(abs(y-desired))-2*h)
            cnt["omitted"]+=1
    cnt["rings"]+=1
for n in (2,3,4,5,8,11):
    for g in (1,2,4):
        for t in (.1,.4,.8):
            for h in (.0005,.01): trial(n,h,t/(n*(n-1)),g)
# Enumerate all 512 positions independently using only the three-by-three matrices.
u=np.linalg.cholesky(np.eye(3)*1.125-np.ones((3,3))/8)
A=[np.eye(3)-np.outer(v,v)/6 for v in u]
T=np.trace(A[0]@A[1]@A[2])
N=np.linalg.norm(A[0]@A[1]@A[2],ord='nuc')
for i in range(512):
    P=np.eye(3)
    for p in range(1,512):
        j=(p+i)%512
        if j<3:P=P@A[j]
    v=1-np.linalg.svd(P,compute_uv=False)[::-1]**2
    if i<3:
        ck("512_special",abs(v[0]+v[1]-50567/82944))
    else:
        assert .33668<v[0]<.33669 and .33659<v[1]<.33660 and .23894<v[2]<.23896
    cnt["finite"]+=1
assert T>2.5 and N-T<.000011
print(json.dumps(dict(status="pass",counts=cnt,tolerance=1e-8,max_absolute_or_excess=errors,
                      short_observations=dict(trace=T,nuclear=N)),indent=2))
