"""Numerical stress test of switched allocations, including windows touching both arms."""
import numpy as np, json
rng=np.random.default_rng(311223)
counts=dict(instances=0,windows=0,mixed=0,partial=0,tail_sums=0)
worst=0.
def expmpos(X,h):
    a,U=np.linalg.eigh(X)
    return (U*np.exp(-h*a))@U.T
def spectrum(X):return np.linalg.eigvalsh((X+X.T)/2)[::-1]
def concave(y):
    z=[]
    for x in np.diff(y):
        z.append([x,1])
        while len(z)>1 and z[-1][0]/z[-1][1]>z[-2][0]/z[-2][1]:
            a,b=z.pop()
            z[-1][0]+=a
            z[-1][1]+=b
    return np.array([a/b for a,b in z for i in range(b)])
for n in [3,4,6,8]:
 for alpha in [.25,.5,.8,.95]:
  for g in [6,10]:
   for size in [2,g//2,g]:
    eps=.0001
    h=1.e-6
    mu=1/n
    tau=eps*.4
    S=np.diag([mu+tau]*(n-1)+[mu-(n-1)*tau])
    v=np.ones(n)*np.sqrt(mu)
    core=alpha*np.outer(v,v)/n
    e,V=np.linalg.eigh(S-core)
    assert min(e)>0
    W=V*np.sqrt(e)
    N=g
    Q,_=np.linalg.qr(rng.normal(size=(2*N,n)))
    Z=W@Q.T
    other=[np.outer(v,v) for v in Z.T]
    wts=rng.uniform(.4,1.6,size)
    wts/=sum(wts)
    X=other[:N]+[x*core for x in wts]+other[N:]+[0*S]*g
    k=len(X)
    assert np.linalg.norm(sum(X)-S)<1e-12
    masses=np.array([n*np.trace(A) for A in X])
    theta0=1-2*(1-alpha)/(n-1-alpha)
    theta=.85*theta0
    B=.5*((1-alpha)/(1-theta)+(n-1-alpha)/2)
    Y=np.zeros((k,n))
    Y[N:N+size,-2]=theta*masses[N:N+size]
    for inds in [range(N-1,-1,-1),range(N+size,N+size+N)]:
        budget=B
        for i in inds:
            Y[i,-1]=max(masses[i]-budget,0.)
            budget=max(0.,budget-masses[i])
    assert sum(Y[:,-1])>1.
    Y[:,-1]*=.99/sum(Y[:,-1])
    Y*=(1-5*h)/n
    A=[expmpos(M,h) for M in X]
    windows=[]; full=[]
    I=np.eye(n)
    for p in range(k):
        R=I
        for j in range(k):
            R=R@A[(p+j)%k]
            if j+1==k-g:windows.append(np.linalg.svd(R,compute_uv=False)[::-1]**2)
        full.append(spectrum((I-R@R.T)/(2*h)).cumsum())
    w=concave(np.r_[0,np.max(full,axis=0)])
    delta=w[-2]-(mu-.2*eps)
    assert w[-2]-w[-1]>delta>0
    w[:-2]+=delta/(n-2)
    w[-2]-=delta
    L=-np.log1p(-2*h*w)/2
    assert min(L/h-Y.sum(axis=0))>0
    Anew=h*Y+(L-h*Y.sum(axis=0))/(k-g)
    for p,target in enumerate(windows):
        W=(p+np.arange(k-g))%k
        G=(p+k-g+np.arange(g))%k
        ah,al=Y[G,-2:].sum(axis=0)
        if ah>0 and al>0:counts["mixed"]+=1
        if ah>0 and ah<Y[:,-2].sum()-1e-9:counts["partial"]+=1
        got=np.sort(np.exp(-2*Anew[W].sum(axis=0)))
        worst=max(worst,float((got-target).cumsum().max()))
        counts["windows"]+=1
        counts["tail_sums"]+=n
    counts['instances']+=1
assert counts['mixed']>0 and counts['partial']>0 and worst<2e-12
print(json.dumps(dict(status='pass',counts=counts,max_excess=worst),indent=2))
