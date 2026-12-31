"""Finite checks for the flat product inequalities (S1)-(S3)."""
from collections import Counter
import numpy as np
import json

ct=Counter()
err={}
rng=np.random.default_rng(30261230)
def check(key,val):
    v=float(val)
    assert np.isfinite(v) and v<1e-8,(key,v)
    err[key]=max(0.,err.get(key,0.),v)

def sv(X):
    return np.linalg.svd(X,compute_uv=False)

def f(a):
    assert np.max(abs(a))<=1+1e-10
    return np.sum(1-np.sqrt(np.maximum(0,1-a*a)))

def trial(c,h,U,kind):
    n=len(h)
    D=np.diag(np.exp(h))
    B=c*np.exp(-h[:,None])*U
    L=-np.log(c)
    Y=B@D
    W=U*np.sinh(h[None,:]-h[:,None])/np.sinh(L)
    check("contractions",max(sv(B)[0],sv(D)[0])-1)
    check("flat",np.linalg.norm(D@B-c*U))
    a=sv(Y)
    u=(a-c*c/a)/(1-c*c)
    asym=float(np.sum((u+u[::-1])**2))
    check("W",np.max(abs(sv(W)-np.sort(abs(u))[::-1])))
    T=abs(np.trace(U))
    upper=n-f(u)-asym/16
    check("S1",T-upper)
    check("S2",T-(n-2*f(np.array([max(abs(u))]))))
    if asym>1e-7:ct['unpaired']+=1
    if kind in ('pairs','single'):
        check("real_equality",abs(T-upper))
        check("pairing",max(abs(u+u[::-1])))
    if kind=='single':check("single_equality",abs(T-(n-2*f(np.array([max(abs(u))])))))
    # Exact partition of the integration interval for single thresholds.
    cuts=np.unique(np.r_[-L,np.clip(h,-L,0),0])
    area=0.
    for x,y in zip(cuts[:-1],cuts[1:]):
        if y-x<1e-14:continue
        t=(x+y)/2
        z=(h>=t).astype(float)
        T0=U*(z[None,:]-z[:,None])
        dist=np.linalg.norm(W-T0)**2
        D0=np.where(z>0,1.,c)
        Y0=c*U*(D0[None,:]/D0[:,None])
        a0=sv(Y0)
        u0=(a0-c*c/a0)/(1-c*c)
        check("S3_transfer",np.sum((u-u0)**2)-2*dist)
        check("cut_pairing",max(abs(a0*a0[::-1]-c*c)))
        # Evaluate the block nuclear norms instead of taking a square root at 1.
        nuc=sum(sv(U[np.ix_(z==j,z==j)]).sum() for j in (0,1))
        check("block_trace",T-nuc)
        area+=(y-x)/L*(n-nuc-dist/2)
        ct['cuts']+=1
    check("S3",f(u)-area)
    ct[kind]+=1

def main():
    assert __debug__
    for n in (2,3,4,5,8,13,18):
        for c in (.025,.12,.35,.6,.93,.99):
            for case in ('real','complex'):
                for _ in range(8):
                    x=rng.normal(size=(n,n))
                    if case=='complex':x=x+1j*rng.normal(size=(n,n))
                    U=np.linalg.qr(x)[0]
                    trial(c,np.log(c)*rng.uniform(.01,.99,size=n),U,case)
            for kind in ('pairs','single'):
                for a in (0.,.1,.65,.95,.999):
                    U=np.eye(n)
                    h=np.zeros(n)
                    for j in range(0,2 if kind=='single' else n-1,2):
                        sine=a if not j else a*rng.random()
                        cos=np.sqrt(1-sine*sine)
                        h[j+1]=np.log(c)
                        U[j:j+2,j:j+2]=[[cos,-sine],[sine,cos]]
                    trial(c,h,U,kind)
    assert ct['unpaired']>300
    print(json.dumps(dict(status="pass",counts=ct,tolerance=1e-8,
        max_absolute_or_excess=err,seed=30261230,
        scope="Random contractions and constructive sharpness. No numerical test establishes the inequalities for all inputs."),indent=2,sort_keys=True))
if __name__=='__main__':main()
