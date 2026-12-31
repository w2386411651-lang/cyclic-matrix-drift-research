"""Certified optimization for integer target X>=14 using Monge matrices.
Run beside regions.py. No network or third-party modules. Only integer decisions.
"""
from pathlib import Path
import runpy,json,sys
from math import isqrt
z=runpy.run_path(str(Path(__file__).with_name('regions.py')))
S,ceil,mul,high,div,dhi,lg,ex,show=[z[n] for n in
    ('S','ceil','mul','high','div','dhi','lg','ex','show')]
def expo(a,b):
    assert 0<=a<=b
    n=0
    while b>(4*S)<<n:n+=1
    l=ex(a//(1<<n))[0];h=ex(ceil(b,1<<n))[1]
    for _ in range(n):
        l=mul(l,l);h=high(h,h)
    return l,h
def solve(N,K,cap,check=False):
    assert 14<=N<=2000 and 2<=cap<=K and 4<=K<=100000
    X=N*S
    r=isqrt(X*X-4*S*S)
    t=(X+r)//2
    assert t*t-X*t+S*S<=0 and (t+1)**2-X*(t+1)+S*S>0
    y=[S+i*(t-S)//K for i in range(K+1)]
    Y=y[:-1]+[t+1]
    assert all(Y[i]<y[i+1] for i in range(K))
    mesh=max(Y[i+1]-y[i] for i in range(K))
    pl=[];ph=[];kl=[];kh=[];tail=[]
    for a,b in zip(y,Y):
        l=lg(a)[0];h=lg(b)[1]
        pl.append(X//2-h);ph.append(X//2-l)
        kl.append(max(0,(a-dhi(S,a))//2-h))
        kh.append(ceil(b-div(S,b),2)-l)
        if a==t:
            tail.append((0,0));continue
        ul=(X-b+div(S,b))//2;uh=ceil(X-a+dhi(S,a),2)
        candidates=[]
        if ul<=S:
            w=max(0,(X-b-dhi(S,a))//2);W=max(0,ceil(X-a-div(S,b),2))
            candidates.append((mul(a,mul(w,w)),high(b,high(W,W))))
        if uh>=S:
            L,H=expo(max(0,ul-S),uh-S)
            candidates.append((2*mul(a,L)-X,2*high(b,H)-X))
        tail.append((max(0,min(lo for lo,_ in candidates)),max(hi for _,hi in candidates)))
    calls=0
    def cost(i,j):
        nonlocal calls
        calls+=1
        l=pl[j]-kh[i];h=ph[j]-kl[i]
        if h<S:return tail[i]
        lo=mul(y[j],S+mul(max(S,l),max(S,l)))-X
        hi=high(Y[j],S+high(h,h))-X
        if l>=S:return max(0,lo),hi
        return max(0,min(lo,tail[i][0])),max(hi,tail[i][1])
    # A possible strict gain necessarily has T(penultimate start)>t.
    # Allow one extra grid cell for rounding this start upward.
    last=max(i for i in range(1,K+1) if ph[K]-kl[i-1]>=S)
    R=[None]*(K+1); U=R.copy()
    def reverse(left,right,lo,hi):
        if left>right:return
        i=(left+right)//2
        vals=[(a+tail[j][0],b+tail[j][1],j)
              for j in range(max(i,lo),hi+1) for a,b in [cost(i,j)]]
        R[i]=min(v[0] for v in vals)
        U[i]=min(v[1] for v in vals)
        ok=[j for a,b,j in vals if a<=U[i]]
        reverse(left,i-1,lo,ok[-1])
        reverse(i+1,right,ok[0],hi)
    reverse(1,last,1,K)
    if check:
        for i in range(1,last+1):
            vv=[(a+tail[j][0],b+tail[j][1]) for j in range(i,K+1) for a,b in [cost(i,j)]]
            assert max(R[i],min(v[0] for v in vv))<=min(U[i],min(v[1] for v in vv))
    best_lo,best_hi=tail[0];cuts=()
    rows=[]
    L=[None]+[0]*K;H=L.copy();paths=[()]*(K+1)
    for j in range(1,K+1): L[j],H[j]=cost(0,j)
    for blocks in range(1,cap):
        if blocks>1:
            A=[None]*(K+1);B=A.copy();steps=[()]*(K+1)
            def pivot(left,right,imin,imax):
                if left>right:return
                mid=(left+right)//2
                opts=[]
                for i in range(imin,min(imax,mid)+1):
                    a,b=cost(i,mid)
                    opts.append((L[i]+a,H[i]+b,i))
                assert opts
                A[mid]=min(v[0] for v in opts)
                B[mid],p=min((v[1],v[2]) for v in opts)
                steps[mid]=paths[p]+(p,)
                ok=[i for a,b,i in opts if a<=B[mid]]
                pivot(left,mid-1,imin,ok[-1])
                pivot(mid+1,right,ok[0],imax)
            pivot(1,K,1,K)
            if check:
                for j in range(1,K+1):
                    vals=[(L[i]+a,H[i]+b) for i in range(1,j+1) for a,b in [cost(i,j)]]
                    assert max(A[j],min(a for a,b in vals))<=min(B[j],min(b for a,b in vals))
                    assert B[j]-A[j]<10**11
            L,H,paths=A,B,steps
        for j in range(1,K+1):
            best_lo=min(best_lo,L[j]+tail[j][0])
            if H[j]+tail[j][1]<best_hi:
                best_hi=H[j]+tail[j][1]
                cuts=paths[j]+(j,)
        indices=(0,)+cuts
        assert best_hi==sum(cost(i,j)[1] for i,j in zip(indices,indices[1:]))+tail[indices[-1]][1]
        assert best_lo<=best_hi
        # curvature bound on the last B: T<=2*(N/2-1)^2.
        bound=blocks*N*S+2*high(X//2-S,X//2-S)
        error=ceil(high(bound,high(mesh,mesh)),4)
        next_err=ceil(high(bound+X,high(mesh,mesh)),4)
        necessary=min(L[i]+R[i] for i in range(1,last+1))-next_err
        rows.append(dict(n=blocks+1,strict_gain_floor=show(necessary),
              saturation_proved=necessary>best_hi,
              enclosure=[show(best_lo-error),show(best_hi)],
              grid_min=[show(best_lo),show(best_hi)],mesh_error=show(error),
              cuts=['t' if j==K else show(y[j]) for j in cuts]))
    z['lg'].cache_clear();z['ell'].cache_clear()
    return dict(X=N,K=K,cutoff_index=last,mesh=show(mesh),cost_queries=calls,rows=rows)
def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    if len(sys.argv)>1:
        N,K,n=map(int,sys.argv[1:])
        return solve(N,K,n)
    small=[solve(n,64,6,True) for n in (14,20,50,100,1000)]
    runs=[solve(n,k,6) for n,k in [(14,16384),(20,8192),(50,8192),(100,8192),(1000,20480)]]
    return dict(status='pass',full_search_controls=len(small),runs=runs)
if __name__=='__main__':print(json.dumps(main(),indent=2))
