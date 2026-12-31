"""Independent LP checks of branch costs for the four-position inputs.
Only SciPy and NumPy needed. No symbolic window eigenvalue formula is used.
"""
import sys,json,itertools
if len(sys.argv)>1:sys.path.append(sys.argv[1])
import numpy as np
from scipy.optimize import linprog
if not __debug__:raise RuntimeError("Enable assertions")

# The first two entries of x are U=(w2-mu)/t and V=(c-w3)/t.
# All 12 local z entries are variables. No grouping of their masses is assumed.
def test(n):
    e=1/n
    mu=1/3
    rho=3*e**4
    t=e**2*(1-.45*e)
    A=mu+t;c=mu-2*t
    u=np.sqrt([(t-e**3)/(3*t),(t+.5*e**3)/(3*t),(t+.5*e**3)/(3*t)])
    W=np.sqrt(A)*np.eye(3)+(np.sqrt(c)-np.sqrt(A))*np.outer(u,u)
    Y=[np.outer(p,p) for p in W.T]
    X=[Y[0]*e/np.trace(Y[0]),Y[0]*(1-e/np.trace(Y[0])),*Y[1:]]
    pos=[0,1,4,7]
    holes=sorted(set(tuple(k for k,p in enumerate(pos) if j<=p<j+2) for j in range(-1,8)))
    assert len(holes)==6
    holes.remove(())
    S=sum(X)
    assert max(abs(np.linalg.eigvalsh(S)-[c,A,A]))<1e-14
    spectra=[]
    for I in holes:
        eig=np.linalg.eigvalsh(S-sum(X[j] for j in I))[::-1]
        assert abs(eig[0]-A)<1e-14 and eig[:2].sum()>1-A
        spectra.append(eig.cumsum())
    # w3 <= c < A, w2+w3 <= 1-A. Only 12, 21 and 13 can witness the two ranks.
    Z=np.eye(14)[2:].reshape(4,3,14)
    g=np.array([mu+2*t,mu,c])
    w=np.zeros((3,14))
    w[:,:2]=t*np.array([[-1,1],[1,0],[0,-1]])
    p2=w[0]-w[1];p3=w[1]-w[2]
    solved=0;mins=[];witness=False
    for choices in itertools.product([(0,1),(1,0),(0,2)],repeat=5):
        L=[p2,p3,*list(w-Z.sum(axis=0))]
        b=[g[1]-g[0],g[2]-g[1],*(-g)]
        knots=[1.] # tangent at the full spectrum
        for I,ev,(i,j) in zip(holes,spectra,choices):
            r=w-sum(Z[k] for k in I)
            L.extend([r[i],r[i]+r[j],r.sum(axis=0)])
            b.extend([ev[0]-g[i],ev[1]-g[i]-g[j],ev[2]-1])
            if j==2:knots.append((1-ev[1]-mu)/t)
        # Use one supporting plane of the exact quadratic per branch.
        k=min(knots)
        coeff=t*t/rho
        obj=np.r_[coeff*2*(k-1),coeff*(4-k),np.full(12,-1.)]
        intercept=1+coeff*(1-k*k)
        res=linprog(obj,A_ub=-np.array(L),b_ub=-np.array(b),
            bounds=[(-mu/t,(.5-mu)/t),(0,c/t)]+[(0,None)]*12,
            options=dict(primal_feasibility_tolerance=1e-10,dual_feasibility_tolerance=1e-10))
        if res.status==2:continue
        assert res.success
        solved+=1
        mins.append(intercept+res.fun)
        if k==1.:
            f=linprog(np.r_[0.,0.,np.full(12,-1.)],A_ub=-np.array(L),b_ub=-np.array(b),
                       bounds=[(1,1),(0,0)]+[(0,None)]*12,
                       options=dict(primal_feasibility_tolerance=1e-10,dual_feasibility_tolerance=1e-10))
            if f.success and abs(1+f.fun-2*c)<1e-8:witness=True
    assert witness and abs(min(mins)-2*c)<2e-8,(e,min(mins),2*c)
    return dict(n=n,total=3**5,feasible=solved,lp_bound=float(min(mins)),prediction=float(2*c))
print(json.dumps(dict(status="pass",rows=[test(n) for n in (100,150,200,300)]),indent=2))
