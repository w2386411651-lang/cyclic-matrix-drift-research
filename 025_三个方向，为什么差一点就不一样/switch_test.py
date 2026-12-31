"""Check the three-site formula by independent enumeration of all 56 rank choices."""
import sys,json,itertools
if len(sys.argv)>1:sys.path.append(sys.argv[1])
import numpy as np
from scipy.optimize import linprog,minimize
from itertools import combinations_with_replacement as comb
m=1/3
def predicted(t,r):
    if t==0:return 0.
    b=m-2*t
    v=min(b,max(0.,(2*r-3*t)/1.5))
    N=2*r*(b-v)+3*t*v+.75*v*v
    u=min(t,max(0.,r-t))
    v=min(b,max(0.,(r-5*t)/2))
    S=r*(m-2*u-v)+(t+u)**2+(4*t+u)*v+v*v
    return min(N,S)
# Each position can use any ordered pair of distinct axes for its first and
# second prefix. Positions are interchangeable. We do not impose switch types.
axes=list(itertools.permutations(range(3),2))
counts=dict(patterns=0,feasible_patterns=0,optimizations=0,comparisons=0)
eye=np.eye(12)
w=eye[:3]
z=eye[3:].reshape(3,3,12)
E=w.sum(axis=0,keepdims=True)
rho=[.001,.01,.03,.05,.08,.1,.2,1/3,.5,.8,1.0]
maxerr=maxgap=maxviol=0.
rows=[]
for t in [0.,.0001,.001,.01,.02,.04,.06,1/15,1/12]:
    a=m+t
    p=2*a*a+(m-2*t)**2
    vals=[20.]*len(rho)
    for choices in comb(axes,3):
        counts['patterns']+=1
        L=[w[0]-w[1],w[1]-w[2],w[0],w[0]+w[1]]
        b=[0.,0.,a,2*a]
        L+=list(w-z.sum(axis=0))
        b+=[0.,0.,0.]
        for zi,(i,j) in zip(z,choices):
            h=w-zi
            L.extend([h[i],h[i]+h[j],h.sum(axis=0)])
            b.extend([a,2*m,2*m])
        A,B=np.array(L),np.array(b)
        def lp(c):
            return linprog(c,A_ub=-A,b_ub=-B,A_eq=E,b_eq=[1.],bounds=(0,None),method="highs",
                 options=dict(primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9))
        r0=lp(np.zeros(12))
        if r0.status==2:continue
        assert r0.success
        counts['feasible_patterns']+=1
        x=r0.x
        for index,r in enumerate(rho):
            def obj(x):return .5*(x[:3]@x[:3]-p)+r*(1-x[3:].sum())
            def grad(x):return np.r_[x[:3],np.full(9,-r)]
            ans=minimize(obj,x,jac=grad,bounds=[(0.,1.)]*12,
                constraints=[dict(type='eq',fun=lambda v:E@v-1.,jac=lambda v:E),
                             dict(type='ineq',fun=lambda v:A@v-B,jac=lambda v:A)],
                method='SLSQP',options=dict(ftol=2e-13,maxiter=250))
            x=ans.x
            viol=max(float((B-A@x).max()),float(abs(E@x-1.).max()),float(-x.min()))
            # A separate LP on the tangent gives an a posteriori gap for each pattern.
            grad0=grad(x)
            bound=lp(grad0)
            assert bound.success
            gap=float(grad0@x-bound.fun)
            maxgap=max(maxgap,gap)
            maxviol=max(maxviol,viol)
            assert gap<3e-6 and viol<1e-8,(t,choices,r,gap,viol,ans.message)
            vals[index]=min(vals[index],obj(x))
            counts["optimizations"]+=1
    for r,found in zip(rho,vals):
        pred=predicted(t,r)
        maxerr=max(maxerr,abs(found-pred))
        assert abs(found-pred)<2e-7,(t,r,pred,found)
        counts["comparisons"]+=1
        rows.append([t,r,pred,float(found)])
print(json.dumps(dict(status='pass',counts=counts,max_difference=float(maxerr),largest_tangent_gap=maxgap,
                 largest_viol= maxviol,fields=['tau','rho','formula','enumeration'],values=rows),indent=2))
