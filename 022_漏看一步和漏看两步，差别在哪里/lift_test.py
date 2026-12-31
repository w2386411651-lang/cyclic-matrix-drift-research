"""Verify the tilted matrices before taking the limit in Sections 17-19."""
import math,json
import numpy as np
if not __debug__:raise RuntimeError("Enable assertions")
mu=1/3
def lift(tables,x,kappa,e):
    t=e**2-(x-kappa)*e**3
    c=mu-2*t
    A=mu+t
    u=np.sqrt([mu-2*x*e/3,mu+x*e/3,mu+x*e/3])
    S=A*np.eye(3)-3*t*np.outer(u,u)
    R=math.sqrt(A)*np.eye(3)+(math.sqrt(c)-math.sqrt(A))*np.outer(u,u)
    Y=[np.outer(p,p) for p in R.T]
    p=R[:,0]/np.linalg.norm(R[:,0])
    d=u-(u@p)*p
    d/=np.linalg.norm(d)
    def mtx(angle,mass):
        vec=p*math.cos(angle)+d*math.sin(angle)
        return np.outer(vec,vec)*mass
    groups=[[mtx(math.sqrt(2)*v*e,a*e) for a,v in side] for side in tables]
    endpoint=sum(groups[0]+groups[1])
    mass=np.trace(Y[0]-endpoint)
    ang=.5*math.asin(-2*(p@endpoint@d)/mass)
    center=mtx(ang,mass)
    r,U=np.linalg.eigh(center+endpoint+Y[1]+Y[2])
    C=R@((U/np.sqrt(r))@U.T)
    vectors=[C@Z@C.T for Z in groups[0]+[center]+groups[1][::-1]+Y[1:]]
    defect=float(np.linalg.norm(sum(vectors)-S))
    assert defect<1e-13
    b=len(vectors)-2
    pos=list(range(b))+[2*b,4*b]
    holes=set(tuple(k for k,z in enumerate(pos) if start<=z<start+b) for start in range(1-b,4*b+1))
    holes.remove(())
    assert len(holes)==2*b+1
    err=0.
    for I in holes:
        YI=sum(vectors[j] for j in I)
        D=np.trace(YI)-c+np.linalg.eigvalsh(S-YI)[0]
        if I[0]>=b:target=-x
        else:
            slope=tables[0]+[None]+tables[1][::-1]
            side=[slope[j] for j in I if slope[j] is not None]
            H=2*sum(a*v*v for a,v in side)
            target=2*x+H
            if len(tables[0]) not in I:
                target-=2*(1+sum(a*v for a,v in side))**2/sum(a for a,v in side)
        err=max(err,float(abs((D-2*t)/e**3-target)))
    return dict(windows=len(holes),error=err,defect=defect)
x=math.sqrt((11+2*math.sqrt(37))/27)
tests=[([[(2*x,(3*x-1/x)/4)],[]],x),
       ([[(.8,.25)],[(.9,.4)]],.8),
       ([[(.6,.4),(.5,.12)],[(.7,.3),(.3,.11)]],1.),
       ([[(.7,.2),(.8,.2),(.65,.19)],[(.6,.61)]],1.05)]
rows=[]
for tables,x in tests:
    suite=[lift(tables,x,.02,2.**(-j)) for j in range(6,12)]
    assert suite[-1]['error']<.03 and suite[-1]['error']<suite[0]['error']/12
    rows.append(suite)
print(json.dumps(dict(status='pass',total=sum(r['windows'] for suite in rows for r in suite),
                      epsilon_powers=list(range(6,12)),suites=rows),indent=2))
