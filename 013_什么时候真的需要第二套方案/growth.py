"""Check the explicit upper construction in Appendix 3 by direct integration.
Decimal checks are diagnostics, not lower bounds or certificates of uniqueness.
"""
from decimal import Decimal as D,localcontext
import json

def case(m,h,X):
    one=D(1)
    root=D(5).sqrt()
    beta={1:[one],2:[one/2,one],3:[(3-root)/2,(1+root)/4,one]}[m]
    f=sum(y*(1-x)**2 for x,y in zip([D(0)]+beta,beta))
    P={1:one,2:3*one/4,3:(17-5*root)/8}[m]
    assert abs(f-P)<D('1e-90')
    for i in range(m-1):
        assert abs(2*beta[i+1]*(1-beta[i])-(1-([D(0)]+beta)[i])**2)<D('1e-90')
    lam=(D(2)**(h-2)/(beta[0]*X))**(one/h)
    pts=[D(0)]+[D(2)**(i-1)*lam**(-i) for i in range(1,h)]+[beta[0]*X]
    assert all(p<q for p,q in zip(pts,pts[1:]))
    total=D(0)
    mass=one
    v=(X-1/pts[1])/2
    max_err=D(0)
    for i in range(1,h+1):
        a,b=pts[i-1:i+1]
        if i>1:v=mass/a-((a-pts[i-2])*b/(a*(b-a))).sqrt()
        assert v>0
        total+=v*v*(b-a)
        mass+=v*(b-a)
        max_err=max(max_err,abs(mass**2/b-total-X+a)/X)
    for p,q in zip(beta,beta[1:]):
        y=q*X
        v=((1-p)*X-1/y)/2
        assert v>0
        total+=v*v*y
        max_err=max(max_err,abs((1+y*v)**2/y-v*v*y-X+p*X)/X)
    assert max_err<D('1e-62')
    ratio=(4*total/X**3-P+4*(h-1)*beta[0]/X)/(2*h*beta[0]*lam/X)
    return dict(X=str(X),relative_third_term=str(+ratio),max_error=str(max_err))
def main():
    if not __debug__:raise RuntimeError("Enable assertions")
    rows=[]
    with localcontext() as ctx:
        ctx.prec=185
        for m in (1,2,3):
            for h in (2,3,4,5):
                cases=[case(m,h,D(10)**k) for k in (10,20,40)]
                err=[abs(D(c['relative_third_term'])-1) for c in cases]
                assert err[2]<D('1e-6') and err[2]<err[1]<err[0]
                rows.append(dict(m=m,h=h,observations=cases))
    return dict(status='pass',tests=36,rows=rows)
if __name__=='__main__':print(json.dumps(main(),indent=2))
