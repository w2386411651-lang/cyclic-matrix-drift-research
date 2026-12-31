"""Finite checks of the fourth-order example and the exact lower certificate.
Evaluated twice: direct matrix products/SVD and high-precision scalar identities.
"""
from decimal import Decimal as D,localcontext
from collections import Counter
import json
import numpy as np
counts=Counter()
worst=0.
def near(x,y):
    global worst
    d=abs(float(x)-float(y))
    assert d<1.e-12
    worst=max(worst,d)
def run(x):
    # A,B,A and B,A,A
    w=x/3; s=1-w
    T=(1+s)*(1+s*s)/2
    det=s**3
    H=T*T-2*det
    N=(T*T+w*w*(1-s*s)**2/4).sqrt()
    l=(N-(N*N-4*det).sqrt())/2
    gap=T-l-(H-l*l).sqrt()
    rhs=2*l*(N-T)/(T-l+(H-l*l).sqrt())
    assert abs(gap-rhs)<D("1e-90")
    assert l>=D(".9") and l*l<H/2
    assert T>=2-x and gap>=x**4/2916
    A=np.diag([1.,float(s)])
    B=np.array([[1+float(s),float(w)],[float(w),1+float(s)]])/2
    Q=A@B@A; R=B@A@A
    near(np.trace(Q),T)
    near(np.linalg.norm(Q)**2,H)
    near(np.linalg.svd(R,compute_uv=False)[-1],l)
    near(np.linalg.norm(R,ord="nuc"),N)
    counts['aba']+=1
    # Universal lower-bound comparisons, including the switch.
    t=x/2; s=1-t
    u=(s*s+t*t*(1-s*s)**2/2).sqrt()
    assert s<=u<=1 and 2*u-2*s<=3*t**4
    for c in (1,2,5,31,304,10**7):
        for j in range(51):
            v=s*s+(s-s*s)*j/50
            b=(2*u*u-v*v).sqrt()
            assert 2*u-v-b>=(s-v)**2/2-D("1e-90")
            assert 2*u-v-b+(v-s*s)/(c+1)>=min(t*t,t/D(c))/10-D("1e-90")
            counts["intersection"]+=1
    for eta in (x**3,16*x**3,20*x**3,x,x.sqrt(),D(".5"),D(1)):
        Y=min(x*x,x*eta)
        assert max(gap,Y/40-3*x**4/16)>=(Y+x**4)/50000
        counts['scales']+=1
    h=-2*s.ln()
    comm=(s.ln()**2*t*(1-t*t).sqrt())/h**3
    assert comm>1/D(16)
    return dict(x=str(x),quartic=str((gap/x**4).quantize(D("1e-15"))),
                normalized_commutator=str(comm.quantize(D("1e-15"))))
with localcontext() as ctx:
    ctx.prec=112
    records=[run(D(1)/32/10**i) for i in range(18)]
print(json.dumps(dict(status="pass",counts=counts,precision=112,
                      svd_error=worst,selected=records[::4]),indent=2))
