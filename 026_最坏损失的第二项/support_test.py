"""Rational sign checks for the supporting line and switch estimate, including n=3."""
from fractions import Fraction as F
import json
count=dict(parameters=0,linear_endpoints=0,split_costs=0,switch=0)
for n in [3,4,5,6,7,10,16,32,64,128,256,1024]:
    k=F(n-1,n)
    L2=F(2*(n-2),n*(n-1))
    K=F(n-1,2*(n-2))
    assert L2*K==F(1,n)
    for j in range(1,n-1):
        assert F((n-1)*j,2*(n-1-j))>=j*K
        count['split_costs']+=1
    for ii in range(1,49):
        a=F(ii,48)
        theta=1-2*(1-a)/(n-1-a)
        assert 0<theta<=1
        f2=a*theta
        A=1/a-1
        # A >= k(1/f-1), by squaring positive terms.
        assert (A+k)**2*f2>=k*k
        for jj in range(49):
            x=F(1,n)+k*F(jj,48)
            n0=(n-1)*x
            slope=n/x-1
            intercept=(n-1)*(1-x)
            assert intercept-slope*n0<0
            # Right endpoint of (R9), constant + coeff * sqrt(f2).
            const=A*n*x-k*(intercept+slope*x)
            coeff=k*slope-A
            if coeff<0:assert const>=0 and const**2>=coeff**2*f2
            elif const<0:assert coeff**2*f2>=const**2
            count['linear_endpoints']+=2
            count['parameters']+=1
        B=(n-1-a)/2
        for j in range(1,7):
            t=a*F(j,6)
            for z in (F(0),F(1,4),F(1,2),F(3,4),F(1)):
                M=B+z*(n-a-B)
                w=min(theta*t,M-B)
                assert (t-w)*(M-w)>=t*(1-a)
                count['switch']+=1
r=F(1,100)
assert 4-372*r+585*r*r>0
assert (F(1,24)+r/16+2*r)**2-(4*r*r+r/3)==(4-372*r+585*r*r)/2304
for t in (F(1,1000000),F(1,1000),F(1,20),F(1,15)):
    rho=t*t/(F(1,3)-4*t)
    assert 0<rho<=t<=F(1,15)
    assert t*t+rho/3==2*(F(1,3)-2*t)*rho
print(json.dumps(dict(status='pass',counts=count,exact=True),indent=2))
