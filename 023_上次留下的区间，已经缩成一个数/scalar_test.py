"""Stress test for L6 and L9. All integrations are analytic on each row."""
import math,json,random
if not __debug__:raise RuntimeError("Enable assertions")
rng=random.Random(17363)
def check(rows,r):
    L=math.log(r);X=2+2*L
    s=B=E=0.
    Zold=math.inf;parts=[]
    for length,V in rows+[(None,0.)]:
        k=1+B-V*s
        if abs(k)<1e-8:return None
        d=X-(2*V*k+s*V*V-E)
        Z=(d*(-1)+X)+k*k/(s+length) if length is not None else -math.inf
        lo=max(1.,X-Zold);hi=min(r,X-Z)
        if hi>lo:parts.append((lo,hi,d,k,s,B,E,V))
        if length is not None:
            B+=V*length;E+=V*V*length
            s+=length;Zold=Z
    def at(row,t):
        _,_,d,k,left,b,h,v=row
        w=k*k/(d-t)
        return w,(1+b+v*(w-left))/w,h+v*v*(w-left)
    c,p,H=at(parts[-1],r)
    s0,p0,H0=at(parts[0],1)
    variance=H0-(p0*s0-1)**2/s0
    alpha2=r/c
    R=I=N=0.
    for a,b,d,k,*rest in parts:
        A=math.log(b/a)
        # s(t)=k^2/(d-t), u=t/s(t), v=t/abs(k).
        contrib=k*k*((1/a-1/b)/d+(A+math.log((d-a)/(d-b)))/(d*d))
        I+=contrib-A
        R+=(b-a)*((b+a-d)/(k*k)-2/abs(k))+(2+alpha2)*A-alpha2*contrib
        if k<0:N+=2*(b-a)/abs(k)
    gap=E-2*(r-1-L)-r*I
    reconstructed=E-H+c*((p-1)**2+variance+2*N+R)
    error=abs(gap-reconstructed)
    assert gap>=-1e-8 and R>=-1e-8 and error<1e-7,(gap,R,error)
    return dict(gap=gap,R=R,error=error,long=alpha2<.25,sign=N>0)

tests=[([],5/3), ([(10.,.71)],5/3), ([(15.,.81)],5/3), ([(1.,0.),(2.,1.)],5/3)]
for _ in range(8000):
    r=rng.choice([1.01,1.1,1.25,1.5,5/3])
    rows=[(rng.randrange(1,33)/16,rng.randrange(0,49)/16) for j in range(rng.randrange(1,12))]
    tests.append((rows,r))
data=[check(*t) for t in tests]
vals=[v for v in data if v is not None]
print(json.dumps(dict(status="pass",checked=len(vals),flat_excluded=len(tests)-len(vals),
    long_cases=sum(v['long'] for v in vals),increasing_p=sum(v['sign'] for v in vals),
    min_slack=min(v['gap'] for v in vals),min_R=min(v['R'] for v in vals),
    max_identity_error=max(v['error'] for v in vals)),indent=2))
