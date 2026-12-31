"""Direct maximization over ordered test spectra, without the polynomial bound."""
import math,random,json
rand=random.Random(732129)
def solve(n,c):
    a=1-2/n
    lo,hi=.55,.75
    for _ in range(56):
        t=(lo+hi)/2
        if 2*a+t-4*a*t*t-3*t**3>0:lo=t
        else:hi=t
    tn=(lo+hi)/2
    cn=tn*(1-2*tn*tn)/2
    if c>cn:return cn,(1-tn)/2,1-1/n,c*(1-1/n)
    lo,hi=tn,math.sqrt(.5)
    for _ in range(56):
        t=(lo+hi)/2
        if t*(1-2*t*t)>2*c:lo=t
        else:hi=t
    r=(1-(lo+hi)/2)/2
    return cn,(1-tn)/2,r,c*r+r*(1-r)*(1-2*r)**2/2
def L(v):
    return math.fsum((v[j-1]-v[j])*sum(max(x*y*(x-y) for y in v[j:]) for x in v[:j])
                     for j in range(1,len(v)) if v[j-1]!=v[j])
def partitions(m,n,cap):
    if n==1:
        if m<=cap:yield [m]
        return
    for a in range((m+n-1)//n,min(cap,m)+1):
        for row in partitions(m-a,n-1,a):yield [a]+row
dims=(2,3,4,5,6,8,12,16,24,32,64)
counts={'partitions':0,'random':0,'prescribed':0,'comparisons':0}
worst=-1.0
for n in dims:
    cn=solve(n,0)[0]
    cs=(0,.02,1/27,.05,cn*(1-1e-5),cn,cn*(1+1e-5),.10,1)
    refs={c:solve(n,c)[3] for c in cs}
    def check(v,kind):
        global worst
        q=v[0]
        val=L(v)
        assert abs(sum(v)-1)<1.e-12 and all(a>=b>=0 for a,b in zip(v,v[1:]))
        if q<=.75 and n>=3:assert val<=.06045696*(q-1/n)/(.82-1/n)+1e-12
        for c,ref in refs.items():
            diff=c*(1-q)+val/2-ref
            assert diff<2e-12,(n,c,v,diff)
            worst=max(diff,worst)
        counts[kind]+=1
        counts['comparisons']+=len(refs)
    check([1/n]*n,'prescribed')
    for c in cs:
        a,b,r,val=solve(n,c)
        if c<=a:
            v=[1-r,r]+[0]*(n-2)
            assert abs(L(v)/2+c*r-val)<2e-14
            check(v,'prescribed')
    if n<=8:
        for row in partitions(32,n,32):check([v/32 for v in row],'partitions')
    for i in range(360 if n<24 else 60):
        v=sorted([rand.gammavariate([.08,.3,1,5,40][i%5],1) for j in range(n)],reverse=True)
        z=sum(v)
        check([a/z for a in v],'random')
switches={str(n):solve(n,0)[:2] for n in (2,3,4,10,100,float('inf'))}
assert abs(switches['inf'][0]-1/27)<1e-14 and abs(switches['2'][0]-1/(6*math.sqrt(3)))<1e-14
opt=solve(3,.05)
peaks={}
for n in (2,3,4,10,float("inf")):
    c=1/(32*(1-1/n))
    cn,_,r,f=solve(n,c)
    assert c<cn
    assert abs(f*32-1-max(0,32*(c*r+r*(1-r)*(1-2*r)**2/2)-1))<1.e-12
    peaks[str(n)]=dict(c=c,r=r,excess=f*32-1)
assert .3275508<peaks['2']['excess']<.3275509
print(json.dumps(dict(status="pass",counts=counts,peaks=peaks,max_signed_excess=worst,switches=switches,
                      n3_c005={'r':opt[2],'value':opt[3],'relative_excess':opt[3]*30-1}),indent=2))
