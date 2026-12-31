"""Check both offline selectors, including terminal rank K and F7–F9, against exhaustive enumeration."""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
from itertools import combinations
import json,math,random,subprocess
import numpy as np

base=Path(__file__).resolve().parent
seed=301226
rng=random.Random(seed)
ct=Counter()
err={}
def check(name,excess):
    x=float(excess)
    assert math.isfinite(x) and x<=1e-8,(name,x)
    err[name]=max(err.get(name,0.),x)

def strong():
    X=[[F(9,10),F(1,10)],[F(14,100),F(24,100)]]
    Y=[[F(9,10),F(9,200)],[F(14,45),F(24,100)]]
    a,b=X
    H=sum(i*i for row in X for i in row)
    l=F(2105,10000)
    p=1-sum(i*i for i in a)
    d=F(9,20)**2-sum(i*i for i in b)
    e=sum(i*j for i,j in zip(a,b))
    assert p>0 and p*d-e*e==F(54,1000000)
    assert H==F(8972,10000) and a[0]+b[1]==F(114,100)
    assert Y[0][0]==a[0] and Y[1][1]==b[1]
    assert Y[0][1]==a[1]*F(9,20) and Y[1][0]==b[0]*F(20,9)
    f,g=Y
    assert l**4-l*l*sum(i*i for row in Y for i in row)+(f[0]*g[1]-f[1]*g[0])**2 < 0
    assert 1-(H-l*l-1)/2-l>F(863,1000)
    ct["exact_strong_example"]=1
    for n in [2,3,5,9,24,79]:
        for delta in [F(0),F(1,1000),F(1,2),F(5,4),F(n-1,1)]:
            v=n-delta
            tail=[max(F(0),v-r)**2/(n-r) for r in range(n)]+[0]
            w=[tail[j]-tail[j+1] for j in range(n)]
            assert 1>=w[0]>=w[-1]>=0 and w==sorted(w,reverse=True) and sum(w)==v**2/n
            ct["strong_envelopes"]+=1

def lnbounds(x):
    # 2 * atanh((x-1)/(x+1)), geometric tail estimate, rational input x>1
    z=(x-1)/(x+1)
    s=sum(2*z**(2*j+1)/(2*j+1) for j in range(80))
    return s,s+2*z**161/(161*(1-z*z))
def scalar():
    lo,hi=lnbounds(F(3513,1000))
    assert F(12564,10000)<lo<hi<F(12565,10000)
    for B,R in [(10,'3.236'),(50,'5.547'),(100,'7.218')]:
        r=F(R)
        a=max(F(3513,1000),r-1/r)
        l,_=lnbounds(a)
        assert (r*r-1)*(1+l)-r*a>B
        ct["exact_F2_upper"]+=1
    for R in [2.8,3,3.6,4,9,50,100]:
        a=max(3.513,R-1/R)
        L=math.log(a)
        y=np.unique(np.r_[0.,1/a,1.,R,np.geomspace(1e-5,120,500)])
        lhs=np.where(a*y<1,a*y,1+np.log(np.maximum(1,a*y)))
        for q in np.linspace(1.01,2,21):
            check('F6',np.max((1+2*L)*y-L*R**(2-q)*y**q-lhs))
            ct["F6_points"]+=len(y)

def allchains(k,d,n,choices):
    for s in range(1,min(k//(k-d+1),len(choices)+1)):
        for sub in combinations(sorted(choices,key=lambda z:z[1]),s):
            mm=[a[1] for a in sub]
            if len(set(mm))<s:continue
            for v in range(k):
                ids=sorted([v]+[a[0] for a in sub])
                if min(b-a for a,b in zip(ids,ids[1:]+[ids[0]+k]))>k-d:
                    yield [(v,0),*sub]
                    break
def ref(k,d,n,B,choices):
    best=[1.,1.,1.]
    for chain in allchains(k,d,n,choices):
        mm=[q for _,q in chain[1:]]
        for N in range(mm[-1]+1,n+1):
            K=min([n]+[q for _,q in choices if q>=N])
            for j,W in enumerate((K,N)):
                S=math.log(2*n/N)
                for m,r in zip(mm,mm[1:]+[W]):
                    S+=((N-1)//m)*math.log(2+2*math.sqrt(r/mm[0]))
                if S<=B:
                    z=math.sqrt(N/mm[0])
                    best[j]=max(best[j],z)
                    if j==0:best[2]=max(best[2],z/(1+len(chain)))
    return best
def pages():
    samples=[]
    for n in (32,64,128,256,512):
        for j in [2,3,4]:
            for m in [2,4,8,16]:
                for cost in [1,12,25,54,64,87,160,240,512]:
                    samples.append([6,5,n,cost,[[2,1],[j,m]]])
    ct['ui_grid']=len(samples)
    for k in range(4,13):
        for d in range((k+3)//2,k):
            for _ in range(12):
                n=rng.randrange(8,40)
                pairs=sorted({(rng.randrange(k),rng.randrange(1,n)) for j in range(10)})
                samples.append([k,d,n,rng.randrange(1,110),[list(t) for t in pairs]])
    js=(base/'calculator.html').read_text('utf8').split('<script>')[1].split('// UI')[0]+"""
const data=JSON.parse(require('fs').readFileSync(0,'utf8'));
console.log(JSON.stringify([rows.map(finite),data.map(z=>frontier(...z))]));
"""
    p=subprocess.run(['node','-e',js],input=json.dumps(samples),capture_output=True,check=True,encoding='utf8')
    finite,actual=json.loads(p.stdout)
    ex=json.loads((base/'finite_test-results.json').read_bytes())['tests']
    for x,y in zip(finite,ex,strict=True):
        for name in ['t','H','E']:
            check('web_values',abs(x[name]/float(F(y[name]))-1))
        assert float(y['ratio_strictly_above']) < x['guarantee'] <= min(x['dim'],x['signal'])
        ct['finite_web']+=1
    for z,p in zip(samples,actual,strict=True):
        a,b,c=p['phi']['number'],p['psi']['number'],p['best']['lower']
        r=ref(*z)
        check("frontier_dp",max(abs(x-y) for x,y in zip([a,b,c],r)))
        k,d,n,B,ms=z
        A=1+math.log(n/min(q for i,q in ms))/math.log(math.e+B)
        assert 1<=a<=b<=16*math.sqrt(A)*a and c>=a/(1+k//(k-d+1))
        if a<b:ct['terminal_strict']+=1
        if p['phi'].get('K',n)<n:ct['rank_kill']+=1
        ct['layouts']+=1

def blocks():
    # Exact inverse-shift comparison and truncated residual on non-divisible sizes.
    for N in [5,7,9,11,13,17]:
        for m in range(2,N):
            lengths=[N//m+int(i<N%m) for i in range(m)]
            x=1+math.sqrt(2.5)
            rho=2*x
            q=np.asarray([rho**j for l in lengths for j in range(1-l,1)])
            assert len(q)==N
            t=rho**(1-max(lengths))
            check('block_contraction',max(t/q)-1)
            S=np.eye(N,k=1)
            H=np.eye(N)-0.5*S*q[None,:]/q[:,None]
            keep=np.ones(N,dtype=bool)
            keep[np.cumsum([0]+lengths[:-1])]=False
            check('block_spread',x-1-np.linalg.svd(H[:,keep],compute_uv=False)[-1])
            singular=np.linalg.svd(np.linalg.inv(H),compute_uv=False)
            check('block_tail',np.linalg.norm(singular[m:])-math.sqrt(N)/(x-1))
            if N%m:ct['uneven']+=1
            ct['blocks']+=1
def main():
    if not __debug__:raise RuntimeError("Assertions required")
    strong();scalar();pages();blocks()
    return dict(status='pass',seed=seed,tolerance=1e-8,counts=ct,max_absolute_or_excess=err)
if __name__=='__main__':print(json.dumps(main(),indent=2))
