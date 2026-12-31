"""Independent finite checks for (H2), (H10), (H21), (H23), (H30) and the offline demo."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, permutations, product
from pathlib import Path
import json, math, random, subprocess
import numpy as np

seed=20261230
rng=np.random.default_rng(seed)
rs=random.Random(seed)
ct=Counter()
excess={}
def le(key,a,b):
    value=float(np.max(np.asarray(a)-np.asarray(b)))
    assert math.isfinite(value) and value<=1e-8,(key,value)
    excess[key]=max(excess.get(key,0.),value)
def exact():
    n=2**40
    E=11*(n-1)+28*(n//64-1)
    lower=F(15,16)/(1+F(15,16)*(F(8,127)+F(2**20,2**24-1)))
    assert 2**11==128*16 and 2**28==2**24*16
    assert E<12*n-1 and 2*F(15,16)>1
    assert lower>F(5,6) and F(5,6)*2**20>873813>2**19
    assert (F(25,36)*n-3)*19-2>13*n
    ct['rational_H10']=1
    return dict(n=n,exponent=E,coefficient=str(lower),guaranteed_ratio=str(lower*2**20))
def disjoint(k,d,ii):
    # Geometric alternative: successive cyclic spacings strictly exceed k-d.
    return all((j-i)%k>k-d for i,j in permutations(ii,2))
def reference(k,d,m):
    opt,kap=1,1
    ranks=[0,1,64,256]
    for size in range(2,min(k//(k-d+1),4)+1):
        for ii in combinations(range(k),size):
            if not disjoint(k,d,ii):continue
            for aa in permutations(range(4),size):
                if 0 not in aa:continue  # relabel one segment zero if necessary
                if all(a==0 or m[i]&(1<<(a-1)) for i,a in zip(ii,aa)):
                    opt=size
                    if size==3:
                        x,y=sorted(ranks[a] for a in aa if a)
                        kap=max(kap,y//x)
    return opt,kap
def demo():
    html=Path(__file__).with_name('calculator.html').read_text(encoding='utf8')
    js=html.split('<script>')[1].split('// UI')[0]+"""
const data=JSON.parse(require('fs').readFileSync(0,'utf8'));
const run=o=>[solve(...o),ratio(...o)];
console.log(JSON.stringify([presets.map(run),data.map(run)]));
"""
    samples=[(6,5,list(m)) for m in product(range(4),repeat=6)]
    ct["full_6x5_two_rank"]=len(samples)
    for k in range(4,13):
        for d in range((k+3)//2,k):
            for _ in range(15):
                samples.append((k,d,[rs.randrange(8) for i in range(k)]))
            samples.extend([(k,d,[v]*k) for v in (0,1,4,7)])
    out=subprocess.run(['node','-e',js],input=json.dumps(samples),capture_output=True,check=True,encoding='utf8')
    defaults,result=json.loads(out.stdout)
    assert [(len(w),v) for w,(v,_) in defaults]==[(2,1),(3,64),(2,1),(4,256)]
    ct['presets']=len(defaults)
    for (k,d,m),(w,(v,p)) in zip(samples,result,strict=True):
        ids,labels=zip(*w)
        assert len(set(labels))==len(w) and disjoint(k,d,ids)
        assert all(a==0 or m[i]&(1<<(a-1)) for i,a in w)
        assert reference(k,d,m)==(len(w),v),(k,d,m,w,v)
        if v>1:
            i,a,j,b=p
            assert m[i]&(1<<(a-1)) and m[j]&(1<<(b-1))
            assert [0,1,64,256][b]==v*[0,1,64,256][a]
            assert any(disjoint(k,d,[i,j,l]) for l in range(k))
            ct['nontrivial_rank_pairs']+=1
        else:assert p==[]
        ct['layouts']+=1
def cycles(k,d):
    def visit(start,vv,oo,dist):
        v=vv[-1]
        for step in (1,d):
            nxt=(v+step)%k
            o=oo+([v] if step==d else [])
            if nxt==start and o:
                w=(dist+step)//k
                assert len(o)<2*w<=2*len(o)
                assert (w==len(o))==(len(o)==1)
                yield set(vv),o,w
            elif nxt>start and nxt not in vv:
                yield from visit(start,vv+[nxt],o,dist+step)
    for i in range(k):
        yield from visit(i,[i],[],0)
def matrix():
    def psi(t):return np.where(t>=0,1+2*t,np.exp(2*np.minimum(t,0)))
    for k in range(4,10):
        for d in range((k+3)//2,k):
            cs=list(cycles(k,d))
            ct["graphs"]+=1
            ct["simple_cycles"]+=len(cs)
            for typ in range(3):
                n=7
                dims=[n+(i%3 if typ==2 else 0) for i in range(k)]
                aa=[]
                for i,r in enumerate(dims):
                    shape=(r,dims[(i+1)%k])
                    m=rng.normal(size=shape)
                    if typ:m=m+1j*rng.normal(size=shape)
                    left,s,right=np.linalg.svd(m,full_matrices=False)
                    aa.append((left*np.linspace(1,.52,len(s)))@right)
                def seg(i,l):
                    a=np.eye(dims[i])
                    for j in range(i,i+l):a=a@aa[j%k]
                    return a
                z=np.log(np.sort(abs(np.linalg.eigvals(seg(0,k))))[::-1])
                a=np.array([np.log(np.linalg.svd(seg(i,d),compute_uv=False)[:n]) for i in range(k)])
                vals=[a[o].sum(axis=0)/w for vv,o,w in cs]
                ct["rings"]+=1
                if typ==2:ct["rectangular"]+=1
                x=np.array([-1.,1.,2.,4.,10.])[:,None]
                t=np.array([0.,.08,.35,2.,8.])[:,None]
                mid=psi(x+t+z).sum(1)
                le("H23_left",(1+2*t[:,0])*np.exp(2*np.minimum(0,x+z)).sum(1),mid)
                for l,j in combinations_with_replacement(range(len(cs)),2):
                    v,o,w=cs[l]
                    vv,oo,ww=cs[j]
                    if not v&vv:
                        assert (len(o)==1)==(len(oo)==1)
                        continue
                    K=max(len(o)*ww,len(oo)*w)
                    assert 1<=K<=k*k
                    s=np.minimum(vals[l],vals[j])
                    le('H21',z.cumsum(),np.repeat(s,K)[:n].cumsum())
                    le('H23_right',mid,K*psi(x+t+s).sum(1))
                    ct['intersecting_pairs_with_repetition']+=1
                    ct['psi_points']+=len(t)
def fixed():
    from decimal import Decimal as D,localcontext
    out=[]
    with localcontext() as c:
        c.prec=100
        for m,M in [(1,64),(3,11),(4,5),(71,113)]:
            for e in (8,20,48,80):
                B=D(10)**e
                delta=1/B.ln()
                x,y=B.ln(),1+B.sqrt()
                cost1,cost2=(x/delta).ln(),(y/delta).ln()
                p=math.lcm(m,M)
                n=int((B+(1-delta).ln())/(cost1/m+cost2/M)/p)*p
                r,s=n//m,n//M
                assert r>s>=2 and n==r*m==s*M
                assert (r-1)*cost1+(s-1)*cost2-(1-delta).ln()<=B
                bound=(1-delta)/(1/D(r).sqrt()+(1-delta)*(1/((x-1)*D(s).sqrt())+1/(y-1)))
                scaled=bound/(2*B*M/m/B.ln()).sqrt()
                assert 0<scaled<=1
                ct['fixed_rank_constructions']+=1
                out.append(dict(m=m,M=M,log10_B=e,n=n,scaled_lower=str(round(scaled,10))))
    return out
if __name__=='__main__':
    exact_case=exact()
    demo()
    matrix()
    sample=fixed()
    print(json.dumps(dict(seed=seed,status='pass',counts=ct,tolerance=1e-8,
        max_absolute_or_excess=excess,case=exact_case,fixed=sample),indent=2))
