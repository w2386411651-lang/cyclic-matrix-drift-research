"""Checks of the full linked estimates and the actual offline calculator."""
import json,math,subprocess,re
from collections import Counter
from decimal import Decimal as Dec, getcontext
from pathlib import Path
from fractions import Fraction as F
import numpy as np
getcontext().prec=70
seed=123051
rng=np.random.default_rng(seed)
counts=Counter()
errors={}
tol=1.e-8
def check(name,a,b=0.,equal=False):
    u=np.asarray(a)-np.asarray(b)
    er=float(np.max(abs(u)) if equal else max(0,np.max(u)))
    assert np.all(np.isfinite(u)) and er<=tol,(name,er)
    errors[name]=max(errors.get(name,0.),er)
    counts['comparisons']+=1

def circuits(k,d):
    # Also handles parallel arcs at d=1.
    all_c=[]
    def visit(vs,arcs,length):
        i=vs[-1]
        for l,obs in ((1,False),(d,True)):
            dest=(i+l)%k
            path=arcs+([i] if obs else [])
            if dest==vs[0]: all_c.append((vs,path,(length+l)//k))
            elif dest>vs[0] and dest not in vs:visit(vs+[dest],path,length+l)
    for i in range(k):visit([i],[],0)
    return all_c
def product(seq):
    X=seq[0]
    for Y in seq[1:]:X=X@Y
    return X
def sv(X):return np.linalg.svd(X,compute_uv=False)
def frame(m,cplx):
    M=rng.normal(size=(m,m))
    if cplx:M=M+1j*rng.normal(size=(m,m))
    return np.linalg.qr(M)[0]
def balanced(T,t,k):
    # QR avoids forming a Gram matrix with squared condition number.
    P=[np.eye(len(T))]
    for j in range(1,k):P.append(P[-1]@(T/t))
    _,R=np.linalg.qr(np.vstack(P))
    X=R@T@np.linalg.inv(R)
    U,s,Vh=np.linalg.svd(X)
    h=s>math.sqrt(2)*t
    high=(U*(s*h))@Vh
    return np.trace(high),int(sum(h)),R,X
for k in range(2,10):
    for d in range(1,(k+1)//2+1):
        cy=circuits(k,d)
        for mtype in range(3):
            counts['matrix_rings']+=1
            n=4
            shape=[n+(i%3 if mtype==2 else 0) for i in range(k)]
            A=[]
            for i,a in enumerate(shape):
                b=shape[(i+1)%k]
                vals=rng.uniform(.73,.999,min(a,b))
                if mtype==0:vals=1-(1-vals)*.45
                X=(frame(a,mtype==1)[:,:len(vals)]*vals)@frame(b,mtype==1).conj().T[:len(vals)]
                A.append(X)
            twice=A+A
            T=[product(twice[i:i+k]) for i in range(k)]
            P=[product(twice[i:i+d]) for i in range(k)]
            spec=np.stack([sv(Y)[:n] for Y in P])
            trace=np.trace(T[0])
            check('trace_rotation',[np.trace(Y) for Y in T],trace,True)
            z=np.sort(np.abs(np.linalg.eigvals(T[0])))[::-1][:n]
            costs=np.stack([np.prod(spec[arcs],axis=0)**(1/w) for vs,arcs,w in cy])
            check('log_prefix',np.cumprod(z),np.cumprod(costs,axis=1))
            low=[i for i,(vs,path,w) in enumerate(cy) if len(path)<2*w]
            high=[i for i in range(len(cy)) if i not in low]
            v=costs[low].min(axis=0)
            if high:low.append(min(high,key=lambda i:np.minimum(v,costs[i]).sum()))
            dmin=costs[low].min(axis=0)
            check('L16',abs(trace),100*k**4*dmin.sum())
            last=None
            a=1+1/k
            for power in range(1,-16,-1):
                t=a**power
                if t<.25:break
                counts['scales']+=1
                rank=int((dmin>t).sum())
                active=[i for i in low if (costs[i]>t).sum()==rank]
                ci=active[int(rng.integers(len(active)))]
                vs,path,w=cy[ci]
                datum={}
                for i in vs:
                    f,r,R,X=balanced(T[i],t,k)
                    datum[i]=(f,r,R,X)
                    check('cut_rank',r,k*rank)
                    check('residual_trace',abs(trace-f),math.sqrt(2)*t*n)
                    check('power_rank',sv(np.linalg.matrix_power(T[i],w))[k*rank:],np.array([t**w])) if k*rank<len(T[i]) else None
                u=vs[0]
                f=datum[u][0]
                for vtx in vs[1:]:
                    counts['switch_pairs']+=1
                    check('L19',abs(f-datum[vtx][0]),8*k**3*rank*t)
                if last:
                    oi,od,of=last
                    counts['joins']+=1
                    counts['different_circuits']+=int(ci!=oi)
                    q=min(set(vs)&set(cy[oi][0]))
                    check('L22',abs(f-of),50*k**3*rank*t)
                    J=datum[q][2]@np.linalg.inv(od[q][2])
                    check('metric',np.linalg.cond(J),a**(k-1))
                    check('at_shared_vertex',abs(datum[q][0]-od[q][0]),18*k*rank*t)
                last=(ci,datum,f)

# Test the shipped page's code in Node, including controls and graph content.
html=Path(__file__).with_name('calculator.html').read_text('utf8')
js=html.split('<script>')[1].split('</script>')[0]
ids=re.findall(r' id="(\w+)"',html)
stub="""
const make=v=>({value:v,addEventListener(e,f){this[e]=f},setAttribute(){}})
const inputs={},btns=[1,2,3,4].map(make)
for(let id of process.argv[1].split(',')) inputs[id]=make(({n:4,d:25,x:9,r:10})[id]||0)
const document={getElementById:id=>inputs[id],querySelectorAll:q=>btns}
"""
tests="""
let dims=[]
for(let btn of btns){btn.click();dims.push([num("n"),num("d"),num("x")])}
for(let n of [2,3,4,5,10,15,16,73,99,128,255,256])for(let d of [1,4,15,25,49,50])
for(let x of [4,7,9,41,120,1001,1601,2000])dims.push([n,d,x])
let data=[]
for(let [n,d,x] of dims){
 inputs.n.value=n;inputs.d.value=d;inputs.x.value=x;inputs.x.input()
 if(/NaN|undefined|Infinity/.test(inputs.plot.innerHTML))throw Error('plot')
 data.push([n,d,x,calc(n,d,x),parseFloat(inputs.best.textContent)])
}
let limits=[]
for(let r=4;r<=100;r++){inputs.r.value=r;inputs.r.input();limits.push([r,cost(r),inputs.result.innerHTML])}
console.log(JSON.stringify([data,limits]))
"""
run=subprocess.run(['node','-e',stub+js+tests,','.join(ids)],capture_output=True,encoding='utf8')
if run.returncode:raise RuntimeError(run.stderr[-960:])
rows,limits=json.loads(run.stdout)
assert [r[0] for r in rows[:4]]==[4,16,64,256]
for n,d,x,jsval,shown in rows:
    counts['settings']+=1
    h=Dec(100-d)/100
    root=Dec(n).sqrt()
    lb=max(Dec(1),n*h/(root+Dec(n-1)*h/(x-1)))
    target=(Dec(n)*h).log10()+(n-1)*(Dec(d)/(100*x)).log10()
    check('log_trace',jsval['log'],float(target),True)
    check('ratio',jsval['ratio'],float(lb),True)
    assert round(shown*10000)==int(lb*10000)
    counts['below_double']+=int(target< -324)
for r,reported,txt in limits:
    a=((r*r-3)*Dec(r).ln()-1)/Dec(10).ln()
    check('log_cost',float(a),reported,True)
    assert '−'+str(int(a))+'<' in txt
    counts['costs']+=1
assert F(3,36**3)==F(1,15552) and F(3,1)/(2+F(9,32))==F(96,73)
# Explicit rational n=4 ring, using noncommuting factors.
I=np.eye(4,dtype=int).astype(object)*F(1)
Q=np.diag([F(1,36**i) for i in (3,2,1,0)])
C=np.diag([F(1,36**i) for i in range(4)])
J=lambda x:np.array([[F(x)**(j-i) if j>=i else F(0) for j in range(4)] for i in range(4)],dtype=object)
A=[Q,I,I,C,F(3,4)*J(F(1,4)),I]
assert np.trace(product(A))==F(1,15552)
assert np.array_equal(product(A[:4]),I*F(1,36**3))
assert np.array_equal(product((A+A)[3:7]),J(9)*F(3,4*36**3))
counts['small_rational_example']=1
print(json.dumps(dict(status='pass',seed=seed,counts=dict(counts),tolerance=tol,max_absolute_or_excess=errors),indent=2,sort_keys=True))
