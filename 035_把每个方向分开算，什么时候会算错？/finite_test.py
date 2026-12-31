"""Local checks of the two-dimensional extremum and the actual offline page."""
from pathlib import Path
from collections import Counter
import math, json, subprocess
import numpy as np
tol=1e-8
seed=6123031
rng=np.random.default_rng(seed)
counts=Counter()
errors={}
def ck(label,x,y=0,upper=False):
    a=np.asarray(x)-np.asarray(y)
    value=float(max(0,np.max(a)) if upper else np.max(abs(a)))
    assert np.all(np.isfinite(a)) and value<tol, (label,x,y)
    errors[label]=max(value,errors.get(label,0.))
    counts['comparisons']+=1
def sv(M):
    return np.linalg.svd(M,compute_uv=False)
def delta(M):
    a,b=sv(M)
    return a-b
def prod(M):
    P=np.eye(2)
    for m in M:P=P@m
    return P
def windows(M):
    k=len(M)
    return [prod((M+M)[i:i+k-2]) for i in range(k)]
# Use the complete in-page functions. The tiny stand-in only models fields,
# attributes and events. It does not validate browser layout.
html=Path(__file__).with_name("calculator.html").read_text("utf8")
assert html.count("<script>")==1 and "src=" not in html
js=html.split('<script>')[1].split('</script>')[0]
driver="""
const mock=v=>({value:v,textContent:v,setAttribute(){},addEventListener(name,fn){this[name]=fn}})
const els={},btns=['3','5','10','20'].map(mock)
for(const id of process.argv[2].split(',')) els[id]=mock(({k:6,b:2,H:3,n:256,m:1})[id]||'')
const document={getElementById:id=>els[id],querySelectorAll:q=>q==='button'?btns:['b','H','k','n','m'].map(id=>els[id])}
"""
test="""
const tests=JSON.parse(process.argv[1])
for(let btn of btns){btn.click();if(+els.H.value!==+btn.textContent)throw Error('preset')}
const results=[]
for(let [k,H,b] of tests){
 els.k.value=k;els.H.value=H;els.b.value=b;els.H.input()
 if(!els.audit.textContent.includes('十亿') || /NaN|Infinity/.test(els.plot.innerHTML) ||
   els.rows.innerHTML.split('<tr').length!==k+1)throw Error('screen audit')
 results.push({...example(k,H,b),values:[+els.best.textContent,+els.diff.textContent,+els.diag.textContent]})
}
let ratios=[]
for(let n of [16,64,256,4096])for(let m of [1,2,4,8,16]){
 els.n.value=n;els.m.value=m;els.n.input()
 ratios.push([n,m,parseFloat(els.ratio.textContent)])
}
console.log(JSON.stringify([results,ratios]))
"""
import re
ids=','.join(re.findall(r' id="([a-zA-Z]+)"',html))
cases=[(k,H,b) for k in range(6,31,2) for H in (3,3.1,5,10,19.9,20) for b in (1.05,1.25,1.6,2)]
out=subprocess.run(['node','-e',driver+js+test,json.dumps(cases,separators=(',',':')),ids],
                   capture_output=True,encoding='utf8')
if out.returncode:raise RuntimeError(out.stderr[-800:])
runs,ratios=json.loads(out.stdout)
for n,m,v in ratios:
    ck('ratio_display',v,round((n/m)**0.25,5))
    counts['ratios']+=1
for (k,H,b),run in zip(cases,runs,strict=True):
    counts['constructed']+=1
    w=k//2-1
    q=b-1/b
    # Bisection of the special segment condition via numerical singular values.
    D=np.diag([1/H,H])
    def rot(t):
        c,s=math.cos(t),math.sin(t)
        return np.array([[c,-s],[s,c]])
    l,r=0.,math.pi/(2*w)
    for _ in range(53):
        m=(l+r)/2
        if sv(np.linalg.solve(D,rot(w*m)@D))[0]<b:l=m
        else:r=m
    t=(l+r)/2
    top=2*math.cos(t)
    ck('angle',t,run['t'])
    ck('top',top,run['top'])
    ck('gap',2-top,run['gap'])
    ck('display',run['values'],[top,2-top,1+b**(-1/w)])
    A=[np.reshape(x,(2,2)) for x in run['A']]
    ck('T',prod(A),rot(t))
    ck('abs_trace',abs(np.trace(prod(A))),run['actual'])
    X=windows(A)
    h=b**(-1/w)
    G=[np.diag([1.,1 if i%2==0 else h**(i//2)]) for i in range(k)]+[np.diag([1.,h])]
    B=[np.linalg.solve(G[i],G[i+1]) for i in range(k)]
    ck('diagonal',np.trace(prod(B)),run['diag'])
    for i,Y in enumerate(windows(B)):
        target=[b,1/b] if i==1 else [1.,1.]
        ck('Bnorm',sv(B[i])[0],H,True)
        ck('Bwindow',sv(Y),target,True)
        ck('Anorm',sv(A[i])[0],H)
        ck('window_target',sv(X[i]),target)
        ck('window_recomputed',run['rows'][i],[*sv(X[i]),sv(A[i])[0]])
        counts['windows']+=1
    for j in [0,1]:
        ck('closure',prod([X[(j-2*i)%k] for i in range(w+1)]),
           np.linalg.matrix_power(prod(A[j:]+A[:j]),w))
    a=math.cos(w*t)
    ck('equal_Cy14',np.trace(np.linalg.matrix_power(prod(A),w))/2,a)
    ck('equal_Cy15',q*q,(H*H-H**-2)**2*(1-a*a))
# Test the separate upper-bound steps on complex contractions near the cap.
# These T matrices do not need to meet the special-window constraint.
for w in (2,3,4,5,13,20,50,100):
    for j in range(50):
        b=rng.uniform(1.15,2)
        H=rng.uniform(3,5)
        q=b-1/b
        C=(H**2-H**-2)**2
        alpha=math.asin(q/math.sqrt(C))
        a=math.cos(alpha)
        theta=alpha/w
        phi=rng.uniform(0,0.6)*theta if j%5 else 0.
        chi=rng.uniform(-math.pi,math.pi)
        r1,r2=1-rng.uniform(.05,.21,2)*(theta**2)
        if j%5==0:r2=r1
        c=math.sqrt((1-r1*r1)*(1-r2*r2))*rng.random()*np.exp(1j*chi)
        T=np.array([[r1*np.exp(1j*(chi+phi)),c],[0,r2*np.exp(1j*(chi-phi))]])
        U=np.linalg.qr(rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)))[0]
        T=U@T@U.conj().T
        X=np.linalg.matrix_power(T,w)
        z=abs(np.trace(T))
        u=abs(np.linalg.det(T))
        v=1-u
        ck('hypotheses',[2*math.cos(theta),sv(X)[0]],[z,1],True)
        ck('Cy14',a+.2*w*w*v,.5*abs(np.trace(X)),True)
        ck('power_delta',w*u**(w-1)*a*delta(T),delta(X),True)
        ck('delta_sharp',delta(T),1.04*v,True)
        ck('Tnorm',sv(T)[0],1/u,True)
        kappa=H**2/u**2
        S=np.diag([kappa,1])
        Y=np.linalg.solve(S,X@S)
        ck('similarity',delta(Y)**2,delta(X)**2+(kappa-1/kappa)**2*abs(X[1,0])**2+
           (1-kappa**-2)*(abs(X[1,0])**2-abs(X[0,1])**2))
        upper=2*(1-u**w)+(kappa-1/kappa)**2*(1-(a+.2*w*w*v)**2)
        ck('Cy15_right',delta(Y)**2,upper,True)
        ck('Cy15_separation',upper,(b*u**w-1/b)**2,True)
        ck('condition',(kappa-1/kappa)**2/C,1+6*v,True)
        counts['complex']+=1
        counts['repeated_eigenvalues']+=int(j%5==0)
for w in [2,3,4,10,50]:
    for b in [1.05,1.5,2.]:
        H=1000
        q=b-1/b
        gap=4*math.sin(math.asin(q/(H**2-H**-2))/(2*w))**2
        ck('leading_term',gap*H**4,(q/w)**2)
        counts['limit_probes']+=1
# Exact arithmetic for the separate, small Frobenius-budget example (ch. 06).
from fractions import Fraction as F
I=np.array([[F(1),F(0)],[F(0),F(1)]],dtype=object)
T=I.copy()
T[0,1]=F(1,4)
R=I.copy()
R[0,0],R[1,1]=F(1,8),F(8)
G=[I,R,I,T@R,I,T@T@R,T]
def invert(M):
    (a,b),(c,d)=M
    assert a*d-b*c==1
    return np.array([[d,-b],[-c,a]],dtype=object)
A=[invert(G[i])@G[i+1] for i in range(6)]
def fm(mats):
    result=I
    for M in mats:result=result@M
    return result
def norm2(M):return (M*M).sum()
J=I.copy()
J[0,1]=F(32)
assert np.array_equal(fm(A),T) and np.trace(T)==2 and norm2(T)==F(33,16)
assert max(map(norm2,A))==80+F(1,64)<81
for i,P in enumerate([I,J,T,I,T,I]):
    assert np.array_equal(fm((A+A)[i:i+4]),P)
    counts["small_exact_segments"]+=1
assert 2*F(1,32)==F(1,4)**2 and F(33,16)**2*2<F(171,100)**4
assert (F(1,4)+F(171,100))*F(102,100)<2
counts["small_exact_bounds"]+=1
print(json.dumps(dict(status="pass",counts=dict(counts),seed=seed,tolerance=tol,
    max_absolute_or_excess=errors),indent=2,sort_keys=True))
