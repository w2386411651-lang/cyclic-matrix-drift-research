"""Check arithmetic classification and actual demo functions. Python 3.12, Node.js."""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from math import gcd
import json, subprocess

def direct(k,d,counts):
    """Search simple cycles by increasing minimum vertex. For triples each length <= k//3
    is not assumed. Check complete adjacency including unequal winding or length."""
    rows=[]
    def walk(v,mask,p):
        for u,add in (((v+d)%k,1),((v+1)%k,0)):
            if u==begin and p+add:
                s=mask.bit_count()-p-add
                assert (d*(p+add)+s)%k==0
                w=(d*(p+add)+s)//k
                rows.append((mask,(p+add,p+add-w)))
            if u>begin and not (mask>>u)&1:
                walk(u,mask|(1<<u),p+add)
    for begin in range(k):
        walk(begin,1<<begin,0)
    counts['direct_graphs']+=1
    counts['direct_cycles']+=len(rows)
    adj=[0]*len(rows)
    feasible=set()
    for i,(m,sig) in enumerate(rows):
        for j in range(i):
            if m&rows[j][0]:continue
            assert rows[j][1]==sig
            adj[i]|=1<<j
            common=adj[i]&adj[j]
            if common:
                counts['direct_triples']+=common.bit_count()
                if sig[1]>0:
                    feasible.add(sig)
                    counts['multisegment_triples']+=common.bit_count()
    return feasible

def winding(k,d):
    # Use the forward winding, without floor division or the height construction.
    out={}
    for p in range(2,k//3+1):
        for w in range(1,p):
            s=k*w-d*p
            if s>=0 and 3*(s+p)<=k and gcd(w,p)==1:
                out[p,p-w]=F(4*w-2*p,w)
    return out

def main():
    assert __debug__
    counts=Counter()
    pts=[(k,d) for k in range(4,81) for d in range(1,k) if 2*d>=k+2]
    page=Path(__file__).with_name('calculator.html').read_text('utf8')
    pure=page.split('<script>')[1].split('// UI')[0]
    runner=pure+"""
const data=JSON.parse(require('fs').readFileSync(0,'utf8'));
console.log(JSON.stringify([data.map(z=>[classify(...z),catalog(...z)]),
 Array.from({length:40},(_,i)=>gap(i+1))]));
"""
    proc=subprocess.run(['node','-e',runner],input=json.dumps(pts),capture_output=True,encoding='utf8',check=True)
    rows,slider=json.loads(proc.stdout)
    assert len(rows)==len(pts) and len(slider)==40
    beta={}
    for (k,d),(row,catalog) in zip(pts,rows):
        types=winding(k,d)
        if k<=17:assert direct(k,d,counts)==set(types),(k,d)
        assert {(c['p'],c['t']) for c in catalog}==set(types)
        expected=max([F(1),*types.values()])
        assert row['num']==expected.numerator and row['den']==expected.denominator
        beta[k,d]=expected
        counts['parameter_pairs']+=1
        counts['visible_pairs']+=int(k<=30)
        counts['beyond_one']+=int(expected>1)
        counts['feasible_types']+=len(types)
        used=set()
        assert len(row['list'])==(3 if types else 2)
        if types:
            c=row['type']
            assert types[c['p'],c['t']]==max(types.values())
            assert c['s']==c['w']*k-c['p']*d and c['w']==c['p']-c['t']
        for path in row['list']:
            counts['paths']+=1
            p=sum(obs for v,obs in path)
            if types:
                assert p==c['p'] and len(path)==p+c['s']==c['L']
                origins={v for v,obs in path if obs}
                for i in range(k):
                    assert origins.intersection((i+j)%k for j in range(k-d))
                    counts['windows']+=1
            else:assert p==1 and len(path)==1+k-d
            for j,(v,obs) in enumerate(path):
                assert v not in used and 0<=v<k
                used.add(v)
                assert (v+(d if obs else 1))%k==path[(j+1)%len(path)][0]
                counts['arcs']+=1
    assert [pt for pt,t in beta.items() if t>1 and pt[0]<=12]==[(12,9)]
    cases=[(9,6),(12,9),(14,9),(15,11),(15,12),(18,15)]
    assert [beta[z] for z in cases]==[1,F(4,3),1,F(4,3),F(3,2),F(8,5)]
    for q,v in enumerate(slider,1):
        assert v['logM']==6*q and v['logN']==12*q and v['power']==2**q
        assert v['lower']==(1000*2**q//21)/1000
        counts['slider_points']+=1
    print(json.dumps(dict(status='pass',counts=dict(counts),tolerance=1e-8,
          max_absolute_or_excess=dict(integer_checks=0),first=[12,9],
          examples=[[k,d,str(beta[k,d])] for k,d in cases],
          scope='Direct search through k=17. Exact arithmetic comparison through k=80. No asymptotic proof.'),indent=2))
if __name__=='__main__':main()
