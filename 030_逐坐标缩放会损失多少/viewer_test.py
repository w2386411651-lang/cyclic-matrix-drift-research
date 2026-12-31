"""Cross-check the offline calculator, general weights and two high-signal limits."""
import json, subprocess, math, itertools
from collections import Counter
from decimal import Decimal as D, localcontext
from pathlib import Path
from fractions import Fraction as F

root=Path(__file__).resolve().parent
ct=Counter()
err={}
def check(key,value):
    assert math.isfinite(value) and value<=1e-8,(key,value)
    err[key]=max(err.get(key,0.),float(value))

def other(L,weights):
    # Optimize by function comparisons only in z=exp(-2S). Allow a larger
    # interval than the construction needs: the upper envelope decreases
    # beyond the permitted endpoint. Avoid any derivative or stopping test.
    m=len(weights)
    parts=[math.expm1(2*L*w) for w in weights]
    def value(z):
        k=math.prod(min(1.,p+z) for p in parts)
        return math.sqrt(2-z)+min(math.sqrt(z),(math.exp(-2*L)*z*k)**(.5/m))
    lo,hi=math.exp(-2*L),1.
    for _ in range(90):
        a=(2*lo+hi)/3
        b=(lo+2*hi)/3
        if value(a)>value(b):hi=b
        else:lo=a
    diff=min(abs(1-sum(c)) for j in range(m//2+1) for c in itertools.combinations(weights,j))
    return max(value((lo+hi)/2),1+math.exp(-L*diff/m))

def main():
    assert __debug__
    code=(root/'calculator.html').read_text('utf8').split('<script>')[1].split('// UI')[0]
    strengths=[.02,.06,.1,.15,.25,.5,.75,1.,1.2,2.,3.,4.,5.]
    code+='\nconst sample='+json.dumps(strengths)+""";
console.log(JSON.stringify([rows.map(row=>bestPair(...row)), sample.map(L=>[
  worst(L), Array.from({length:81},(_,i)=>one(L,i/240))])]))
"""
    res=subprocess.run(['node','-e',code],capture_output=True,check=True,encoding='utf8')
    pairs,series=json.loads(res.stdout)
    reference=json.loads((root/'pair_test-results.json').read_bytes())['examples']
    assert len(series)==len(strengths) and len(pairs)==len(reference)==4
    for a,b in zip(pairs,reference):
        for name in ('V','D','p','loss'):
            target=b['R']-1 if name=='loss' else b['q' if name=='p' else name]
            check('pair_vs_certificate',abs(a[name]-target))
        ct['pair_rows']+=1
    examples=[]
    for L,(p,points) in zip(strengths,series):
        assert len(points)==81
        last=0
        for v in points+[p]:
            w=v['w']
            assert 0<=w<=1/3
            score=other(L,[1-w,1-w,2*w])
            check('different_variable',abs(2/score-1-v['loss']))
            check('D',abs(score*math.exp(-L)-v['D']))
            check('peak',v['loss']-p['loss'])
            if v is not p:
                check('monotone_second_branch',last-v['same'])
                last=v['same']
            ct['interactive']+=1
        assert points[0]['loss']<1e-12
        # Extra weights with m>3. Each tuple is an unordered integer partition
        # of 12 with parts between 1 and 6. This is a finite challenge only.
        for m in range(3,8):
            for parts in itertools.combinations_with_replacement(range(1,7),m):
                if sum(parts)!=12:continue
                z=other(L,[i/6 for i in parts])
                check('longer_layout',2/z-1-p['loss'])
                ct['extra_layouts']+=1
        examples.append(dict(L=L,peak=p,thirds=points[-1]))
    limits=[]
    with localcontext() as ctx:
        ctx.prec=110
        for j in [3,4,5,6,7,8,10,12]:
            h=D(10)**(-j)
            L=h
            # The exact two leading branches of the small-L solution at Delta=3L^2.
            q=(-L).exp()
            delta=3*L*L
            z=(q*q+(q**4+4*q*q*((4*delta).exp()-1)).sqrt())/2
            assert (4*delta).exp()-1+z<1
            ratio=2/max(1+(-delta/3).exp(),(2-z).sqrt()+z.sqrt())
            coeff=(ratio-1)/L**2
            assert abs(coeff-D('.5')) < 10*L
            c=1-h
            t=2*c*(c*c-(3*h*h/c)**2).sqrt()
            S=(t*t+64*h**4).sqrt()
            top=(S+(S*S-4*(1-2*h)**2).sqrt())/2
            diag=S-top+(top*top-48*h**4).sqrt()
            cost=-(t/2).ln()
            quart=(t/diag-1)/cost**4
            assert abs(quart-D('.25')) < 10*h
            limits.append(dict(power=j,two=float(coeff),four=float(quart)))
            ct['decimal_pairs']+=1
    print(json.dumps(dict(status='pass',counts=ct,tolerance=1e-8,
        max_absolute_or_excess=err,examples=examples,coefficients=limits,
        scope='Floating checks of the delivery code, finite challenges and decimal witnesses.'),indent=2))
if __name__=='__main__':main()
