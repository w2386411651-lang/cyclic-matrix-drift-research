"""Stress-test the asymptotic construction and the actual-rank pooling in F10–F11."""
from decimal import Decimal as D,localcontext,ROUND_CEILING
from fractions import Fraction as F
from collections import Counter
import json,random,math

seed=300126
rng=random.Random(seed)
counts=Counter()
err={'stationary':0.}
def check(k,x):
    assert math.isfinite(x) and x<1e-8,(k,x)
    err[k]=max(err[k],float(x))

def asym():
    data=[]
    with localcontext() as c:
        c.prec=100
        half=D(1)/2
        for e in (1,2,3,4,5,8,10,12,16,20,30,40):
            s=D(10)**e
            L=s.ln()
            delta=(half/L).sqrt()
            r=int((s*s/(1-half/L)**3).to_integral_value(rounding=ROUND_CEILING))
            x=1+2*L*s
            R=1/(1/(D(r)*(1-delta**2)).sqrt()+1/(x-1))
            cost=(r-1)*(x/delta).ln()-(1-delta).ln()
            assert R>=s and r>=2
            scaled=cost/(s*s)
            expansion=L+3*half*(L.ln()+1+D(2).ln())
            data.append(dict(power=e,block=r,guaranteed_ratio=str(round(R,8)),
                       scaled_cost=str(round(scaled,10)),three_terms=str(round(expansion,10))))
            counts['large_blocks']+=1
    return data

def pooled():
    # Use squares of input singular values of the form (base**p).
    # The geometric mean supplies can then be represented by rational numbers.
    for _ in range(200):
        n=rng.randrange(4,15)
        p=rng.randrange(2,6)
        a=[sorted([F(rng.randrange(1,10),10) for j in range(n)],reverse=True) for i in range(p)]
        measured=[sorted(set([0]+[rng.randrange(n) for j in range(rng.randrange(1,4))])) for i in range(p)]
        cuts=sorted({n}.union(*measured))
        left=[math.prod(row[j] for row in a) for j in range(n)]
        powers=[[v**p for v in row] for row in a]
        target=[F(0) for j in range(n)]
        # Generate descending demands by occasionally pooling the next block to its left.
        for lo,hi in zip(cuts,cuts[1:]):
            x=sum(left[lo:hi])/ (hi-lo)
            for j in range(lo,hi):target[j]=x
        for j in range(1,n):
            t=target[j]/4
            target[j]-=t
            target[j-1]+=t
        target.sort(reverse=True)
        for lo in cuts:assert sum(target[lo:])<=sum(left[lo:])
        paid=[[F(0) for _ in range(n)] for i in range(p)]
        budget=left[:]
        for lo,hi in reversed(list(zip(cuts,cuts[1:]))):
            for j in range(hi-1,lo-1,-1):
                need=target[j]
                for l in range(lo,n):
                    flow=min(need,budget[l])
                    if flow and j>l:counts['within_block_right']+=1
                    budget[l]-=flow
                    need-=flow
                    for i in range(p):paid[i][j]+=powers[i][l]*flow/left[l]
                    if need==0:break
                assert need==0
                assert math.prod(row[j] for row in paid)>=target[j]**p
                counts['holder_columns']+=1
        for i,ranks in enumerate(measured):
            for r in ranks:
                assert sum(paid[i][r:])<=sum(powers[i][r:])
                counts['rank_inequalities']+=1
        counts['pooled_cases']+=1

def constants():
    for k in range(4,44):
        eps=1/(256*k*k)
        for L in (math.log(55),5,10,50,100,400,1000,10000,1e6):
            assert eps*(17+2*(1+L)*math.exp(-2*L/k))<1
            assert k*k*eps*(17+(1+4*L)*math.exp(-L/2)+2)<1
            assert 16*(math.log(4)+L)/(L-1)<32 and 32*k*eps<3/8
            counts['shift_coefficients']+=1
        for s in [4,10,100,1e6,1e15]:
            L=math.log(s)
            r=math.ceil(s*s/(1-.5/L)**3)
            check('stationary',s*(1/math.sqrt(r*(1-.5/L))+1/(2*L*s))-1)
            counts['rounding']+=1
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    data=asym()
    pooled()
    constants()
    print(json.dumps(dict(status='pass',counts=counts,seed=seed,tolerance=1e-8,
        max_absolute_or_excess=err,costs=data),indent=2))