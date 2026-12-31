"""Exact layout tests and 78-digit evaluation of lower certificates."""
from decimal import Decimal as D, localcontext
from collections import Counter
import json
cnt=Counter()
def layout(k,d):
    g=k-d
    def seg(i,l):return {(i+j)%k for j in range(l)}
    all_i=set(range(k))
    def verify(X):
        assert len(X)==d and any(seg(i,d)==X for i in X if (i-1)%k not in X)
    if 2*d<=k:
        I,J=seg(1-d,d),seg(1,d)
        assert not (I&J)
        both=[seg(0,d)]
        cnt["short"]+=1
    else:
        J,I=all_i-seg(1-g,g),all_i-seg(1,g)
        assert I|J==all_i and I&J==set(range(g+1,k-g+1))
        m=(2*d-k+g-1)//g
        holes=[seg(min(g+1+r*g,k-g),g) for r in range(m)]
        assert all(len(Z)==g and not ({0,1}&Z) for Z in holes)
        assert I&J<=set.union(*holes)
        both=[all_i-Z for Z in holes]
        cnt["long"]+=1
    assert I&{0,1}=={0} and J&{0,1}=={1}
    verify(I); verify(J)
    for W in both:
        verify(W); assert {0,1}<=W
    cnt["containing_both"]+=len(both)
    cnt["layouts"]+=1
    cnt["two_d_equals_k"]+=int(2*d==k)
    cnt["two_d_equals_k_plus_one"]+=int(2*d==k+1)
    return len(both)
def branch(C,t):
    s=1-t
    L=(1-t*t)*(1-s*s)**2
    mu=((4*s*s+t*t*(1-s*s)**2).sqrt()-t*(1-s*s))/2
    assert abs(s**4/mu**2+mu**2-2*s*s-t*t*(1-s*s)**2)<D('1e-63')
    assert 0<mu<s and s*s*(1+1/D(C))>=1-D('1e-65')
    same=1-s*s+L/2
    diff=2-s-mu
    assert min(same,diff)>=2*t+t*t-3*t**3
    for j in range(11):
        for y in [s*s*j/10,s*s+(s-s*s)*j/10]:
            spent=y*y*max(D(1),(y/s**2)**(D(2)/C))
            assert spent-s**4>=2*(y-s*s)-D('1e-65')
            cnt['tangent_tests']+=1
    cnt['scalar_cases']+=1
    return (min(same,diff)-2*t+t**4)/(4*t*t)
cs=set()
for k in range(3,82):
    for d in range(2,k):cs.add(layout(k,d))
rows=[]
with localcontext() as ctx:
    ctx.prec=78
    for c in sorted(cs):
        for power in (0,1,3,6,12,18):
            t=1/(D(2)*(c+1)*10**power)
            v=branch(c,t)
            if c==1:rows.append(dict(t=str(t),certificate=str(v.quantize(D("1e-22")))))
    for n in [2,3,4,10,100,10**6]:
        for b in [D(1)/32, D("1e-8"), D("1e-16")]:
            assert (D(1)/4+15*b)/(1-(b+b*b*(D(1)/4+15*b))/n)<=D(1)/4+16*b
            cnt["ratio_checks"]+=1
print(json.dumps(dict(status="pass",counts=cnt,arithmetic="78-digit decimal",C1=rows),indent=2))
