"""Uniform approximation by positive mixtures, using exact fractions."""
from fractions import Fraction as Q
from pathlib import Path
from math import comb
import json

def outward(x,y,places=26):
    n=10**places
    def emit(v):
        p,r=divmod(abs(v),n)
        return ('-' if v<0 else '')+str(p)+'.'+str(r).zfill(places)
    return [emit(x*n//1),emit(-(-y*n//1))]
def pivots(A):
    m=[row[:] for row in A]
    for i in range(len(m)):
        a=m[i][i]
        assert a and (a>0 or i==len(m)-1)
        for j in range(i+1,len(m)):
            x=m[j][i]/a
            for k in range(i+1,len(m)):
                m[j][k]-=x*m[i][k]
    return [m[i][i] for i in range(len(m))]
def main():
    records=json.loads(Path(__file__).resolve().with_name('prefix-results.json').read_bytes())['rows']
    assert len(records)>=48
    c=[(Q(0),Q(0))]+[tuple(map(Q,r['coefficient'])) for r in records]
    gains=[(v-u1,v1-u) for (u,u1),(v,v1) in zip(c,c[1:])]
    g=[(a+b)/2 for a,b in gains[:16]]
    eps=Q(2,10**24)
    assert all(0<b-a<=2*eps for a,b in gains)
    # Bound the quadratic error by 8 times the largest entry error.
    def matrix(kind,delta,extra,side):
        z=[x-(-1)**i*delta for i,x in enumerate(g)]
        z[15]+=extra
        def entry(i,j):
            k=i+j
            val=z[k+1] if kind=='H' else z[k]-z[k+1]
            rad=8*eps*(1 if kind=='H' else 2)
            return val+(side*rad if i==j else 0)
        return [[entry(i,j) for j in range(8)] for i in range(8)]
    lo=Q('1.8402628660e-12')
    hi=Q('1.8402628662e-12')
    e=Q(1,10**9)
    tests=[('H',0,e,-1),('K',0,e,-1),('H',lo,0,1),('H',hi,0,-1),('K',hi,0,-1)]
    checks=[]
    for kind,delta,extra,side in tests:
        p=pivots(matrix(kind,delta,extra,side))
        assert all(v>0 for v in p[:-1])
        assert p[-1]*(-1 if side>0 else 1)>0
        checks.append(dict(kind=kind,delta=str(delta),last_adjustment=str(extra),
                           direction=side,pivot_bounds=[outward(v,v,27) for v in p]))
    def signed(m,i):
        lo=hi=Q(0)
        for j in range(m+1):
            a,b=gains[i+j]
            f=comb(m,j)*(-1)**j
            lo+=min(f*a,f*b)
            hi+=max(f*a,f*b)
        return lo,hi
    value=signed(46,1)
    assert value[1]<0
    poly=[-1,19,-137,500,-1016,1165,-705,175]
    terms=[(x*y,gains[i+j+1]) for i,x in enumerate(poly) for j,y in enumerate(poly)]
    low=sum(min(f*a,f*b) for f,(a,b) in terms)
    high=sum(max(f*a,f*b) for f,(a,b) in terms)
    assert high<0
    return dict(status='pass',first_failure=16,polynomial=poly,witness=outward(low,high,20),
                best_error=outward(lo,hi,22),tests=checks,
                signed_difference_order=46,zero_based_index=1,
                signed_difference=outward(*value,16))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    print(json.dumps(main(),indent=2))
