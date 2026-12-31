"""Finite prefix, scaled increments, and rational proof constants."""
from fractions import Fraction as Q
from pathlib import Path
from math import factorial
import json

def exp_bounds(x,n):
    a=sum(x**i/factorial(i) for i in range(n+1))
    assert 0<=x<n+2
    return a,a+x**(n+1)/factorial(n+1)/(1-x/(n+2))
def constants():
    r=Q(7,3)
    assert exp_bounds(Q('.847'),12)[1]<r<exp_bounds(Q('.848'),12)[0]
    H=Q(1,20)
    Y=H**2
    V=2*Y
    assert V==Q('.005') and r-V**2>Q('2.333')
    assert r-V**2<r and V**2/(r-V**2)<Q('.00002')
    assert (Q('.847')-Q('.00002')-V)*(1-Y)-2*H*Y>Q('.839')
    assert Q('.848')+2*H*Y/(1-Y)<Q('.85')
    assert Q('2.333')*5/(6*(1+V))-1-V-Q('.85')>0
    assert 3*r/4-1+Y-Q('.839')<0
    assert Q('2.333')/(8*(1+V))-Q('.01')*Y>Q('.28')
    assert 1+2*V/(r-V**2)<Q('1.01')
    assert 1/(1-Y)**2<Q('1.01') and 2*H/(1-Y)<Q('.101')
    assert Q('4.04')+Q('.101')+Q('.95')*Q('1.01')<Q('5.11')
    assert Q('8.08')+2+Q('5.11')<16 and 16/Q('.28')<58
    assert Q('5.11')+Q('1.01')*58*Y<Q('5.3')
    assert 4+58*Y<Q('4.15')
    assert Q('.95')/Y<401 and Q('.83')*400/401>Q('.81')
    assert Q('3.4')/Q('.95')-Q('.002')>Q('3.5')
    assert 2*V*Q('4.15')*H/(r-V**2)<Q('.002')
    assert Q('2.333')*Q('.83')**2>Q('1.60')
    assert 2*exp_bounds(H,10)[1]/(1-1/exp_bounds(Q(17),40)[0])<3
    assert 18*Q('.7')*Y+36*Q('.7')/Q('1.9')<20
    assert Q('.6')*(1-Q(2,3))>=Q('.2')
    assert exp_bounds(Q(36),90)[0]>100*10000*20**7
    assert Q('1.6')*Q(400,401)**2>Q('1.59')
    assert Q('1.59')*(Q('1.75')*Q('.9')*Q(400,401)**2-Q('.1'))>2
    assert Q(401,400)**4*Q('.0002')<Q('.00021')
    return 'pass'

def main():
    doc=json.loads(Path(__file__).with_name('prefix-results.json').read_bytes())
    r=doc['rows']
    assert len(r)==402 and [w['k'] for w in r]==list(range(1,403))
    v=[(Q(0),Q(0))]+[tuple(map(Q,w['coefficient'])) for w in r]
    d=[(b-c,t-a) for (a,c),(b,t) in zip(v,v[1:])]
    assert all(0<a<=b and b-a<=Q(4,10**24) for a,b in d)
    rises=[]
    falls=[]
    shifted=[]
    for g in range(1,402):
        (a,b),(p,q)=d[g-1:g+1]
        assert a>q
        if g<6:rises.append((g+1)**2*p-g*g*b)
        else:falls.append(g*g*a-(g+1)**2*q)
        shifted.append((g+1)**2*a-(g+2)**2*q)
    assert min(rises+falls+shifted)>0
    sl=Q('.92964985040880')
    su=Q('.92964985040881')
    def test(g,s):
        a,b=d[g-1]
        p,q=d[g]
        return ((g+s)**2*a-(g+1+s)**2*q,(g+s)**2*b-(g+1+s)**2*p)
    assert test(1,sl)[1]<0<test(1,su)[0]
    assert all(test(g,sl)[0]>0 for g in range(2,6))
    return dict(status='pass',pairs=len(r)-1,peak=6,
                ascending_min=str(min(rises)),descending_min=str(min(falls)),
                shifted_min=str(min(shifted)),critical_shift=[str(sl),str(su)],
                rational_constants=constants())
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    print(json.dumps(main(),indent=2))
