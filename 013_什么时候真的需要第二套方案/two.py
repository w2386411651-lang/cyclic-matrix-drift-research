"""Rigorous interval tests for four-row returns, two tables.
Uses only integer arithmetic after conversion of exact decimal inputs.
See two.md for the mathematical reduction, inequalities and analytic tails.
"""
from math import isqrt
from fractions import Fraction as F
def up(n,d):
    return -((-n)//d)
S=10**14
def cost(w,rows):
    # lower bound t=4E/X^3. rows in units S, w is upper bound on S/X^2
    hull=[]
    for b,a in rows:
        if not b or (hull and hull[-1][0]==b):continue
        while hull:
            r,h,p,q=hull[-1]
            if r<b:
                num=(a-h)*r*b
                den=w*(b-r)*S
                if q*num>p*den:break
            hull.pop()
        hull.append((b,a,num if hull else 1,den if hull else 1))
    if not hull:return 0
    r,h,_,_=hull[0]
    L=S-h+w*S//r
    T=0
    for i,(b,a,num,den) in enumerate(hull):
        if i:
            L-=1+isqrt(4*w*(a-h)*(b-r)*S//(b*r))
        if L<0 or (b*L)**2*den<(2*S*w)**2*num:break
        T=max(T,(b*L*L-4*w*S*(S-a))//(S*S))
        r,h=b,a
    return T
def bound(x,X,a,A,b,B,c,C,word,m=4):
    w=up(S**3,x*x)
    last=[];other=[]
    for j,k,n in zip(word,(a,b,c),(0,A,B)):
        (last if j==word[-1] else other).append((k,n))
    G=cost(w,other)
    d=max(c,S)
    for _ in range(m):
        H=cost(w,last+[(d,C)])
        nxt=S+min(G,H)*S//(4*w)
        if nxt<=d:break
        d=nxt
    return H+G
TRIALS=[
('1.8',32495,49167,66123),('1.85',31916,48599,65768),('1.9',31370,48069,65449),
('2',30357,47103,64906),('2.2',28605,45484,64131),('2.5',26484,43628,63528),
('2.8',24787,42227,63347),('3.5',21808,39850,63562),('4',20186,38507,63786),
('5',17674,36205,63931),('6',15781,34208,63660),('8',13099,30932,62534),
('10',11278,28381,61175),('12',9951,26338,59823),('15',8520,23957,57987),
('20',6954,21098,55400),('25',5933,19111,53488),('30',5202,17542,51634),
('35',4650,16298,50105),('45',3873,14474,47787),('64',2988,12193,44333),
('100',2158,9883,40326),('130',1780,8645,38074),('190',1337,7162,35089),
('256',1085,6260,33194)]
def num(n):
    x=F(n)*S
    assert x.denominator==1
    return int(x)
from functools import lru_cache
trial_rows=[(num(y),a*S//100000,b*S//100000,c*S//100000) for y,a,b,c in TRIALS]
@lru_cache(None)
def trial(X):
    x,a,b,c=max(r for r in trial_rows if r[0]<=X)
    v=up(S**3,X*X)
    u=S**3//(X*X)
    L=S+up(v*S,a)
    low=S+u*S//a
    p=q=1
    for i,j,k in [(0,a,b),(a,b,c),(b,c,S)]:
        n=(j-i)*j*k*X*X
        d=(k-j)*S**4
        assert q*n>p*d
        p,q=n,d
        L-=isqrt(4*u*(j-i)*(k-j)*S//(j*k))
        low-=1+isqrt(4*v*(j-i)*(k-j)*S//(j*k))
    assert low>0 and low**2*q>(2*v)**2*p,(X,low)
    return up(L*L-4*u*(S-c),S)
def valid(x,X,word):
    V=trial(X)
    w=up(S**3,x*x)
    A=V+2*w
    assert A<S
    M=S+up(V*X**2,8*S*S)
    B=min(M,up(V*S*S,(S-A)**2)+up(2*w*S,S-A))
    C=M
    if B<S:C=min(M,up(V*S*S,(S-B)**2)+up(2*w*S,S-B))
    stack=[((0,A,0,B,0,C),0)]
    cnt=depth=0
    minimum=V
    while stack:
        (a,A,b,B,c,C),dep=stack.pop()
        depth=max(dep,depth)
        A=min(A,B,C);B=min(B,C);b=max(a,b);c=max(c,b)
        if a>A or b>B or c>C:continue
        val=bound(x,X,a,A,b,B,c,C,word)-V
        if val>0:
            cnt+=1;minimum=min(val,minimum);continue
        if dep>80:
            raise AssertionError((x,X,word,(a,A,b,B,c,C),val,cnt))
        z=(a,A,b,B,c,C)
        i=max(range(0,6,2),key=lambda j:(z[j+1]-z[j])*S//max(z[j],S))
        mid=(z[i]+z[i+1])//2
        assert z[i]<mid<z[i+1]
        for t in ((z[i],mid),(mid,z[i+1])):
            stack.append((z[:i]+t+z[i+2:],dep+1))
    return cnt,depth,minimum
INTERVALS=[('3','4','.25'),('4','6','.5'),('6','12','1'),('12','20','2'),
           ('20','40','5'),('40','80','10'),('80','160','20'),('160','256','40')]
def main():
    if not __debug__:raise RuntimeError("Requires assertions enabled")
    words=('AABA','ABAA','ABBA','ABAB')
    assert num(INTERVALS[0][0])==num('3') and num(INTERVALS[-1][1])==num('256')
    assert all(num(x[1])==num(y[0]) for x,y in zip(INTERVALS,INTERVALS[1:]))
    parts=[]
    for lo,hi,step in INTERVALS:
        start,end,dx=map(num,(lo,hi,step))
        assert start<end and dx>0
        counts=[]
        for word in words:
            stats=[valid(x,min(x+dx,end),word) for x in range(start,end,dx)]
            assert min(r[2] for r in stats)>0
            counts.append(dict(word=word,slices=len(stats),accepted=sum(r[0] for r in stats),
                               depth=max(r[1] for r in stats),min_margin=min(r[2] for r in stats)))
        parts.append(dict(X=[lo,hi],step=step,summary=counts))
    mm=sum(r['accepted'] for p in parts for r in p['summary'])
    return dict(status='pass',scope='Two tables, four rows, ABAA/AABA/ABBA/ABAB, all interval checks',
                scale=S,medium_total=mm,ranges=parts)
if __name__=='__main__':
    import json
    print(json.dumps(main(),indent=2))
