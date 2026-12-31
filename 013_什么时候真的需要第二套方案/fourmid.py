"""Integer closed-box certificates for n>=3, four rows, 3 <= X <= 512.
Only standard library required. Endpoints are normalized by X, costs by X^3/4.
"""
from fractions import Fraction as Q
from math import isqrt
from functools import lru_cache
import json
S=10**16
WORDS=['AABA','ABBA','ABAA','ABAB','ABAC','ABCB','ABCA']
CUTS=['3','8','32','128','256','512']
def grid(t):
    x=Q(t)*S
    assert x.denominator==1
    return x.numerator
def hi(n,d):
    return -((-n)//d)
def show(n):
    return f'{n//S}.{n%S:016d}'
# The first table ends at X in AAAA. In AAAB it stops at the third
# point, and B has a single row ending at X.
K1="""1.75 .579 .871 1.164
1.8 .585 .885 1.19
2 .607 .942 1.298
2.5 .662 1.091 1.588
3 .715 1.244 1.901
4 .807 1.54 2.551
5 .884 1.81 3.196
6 .947 2.052 3.819
8 1.048 2.475 5.003
10 1.128 2.838 6.117
20 1.39 4.219 11.082"""
K2="""6 1.104 2.65 4.716
8 1.236 3.251 5.983
10 1.34 3.775 7.166
20 1.693 5.879 12.62
30 1.933 7.602 17.824
64 2.479 12.397 35.122
128 3.1 20 68.5
256 3.934 31.032 131.473
512 5 55 260"""
KNOTS=[list(tuple(map(Q,r.split())) for r in k.splitlines()) for k in (K1,K2)]
def roots(t):
    a=isqrt(t.numerator*S*S//t.denominator)
    return Q(a,S),Q(a+1,S)
def control(X,knots,four):
    if X<knots[0][0] or X>knots[-1][0]:return 2
    j=max(1,next(i for i,r in enumerate(knots) if r[0]>=X))
    p,q=knots[j-1:j+1]
    z=(X-p[0])/(q[0]-p[0])
    y=[Q(0)]+[a+z*(b-a) for a,b in zip(p[1:],q[1:])]
    if four:y.append(X)
    assert all(a<b for a,b in zip(y,y[1:])) and y[-1]<=X
    lo=up=(X+1/y[1])/2
    E=y[1]*((X-1/y[1])/2)**2
    for i in range(2,len(y)):
        a,b=y[i-1:i+1]
        d=a-y[i-2]
        L,H=roots(d*b/(a*(b-a)))
        # Use an upper bound for the squared slope, even if negative.
        E+=(b-a)*max((lo-H)**2,(up-L)**2)
        L,H=roots(d*(b-a)/(a*b))
        lo-=H
        up-=L
    if not four:
        assert y[-1]<X
        E+=X*(max(0,X-y[-1]-1/X)/2)**2
    return 4*E/X**3

@lru_cache(None)
def upper(x,spare):
    X=Q(x,S)
    c=min(control(X,KNOTS[0],True),control(X,KNOTS[1],False))
    if spare and X>=24:
        # AABC control, first two endpoints 4, alpha*X.
        c=min(c,Q('.72745752')-Q('1.32')/X+14/X**2)
    return hi(c.numerator*S,c.denominator)

def margin(x,X,a,A,b,B,c,C,word,mode):
    w=hi(S**3,x*x)
    U=upper(X,mode=='spare')
    if mode=='tail':
        # c,C bound the reciprocal of the third endpoint.
        t=S*S//C
        T=hi(S*S,c) if c else None
    else:
        t,T=c,C
    def row(p,h):
        if not p:return 0
        return p*max(0,h-hi(w*S,p))**2//(S*S)
    def pair(r,l,v,k):
        L=row(r,S-l)
        if k is None:return L
        if not r or v==r:return max(L,row(v,S-k))
        assert v>r and k>=l
        # D8 applied at lower endpoints r,v and upper predecessors l,k.
        D=hi(w*(v-r)*S*S,r*v)
        d=max(0,isqrt((k-l)*S)-isqrt(D)-1)
        return max(L,row(v,S-k+d*d//S))
    def bound(q):
        if word=='ABAC':return [pair(a,0,t,B),row(b,S-A),row(q,S-T)]
        if word=='ABCB':return [row(a,S),pair(b,A,q,T),row(t,S-B)]
        if word=='ABCA':return [pair(a,0,q,T),row(b,S-A),row(t,S-B)]
        if word=='ABAB':return [pair(a,0,t,B),pair(b,A,q,T)]
        if word=='ABBA':return [pair(a,0,q,T),pair(b,A,t,B)]
        if word=='AABA':return [max(pair(a,0,q,T),pair(a,0,b,A),pair(b,A,q,T)),row(t,S-B)]
        if word=='ABAA':return [max(pair(a,0,q,T),pair(a,0,t,B),pair(t,B,q,T)),row(b,S-A)]
        raise ValueError(word)
    q=max(S,t)
    E=bound(q)
    if len(E)==3 and mode!='spare':
        for _ in range(3):
            if sum(E)>U:break
            newq=S+min(E)*S//(4*w)
            if newq<=q:break
            q=newq
            E=bound(q)
    return sum(E)-U
def check(word,mode,left,right):
    todo=[((grid(left),grid(right),0,S,0,S,0,S),0)]
    n=out=depth=0
    slack=None
    while todo:
        (x,X,a,A,b,B,c,C),d=todo.pop()
        depth=max(depth,d)
        A=min(A,B)
        b=max(b,a)
        if mode!='tail':
            B=min(B,C)
            c=max(c,b)
            A=min(A,B)
        if a>A or b>B or c>C:
            out+=1
            continue
        box=(x,X,a,A,b,B,c,C)
        val=margin(*box,word,mode)
        if val>0:
            n+=1
            if slack is None or val<slack:slack=val
            continue
        assert d<85,(word,mode,box)
        gap=2*(X-x)*S*S//(x*x) if x>4*S else (X-x)*S//x
        sizes=[gap,A-a,B-b,C-c]
        j=2*sizes.index(max(sizes))
        m=(box[j]+box[j+1])//2
        assert box[j]<m<box[j+1]
        for sub in ((box[j],m),(m,box[j+1])):
            todo.append((box[:j]+sub+box[j+2:],d+1))
    assert n and slack>0
    return dict(X=[left,right],accepted=n,outside=out,depth=depth,
                min_gap=show(slack))
def main():
    cases=[]
    assert Q(CUTS[0])==Q(3) and Q(CUTS[-1])==512
    assert all(Q(a)<Q(b) for a,b in zip(CUTS,CUTS[1:]))
    for word in WORDS:
        modes=['base']
        if 'C' in word:modes+=['spare']
        if word in ('ABCA','ABCB'):modes+=['tail']
        for mode in modes:
            rows=[check(word,mode,l,r) for l,r in zip(CUTS,CUTS[1:])]
            cases.append(dict(word=word,mode=mode,accepted=sum(r['accepted'] for r in rows),
                              ranges=rows))
    return dict(status='pass',accepted=sum(c['accepted'] for c in cases),
                scale=S,cases=cases)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    print(json.dumps(main(),indent=2))
