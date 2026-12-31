"""Exclude three-row ABA itineraries for 2 <= X <= 32.
Standard library only. All decisions use exact integers on a 10^-18 grid.
"""
from fractions import Fraction as F
from math import isqrt
import json
S=10**18
CASES=[('2','2.2','1.55'),('2.2','3.3','1.50'),('3.3','4','1.48'),
       ('4','8','1.41'),('8','16','1.41'),('16','32','1.41')]
def num(a):
    n=F(a)*S
    assert n.denominator==1
    return n.numerator
def show(n):
    assert n>=0
    return str(n//S)+'.'+str(n%S).zfill(18)
def ceil(n,d):
    return -((-n)//d)
def hi(n,d):
    return ceil(n*S,d)
def low(n,d):
    return n*S//d
def sq(n):
    return n*n//S
def row(a,x,v):
    # a [x-v/a]_+^2, rounded down; continuous extension at a=0.
    if a==0:return 0
    return a*sq(max(0,x-hi(v,a)))//S
def margin(x,X,a,A,b,B,y):
    # a <= first/X <= A, b <= second/X <= B, X is the target upper bound.
    v=hi(S,sq(x))
    upper=ceil((S-low(y,X))**2,S)
    L=row(a,S,v)
    M=row(b,S-A,v)
    h=-B
    if a:
        diff=isqrt(B*S)-isqrt(hi(v,a)*S)-1
        h+=sq(max(0,diff))
    for _ in range(5):
        C=S+low(min(L,M),4*v)
        L=max(L,row(C,S-B,v),row(C,S+h,2*v))
    return L+M-upper
def check(start,end,Y):
    t,T,y=map(F,(start,end,Y))
    assert 2<=t<T<=32 and F('1.41')<=y<=F('1.55')
    # Construct the competing all-A table. Its last threshold is sufficient.
    assert 0<1/y<y/(y*y-1)<t and y-y/(y*y-1)<=1/T
    assert 2*y-(y*y+2)/t>F('0.8')
    # The normalized second endpoint is below 3*T^2 under the cost hypothesis.
    assert (T*T+2)/F('0.8')**2<3*T*T
    todo=[((num(t),num(T),0,S,0,num(3*T*T)),0)]
    ok=outside=depth=0
    smallest=None
    while todo:
        box,d=todo.pop()
        depth=max(depth,d)
        x,X,a,A,b,B=box
        A=min(A,B);b=max(b,a)
        if a>A or b>B:
            outside+=1
            continue
        v=margin(x,X,a,A,b,B,num(Y))
        if v>0:
            ok+=1
            if smallest is None or v<smallest:
                smallest=v
                hardest=[show(q) for q in (x,X,a,A,b,B)]
            continue
        assert d<80, (box,d,v)
        # Split a longest scaled edge. Both closed children include the midpoint.
        box=(x,X,a,A,b,B)
        scales=(x,S,max(b,S))
        i=max(range(0,6,2),key=lambda j:F(box[j+1]-box[j],scales[j//2]))
        m=(box[i]+box[i+1])//2
        assert box[i]<m<box[i+1]
        for sub in ((box[i],m),(m,box[i+1])):
            todo.append((box[:i]+sub+box[i+2:],d+1))
    assert ok and smallest>0
    return dict(X=[start,end],Y=Y,accepted=ok,outside=outside,max_depth=depth,
                min_margin=show(smallest),example_box=hardest)
def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    assert F(CASES[0][0])==2 and F(CASES[-1][1])==32
    assert all(F(x[1])==F(y[0]) for x,y in zip(CASES,CASES[1:]))
    out=[check(*row) for row in CASES]
    return dict(status='pass',scale=S,rounds=5,accepted=sum(z['accepted'] for z in out),
                ranges=out,scope='Three rows, ABA itinerary only. Free endpoints. 2 <= X <= 32.')
if __name__=='__main__':print(json.dumps(main(),indent=2))
