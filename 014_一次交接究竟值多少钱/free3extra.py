"""Exclude three-row ABA itineraries with a spare side for 2 <= X <= 64.
Standard library only. All decisions use exact integers on a 10^-18 grid.
"""
from fractions import Fraction as F
from math import isqrt
import json
S=10**18
CASES=[('2','2.2','1.55'),('2.2','3.3','1.50'),('3.3','4','1.48'),('4','6','1.45'),
       ('6','8',None),('8','16',None),('16','32',None),('32','64',None)]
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
def margin(x,X,a,A,b,B,Y):
    # a <= first/X <= A, b <= second/X <= B. Last endpoint is X.
    if Y is not None:
        upper=ceil((S-low(num(Y),X))**2,S)
    else:
        q=F(S,X)
        val=F(3,4)-F(3,2)*q+F(33,8)*q*q-3*q**3
        upper=ceil(val.numerator*S,val.denominator)
    v=hi(S,sq(x))
    L=row(a,S,v)
    M=row(b,S-A,v)
    h=S-B-v
    if a:
        ratio=ceil(v*(S-a),a)
        diff=isqrt(B*S)-isqrt(ratio*S)-1
        h+=sq(max(0,diff))
    L=max(L,sq(max(0,h)))
    return L+M-upper
def check(start,end,Y):
    t,T=map(F,(start,end))
    assert 2<=t<T<=64
    if Y is not None:
        y=F(Y)
        assert 0<1/y<y/(y*y-1)<t and y-y/(y*y-1)<=1/T
    else:
        assert t>=6
    todo=[((num(t),num(T),0,S,0,S),0)]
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
        v=margin(x,X,a,A,b,B,Y)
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
    assert F(CASES[0][0])==2 and F(CASES[-1][1])==64
    assert all(F(x[1])==F(y[0]) for x,y in zip(CASES,CASES[1:]))
    out=[check(*row) for row in CASES]
    return dict(status='pass',scale=S,accepted=sum(z['accepted'] for z in out),
                ranges=out,scope='Three rows, at least three sides, ABA only. Free endpoints, 2 <= X <= 64.')
if __name__=='__main__':print(json.dumps(main(),indent=2))
