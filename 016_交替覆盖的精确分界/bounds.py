"""Interval certificates for all points of the two compact domains.
Only integers in proof decisions. Bounds in units of 10^-18.
"""
from math import isqrt
from fractions import Fraction as F
from functools import lru_cache
import json
S=10**18
def ceil(a,b):return -((-a)//b)
def mul(a,b):return a*b//S
def high(a,b):return ceil(a*b,S)
def div(a,b):return a*S//b
def dhi(a,b):return ceil(a*S,b)
def root(a):return isqrt(a*S)
def sqrtup(a):return root(a)+1
def show(a):
    return ('-' if a<0 else '')+str(abs(a)//S)+'.'+str(abs(a)%S).zfill(18)
@lru_cache(None)
def logdown(x):
    assert S<=x<=7*S
    q=div(x-S,x+S)
    v=q
    total=0
    for j in range(48):
        total+=v//(2*j+1)
        v=mul(mul(v,q),q)
    return 2*total
def expbox(x):
    assert 0<=x<2*S
    a=b=S
    lo=hi=S
    for i in range(1,31):
        a=mul(a,x)//i
        b=ceil(high(b,x),i)
        lo+=a;hi+=b
    # The rest is at most term 30 times (2/31)/(1-2/31).
    return lo,hi+ceil(2*b,29)
def early(a,b,c,d):
    # [a,b] in X, [c,d] in endpoint y. Only y+1/y <= X matters.
    if c+div(S,c)>b:return None
    # lower bounds for r_j = t(u)-sqrt(y/u)+sqrt(u/y)
    # at u=1 and u=min(y,p(X)), respectively.
    pL=(a+root(mul(a,a)+12*S))//6
    pH=ceil(b+sqrtup(high(b,b)+12*S),6)
    vL=min(c,pL);vH=min(d,pH)
    first=a//2-sqrtup(d)+root(div(S,d))
    second=(a-vH+div(S,vH))//2-sqrtup(dhi(d,vL))+root(div(vL,d))
    z=min(first,second)
    g=mul(a//2-S,a//2-S)
    p=ceil(b,2)-logdown(c)
    assert p>=0 and a//2>S
    B=S+high(p,p)-2*z-mul(max(0,z-S),max(0,z-S))
    return g-high(d,max(B,0))
def peak(a,b,kind):
    # L=[a,b], s_max=exp(L-1.57) or L+sqrt(L^2-1).
    if kind=='exp':
        lo=expbox(a-157*S//100)[0];hi=expbox(b-157*S//100)[1]
    else:
        lo=a+root(mul(a,a)-S);hi=b+sqrtup(high(b,b)-S)
    star_lo=(a+root(mul(a,a)+3*S))//3
    star_hi=ceil(b+sqrtup(high(b,b)+3*S),3)
    if hi<star_lo:return None
    z=a-sqrtup(hi)+root(div(S,hi))
    if z<S:return z-S
    return mul(lo,S+mul(z,z))-high(star_hi,S+high(star_hi,star_hi))
def prove(init,func):
    todo=[(init,0)];verified=skipped=depth=0
    low=None;hard=None
    while todo:
        box,d=todo.pop()
        v=func(*box)
        depth=max(depth,d)
        if v is None:skipped+=1;continue
        if v>0:
            verified+=1
            if low is None or v<low:low=v;hard=box
            continue
        assert d<60,(d,[show(u) for u in box],show(v))
        i=max(range(0,len(box),2),key=lambda j:box[j+1]-box[j])
        mid=(box[i]+box[i+1])//2
        assert box[i]<mid<box[i+1]
        for pair in [(box[i],mid),(mid,box[i+1])]:
            todo.append((box[:i]+pair+box[i+2:],d+1))
    assert verified and low>0
    return dict(accepted=verified,outside=skipped,max_depth=depth,min_lower=show(low),
               example_box=[show(a) for a in hard])
def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    assert logdown(5*S//2)>916*S//1000
    assert expbox(193*S//100)[0]>(7*S+sqrtup(45*S))//2+1
    a=prove((52*S//10,7*S,S,7*S),early)
    b=prove((157*S//100,35*S//10),lambda l,h:peak(l,h,'exp'))
    c=prove((35*S//10,8*S),lambda l,h:peak(l,h,'radical'))
    return dict(status='pass',scale=S,early=a,peak_exp=b,peak_radical=c)
if __name__=='__main__':print(json.dumps(main(),indent=2))
