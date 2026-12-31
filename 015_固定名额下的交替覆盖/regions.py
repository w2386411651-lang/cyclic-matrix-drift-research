"""Interval certificates for all points of the compact domains.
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
def sq(a):
    assert a>=0
    return mul(a,a)
def squ(a):
    assert a>=0
    return high(a,a)
def num(x):
    q=F(x)*S
    assert q.denominator==1
    return int(q)
@lru_cache(None)
def ell(x):
    assert S<=x<=2*S
    q=div(x-S,x+S);r=dhi(x-S,x+S)
    v=q;w=r
    L=H=0
    for j in range(23):
        L+=v//(2*j+1); H+=ceil(w,2*j+1)
        v=mul(v,sq(q));w=high(w,squ(r))
    # The true ratio is <=1/3. The omitted sum is < 2*w/47.
    return 2*L,2*H+ceil(4*w,47)
@lru_cache(None)
def lg(x):
    assert x>=S
    n=0
    while x>((2*S)<<n):n+=1
    return (n*ell(2*S)[0]+ell(x//(1<<n))[0],
            n*ell(2*S)[1]+ell(ceil(x,1<<n))[1])
def ex(x):
    assert 0<=x<=4*S
    a=b=L=H=S
    for j in range(1,37):
        a=mul(a,x)//j; b=ceil(high(b,x),j)
        L+=a;H+=b
    return L,H+ceil(4*b,33)
def peak(a,b,mode):
    if mode=='exp':
        L=ex(a-num('3.44'))[0];H=ex(b-num('3.44'))[1]
    else:
        L=4*a;H=4*b
    c=(a+root(sq(a)+3*S))//3
    d=ceil(b+sqrtup(high(b,b)+3*S),3)
    if H<c:return None
    h=a-sqrtup(H)+root(div(S,H))
    if h<=S:return h-S
    return min(h-S,mul(L,S+sq(h))-high(d,S+squ(d)))
def short(t,T,d,D):
    if 2*d>T:return None
    vlo=(t+div(S,t))//2-lg(D)[1]
    vhi=ceil(T+dhi(S,T),2)-lg(d)[0]
    ulo=(t+div(S,t)-D+div(S,D))//2
    if min(vlo,ulo)<=0:return -S
    W2=mul(div(d,T),S+sq(vlo))
    k=max(0,ceil(D-div(S,D),2)-lg(D)[0])
    k=min(k,vhi)
    return W2+sq(max(0,root(W2)-2*S))-high(k,2*vhi-k)-S-dhi(S,sq(t))
def long(a,b,z,Z):
    W=max(num('6.62'),z+num('1.78'))
    R=mul(a,S+sq(z))
    return (sq(max(0,root(R)-2*S))+mul(mul(a,sq(S-b)),sq(W))
            -high(S-a,squ(Z-S)))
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
        assert d<70,(d,[show(u) for u in box],show(v))
        i=max(range(0,len(box),2),key=lambda j:F(box[j+1]-box[j],init[j+1]-init[j]))
        mid=(box[i]+box[i+1])//2
        assert box[i]<mid<box[i+1]
        for pair in [(box[i],mid),(mid,box[i+1])]:
            todo.append((box[:i]+pair+box[i+2:],d+1))
    assert verified and low>0
    return dict(accepted=verified,outside=skipped,max_depth=depth,min_lower=show(low),
               example_box=[show(a) for a in hard])
def omega(x):
    return sqrtup(x)-root(div(S,x))-lg(x)[0]
def kmax(x):return ceil(x-div(S,x),2)-lg(x)[0]
def constants():
    t=num('13.45')
    X=t+div(S,t);Y=t+dhi(S,t)
    P=X//2-lg(t)[1]
    p=(X+root(sq(X)+12*S))//6
    q=ceil(Y+sqrtup(squ(Y)+12*S),6)
    H=P-S-lg(ceil(S+squ(P),2))[1]
    L1=kmax(2*S)+omega(t)+omega(2*S)
    L2=kmax(q)+omega(dhi(2*t,p))
    slope=mul((S-dhi(S,sq(t)))//2-dhi(S,t),div(sq(P-S),S+sq(P)))
    assert Y<num('13.52622857585125')
    assert P-lg(2*S)[1]>num('3.44')
    assert H>num('.94') and L1<num('.87') and L2<num('.92')
    assert slope>num('.22') and kmax(2*S)<num('.06')
    assert (t-dhi(2*S,t))//2>num('6.62')
    assert lg(t//2)[0]-ceil(3*dhi(S,t),2)>num('1.78')
    return {k:show(v) for k,v in dict(H_min=H,L1_max=L1,L2_max=L2,slope_min=slope).items()}
def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    tests=[('peakExp',('3.44','6.75'),lambda a,b:peak(a,b,'exp')),
           ('peakLinear',('6.75',16),lambda a,b:peak(a,b,'linear')),
           ('short',('13.45',40,1,20),short),('long',('.5',1,'1.99',20),long)]
    return dict(status='pass',constants=constants(),scale=S,
                domains={k:prove(tuple(map(num,b)),f) for k,b,f in tests})
if __name__=='__main__':print(json.dumps(main(),indent=2))
