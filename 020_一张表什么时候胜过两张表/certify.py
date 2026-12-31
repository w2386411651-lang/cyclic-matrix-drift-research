"""Verify finite estimates from integer witnesses. Does not import solve.py.
Every interval is closed, represented by two integers divided by S.
"""
from pathlib import Path
from math import isqrt
import json
S=10**48
one=(S,S)
zero=(0,0)
def up(a,b):return -((-a)//b)
def const(a,b=1):return a*S//b,up(a*S,b)
def add(x,y):return x[0]+y[0],x[1]+y[1]
def minus(x,y):return x[0]-y[1],x[1]-y[0]
def mul(x,y):
    assert min(*x,*y)>=0
    return x[0]*y[0]//S,up(x[1]*y[1],S)
def div(x,y):
    assert x[0]>=0 and y[0]>0
    return x[0]*S//y[1],up(x[1]*S,y[0])
def root(x):
    assert x[0]>=0
    return isqrt(S*x[0]),isqrt(S*x[1])+1
def widen(x,w):return x[0]-w,x[1]+w
def scale(x,q):return [x[0]//(S//10**q),up(x[1],S//10**q)]
r=const(7,3)

def stats(x,P):
    z=[root(i) for i in x]
    k=len(x)-1
    b=[zero]+[div(u,v) for u,v in zip(z,z[1:])]
    B=zero
    g=[]
    for i in range(k):
        B=add(B,mul(const(2),mul(z[i],z[i+1])))
        g.append(mul(add(b[i],div(z[i+1],z[i])),minus(one,x[i])))
    g.append(minus(mul(P,b[-1]),B))
    return b,B,g

def check(k,nums):
    assert len(nums)==k>=1 and all(type(h)==int and 0<h<S for h in nums)
    x=[(h,h) for h in nums]
    P=one
    for u in x:P=div(P,minus(one,u))
    x.append(minus(r,P))
    assert x[-1][0]>0
    b,B,g=stats(x,P)
    assert min(t[0] for t in g)*2>=S
    eta=max(t[1] for t in g)-min(t[0] for t in g)
    # 4 r sqrt(k+1) eta bounds each p error. dx/dp <= r.
    w=up(28*(1+isqrt(k+1))*eta,3)
    X=[widen(t,w) for t in x[:-1]]+[widen(x[-1],up(7*w,3))]
    Ps=minus(r,X[-1])
    assert all(a>0 and b<S for a,b in X[:-1]) and X[-1][0]>0 and Ps[0]>S
    bs,Bs,gs=stats(X,Ps)
    K=(max(t[0] for t in gs),min(t[1] for t in gs))
    assert 0<K[0]<=K[1]
    C=3*K[0]//5
    # Bound the positive part of (b_j-C) b_(j+1).
    m1=max(t[1] for t in bs[:-1])
    m2=max([up(max(0,t[1]-C)*u[1],S) for t,u in zip(bs[:-2],bs[1:-1])]+[0])
    m3=up(max(0,bs[-2][1]-C)*bs[-1][1],S)
    assert max(t[1] for t in bs)<2*S
    assert 3*m1 < 7*C and 49*m2 < 9*S and 7*m3 < 3*S
    value=mul(root(const(3)),mul(Ps,Bs))
    return dict(G=k+1,eta_1e48=eta,radius_p_1e48=w,
                coefficient_1e24=scale(value,24),P_1e20=scale(Ps,20),
                K_1e20=scale(K,20),X_1e20=scale(mul(Ps,bs[-1]),20),
                min_margin1_1e9=((7*C)//3-m1)//10**39,
                upper2_1e9=up(m2,10**39),upper3_1e9=up(m3,10**39))

if __name__=="__main__":
    if not __debug__:raise RuntimeError("Enable assertions")
    inp=json.loads(Path(__file__).with_name("solve-results.json").read_bytes())
    a=[check(int(n),nums) for n,nums in inp.items()]
    assert set(range(1,61)).issubset({u['G']-1 for u in a})
    assert all(u['coefficient_1e24'][1]-u['coefficient_1e24'][0]<=2 for u in a)
    print(json.dumps(dict(status="pass",sets=len(a),highest_G=max(t["G"] for t in a),
              max_eta_1e48=max(t["eta_1e48"] for t in a),
              min_margin1_1e9=min(t["min_margin1_1e9"] for t in a),
              max_upper2_1e9=max(t["upper2_1e9"] for t in a),
              max_upper3_1e9=max(t["upper3_1e9"] for t in a),results=a),indent=2))
