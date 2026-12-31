"""A second check of the four inequalities with rational arithmetic.
New box decomposition and series. Independent of regions.py and grid.py.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
import json
Q=2**84
def root(x):
    return F(isqrt((x*Q**2)//1),Q)
def up(x):return root(x)+F(1,Q)
@lru_cache(None)
def log(x):
    if x>2:
        a,b=log(x/2);l,h=log(F(2))
        return a+l,b+h
    v=(x-1)/(x+1)
    assert 0<=v<=F(1,3)
    a=sum(2*v**i/i for i in range(1,53,2))
    b=a+2*v**53/53/(1-v*v)
    return F((a*Q)//1,Q),F((b*Q)//1+1,Q)
def exp(x):
    assert 0<=x<4
    a=u=F(1)
    for j in range(1,25):
        u*=x/(4*j);a+=u
    return a**4,(a+u/24)**4
def peak(a,b,ex):
    c=(a+root(a*a+3))/3;d=(b+up(b*b+3))/3
    if ex:L,H=exp(a-F('3.44'))[0],exp(b-F('3.44'))[1]
    else:L,H=4*a,4*b
    if c>H:return True
    Z=a-up(H)+1/up(H)
    return Z>=1 and L*(1+Z**2)>d*(1+d**2)
def small(t,T,d,D):
    if 2*d>T:return True
    l=(t+1/t)/2-log(D)[1]
    h=(T+1/T)/2-log(d)[0]
    u=(t+1/t-D+1/D)/2
    if min(l,u)<=0:return False
    v=d*(1+l*l)/T
    return v+max(0,root(v)-2)**2>1+1/t**2+h*h-u*u
def large(x,X,z,Z):
    y=max(F('6.62'),z+F('1.78'))
    return max(0,root(x*(1+z*z))-2)**2+x*(1-X)**2*y*y>(1-x)*(Z-1)**2
def partition(f,*bounds):
    orig=tuple(map(F,bounds))
    todo=[(orig,0)];ok=0
    while todo:
        box,h=todo.pop()
        if f(*box):
            ok+=1;continue
        assert h<24,(box,h)
        k=2*(h%(len(box)//2))
        a,b=box[k:k+2]
        for j in range(3):
            sub=(a+(b-a)*j/3,a+(b-a)*(j+1)/3)
            todo.append((box[:k]+sub+box[k+2:],h+1))
    return ok
def failure():
    t,x,d=map(F,('13.46','9.50','13.37'))
    X=t+1/t
    u=(X-x+1/x)/2
    a=1+(u-log(t/x)[1])**2
    h=(1+(u-log(d/x)[0])**2)*d/t
    w=(X-d-1/d)/2
    assert X>F('13.52622857585129') and u-log(t/x)[1]>1
    assert (X-d+1/d)/2<1
    assert h<F('3.96') and a-h-d*w*w/t>F('.0015')
    return dict(t='13.46',start='9.50',end='13.37',w2_upper='3.96',R_lower='0.0015')
def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    return dict(status='pass',cells=[
      partition(lambda a,b:peak(a,b,True),'3.44','6.75'),
      partition(lambda a,b:peak(a,b,False),'6.75',16),
      partition(small,'13.45',40,1,20),
      partition(large,'.5',1,'1.99',20)],failure=failure())
if __name__=='__main__':print(json.dumps(main(),indent=2))
