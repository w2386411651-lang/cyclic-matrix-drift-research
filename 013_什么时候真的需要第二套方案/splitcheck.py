"""Rational verification of the splitting inequality for a family of finite examples.
These tests check signs and identities in U3-U6, and do not replace their proofs.
"""
from fractions import Fraction as F
from itertools import product
import json
def partitions(n):
    def extend(seq):
        if len(seq)==n:yield seq
        else:
            for a in range(max(seq)+2):yield from extend(seq+(a,))
    yield from extend((0,))
def check(r,u,parts):
    n=len(r)
    def profile(v):
        V=[sum((v[i]/r[i] for i in range(j,n)),F(0)) for j in range(n)]
        h=F(0)
        b=F(1)
        Z=[]
        m=[]
        for j in range(n):
            d=r[j]-(r[j-1] if j else 0)
            b+=d*V[j]
            h+=d*V[j]**2
            Z.append(b*b/r[j]-h)
            m.append(b/r[j])
        return V,Z,h,m
    V,Z,E,_=profile(u)
    gamma=sum(u)
    total=F(0)
    for g in set(parts):
        t=[j for j in range(n) if parts[j]==g]
        v=[u[i] if i in t else F(0) for i in range(n)]
        W,Y,H,m=profile(v)
        P=F(1)
        l=[]
        for a in v:
            l.append((1+sum(v))*(1/P-1/(P+a)))
            P+=a
        for i in range(n):
            assert (1+sum(l[i:]))*W[i]==sum(l[j]*m[j] for j in range(i,n))
        total+=H+sum(l[i]*(Z[i]-Y[i]) for i in t)
    mixed=sum(u[i]*u[j] for i in range(n) for j in range(i) if parts[i]!=parts[j])
    rhs=(2-r[-1]*V[0]+gamma)*mixed/r[-1]
    assert total-E>=rhs
    if max(Z)*r[-1]<=9:assert total>=E
    return int(total-E==rhs),int(max(Z)*r[-1]<=9)
def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    tests=equal=low=0
    for d in (1,3,8):
        r=list(map(F,(1,2,3,5,6)))
        for mask in range(1,32):
            u=[F((i+1) if mask>>i & 1 else 0, d*5) for i in range(len(r))]
            for labels in partitions(len(r)):
                a,b=check(r,u,labels)
                tests+=1
                equal+=a
                low+=b
    # Arbitrary thresholds, b*H > 9.  Take b=H and first endpoint 1.
    for q in (1,10,10000,10**20):
        H=3+F(1,q)
        v=(H-1)/2
        assert (1+v)**2/H-v*v<1/H
    return dict(status='pass',tests=tests,dual_equal=equal,below_nine=low)
if __name__=='__main__':print(json.dumps(main(),indent=2))
