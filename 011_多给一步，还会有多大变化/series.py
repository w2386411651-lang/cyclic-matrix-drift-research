"""Rational identity check of the expansion through G^(-3).
No floating point calculations or imports from the optimizer.
A, b are indeterminates, L=A**2 and r = 2*b*(1+A**2)/(1+b).
All powers of the formal variable s above fourth order are dropped.
"""
from fractions import Fraction as Q
from math import comb
from collections import defaultdict
import json


class Poly:
    # Keys (s-degree, A-power, b-power, (1+A^2)-power, (1+b)-power).
    def __init__(self, x):
        if isinstance(x, Poly):
            x = x.terms
        if not isinstance(x, dict):
            x = {(0,0,0,0,0): Q(x)}
        self.terms = {k:v for k,v in x.items() if v and k[0] <= 4}

    def __add__(self, other):
        out = defaultdict(Q, self.terms)
        for k,v in Poly(other).terms.items():
            out[k] += v
        return Poly(out)
    __radd__ = __add__

    def __neg__(self):
        return Poly({k:-v for k,v in self.terms.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        out = defaultdict(Q)
        terms = Poly(other).terms
        for k,u in self.terms.items():
            for l,v in terms.items():
                if k[0]+l[0] <= 4:
                    out[tuple(a+b for a,b in zip(k,l))] += u*v
        return Poly(out)
    __rmul__ = __mul__

    def __pow__(self,n):
        value = Poly(1)
        for _ in range(n):
            value *= self
        return value

    def __truediv__(self,v):
        # Only divide by a constant or monomial independent of s.
        (item,) = Poly(v).terms.items()
        k,x = item
        assert k[0] == 0
        return self * Poly({tuple(-a for a in k):1/x})

    def __rtruediv__(self,v):
        return Poly(v) / self

    def assert_zero(self, degree):
        # Multiply by common denominators, expand remaining binomials.
        terms = [(k,v) for k,v in self.terms.items() if k[0] <= degree]
        x0 = min((k[3] for k,v in terms), default=0)
        y0 = min((k[4] for k,v in terms), default=0)
        sums = defaultdict(Q)
        for (j,a,b,x,y),v in terms:
            for p in range(x-x0+1):
                for q in range(y-y0+1):
                    sums[j,a+2*p,b+q] += v*comb(x-x0,p)*comb(y-y0,q)
        assert all(isinstance(v,Q) and v == 0 for v in sums.values())
        return len(terms)


def main():
    s,A,b,P,W = [Poly({tuple(int(i==j) for j in range(5)):Q(1)})
                 for i in range(5)]
    L = A**2
    r = 2*b*P/W
    C = 2*P/W
    (P-1-L).assert_zero(0)
    (W-1-b).assert_zero(0)
    (C-2-2*L+r).assert_zero(0)
    (r-C*b).assert_zero(0)
    T = 1-L**2/2-b*L
    v2 = b*L
    v3 = 2*b*A
    v4 = b*(1+T)-b*L/C*((2+2*L)*b*L-2*L-L**2)
    a2 = T/(2*A)
    a3 = -b-2*L/3
    a4 = (-v4+(Q(1,2)-1/r)*v2**2-a2**2-2*A**3*a2-L-L**3/3)/(2*A)
    H = A+s+a2*s**2+a3*s**3+a4*s**4
    V = v2+v3*s+v4*s**2
    U = s**2*H**2
    v = s**2*V
    F = H**2 - 2*s*H + v
    # Expand -N log(1-U)-2 atanh(h)-log(beta)+log(1+v).
    first = (H**2 + s**2*H**4/2 + s**4*H**6/3
             -2*s*H-2*s**3*H**3/3-L+v+(1/r-Q(1,2))*v**2)
    # Second equation multiplied by (1+v) after dividing by s**2.
    second = 2*V*(F+1-U)*(1+v)-(r-v**2)*(V+H**2)
    J = [L**2,4*A**3,8*L-2*b*L**2-2*L**3/3,
         10*A-10*b*A**3-11*A**5/3,
         8-24*b*L-10*L**2+(3*b+2*b**3)*L**3+L**4/4
         +3*b**2*L**2*(1+L-L*(2+L)/r)]
    deriv = (1-v**2/r)*(H**4+s**2*H**6/3+s**4*H**8/6)
    diff = deriv - sum(a*s**j for j,a in enumerate(J))
    sizes = [first.assert_zero(4),second.assert_zero(2),diff.assert_zero(4)]
    # Negative control: replacing the s^4 coefficient by J4+1 must fail.
    try:
        (diff-s**4).assert_zero(4)
    except AssertionError:
        pass
    else:
        raise AssertionError('Failed negative control')
    return dict(status='pass',orders=[4,2,4],terms_before_expansion=sizes,
                negative_control='detected',
                scope='Checks formal power series identities for the two equations and derivative.')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    print(json.dumps(main(),indent=2))
