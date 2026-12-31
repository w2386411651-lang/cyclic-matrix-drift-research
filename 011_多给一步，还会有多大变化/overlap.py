"""Independent decimal check of the exponentially small correction.

Uses only the two-unknown system and the explicit sum of the two tails.
It does not import the single-table optimizer. Decimal checks assess
consistency, not certified interval enclosures.
"""
from decimal import Decimal as D,localcontext
import json


def branch(n,r):
    # Solve the two implicit equations for U=h**2 and v by Newton iteration.
    U = r.ln()/n
    v = r*U/(2+2*r.ln()-r)
    for j in range(20):
        h = U.sqrt()
        beta = r-v*v
        X = 2*(1+(n-1)*U-2*h+v)
        f = -n*(1-U).ln()-((1+h)/(1-h)).ln()-(beta/(1+v)).ln()
        g = v*(1+v)*X-beta*(v+U)
        if max(abs(f),abs(g))<D('1e-170'):
            return U,v,f,g
        a = (n-1/h)/(1-U)
        b = 2*v/beta+1/(1+v)
        c = 2*v*(1+v)*(n-1-1/h)-beta
        d = (1+2*v)*X+2*v*(1+v)+2*v*(v+U)-beta
        det = a*d-b*c
        U,v = U+(b*g-d*f)/det,v+(c*f-a*g)/det
    raise ArithmeticError(n)


def test(n):
    k=n-1
    r=D(7)/3
    U,v,f,g=branch(n,r)
    h=U.sqrt()
    F=n*U-2*h+v
    X=2*(1-U+F)
    a=2*(1-U)
    beta=r-v*v
    t=beta/X
    lam=t*(1-a/X)
    w=1-t+v
    rho=(1-h)/(1+h)
    epsilon=rho**(k-1)*(w-h)/(w+h)
    principal=32*beta*h**3*epsilon/(1+h)**2
    ideal=2*beta*F
    assert 0<h<w<1 and 0<a<X and lam>0
    assert abs((X*(1-w))*(1-U)**k-rho)<D('1e-165')
    assert abs(v*w-t*U)<D('1e-165')
    # Generate the two complete tails by the fractional linear recurrence.
    L=[None,D(1)]
    R=[w/t,w]
    for i in range(k):
        L.append((U+L[-1])/(1+L[-1]))
        R.append((U+R[-1])/(1+R[-1]))
    z=[None,D(1)]+[L[i]+R[k+1-i]-h for i in range(2,k+1)]
    # Dummy site gives the terminal derivative of z_k^2/t.
    z.append(z[k]/t)
    A=D(1)
    S=D(0)
    norm=D(0)
    for i in range(2,k+1):
        d=1-z[i]*z[i]
        assert d>0 and z[i]>h
        A/=d
        S+=z[i-1]*z[i]
        deriv=t*((z[i-1]+z[i+1])/z[i]-a/d)
        norm+=deriv*deriv
    S0=(k-1)*U+1+w-2*h
    gamma=(A/(a*X)).ln()
    M=2*(S-S0)-a*gamma+(z[k]**2-w**2)/t
    gg=X+A/X-2*S-2*t
    cost_ratio=(t+gg/2)**2-z[k]**2
    assert 0<cost_ratio<r-1
    lower=X*(r-1-cost_ratio)
    upper=(2*lam*X+t*M+norm/(2*t*a))**2/(4*lam)
    assert abs(lower-ideal-beta*M+X*(t*a*(gamma.exp()-1-gamma)+gg*gg/4))<D('1e-155')
    assert ideal<lower<=upper
    ratio0=(lower-ideal)/principal
    ratio1=(upper-ideal)/principal
    assert D('.99')<ratio0<=ratio1<D('1.01')
    residual=max(abs(upper-ideal-principal),abs(lower-ideal-principal))
    assert residual<n*n*epsilon**2
    return dict(G=n,ideal=format(ideal,'.24f'),principal=format(principal,'.15E'),
                lower_relative_error=format(ratio0-1,'.10E'),
                upper_relative_error=format(ratio1-1,'.10E'),
                normalized_error=format(residual/(n*n*epsilon**2),'.10E'))


def main():
    with localcontext() as ctx:
        ctx.prec=185
        cases=[test(n) for n in (70,97,129,249,257,513,932,1025,2049,3599)]
        return dict(status='pass',precision=ctx.prec,cases=cases,
                    scope='Independent high precision decimal check, not an interval proof.')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    print(json.dumps(main(),indent=2))
