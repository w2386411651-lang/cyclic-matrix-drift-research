"""Offline numeric checks of G22's construction and G23's three witnesses.

Large cases store n=2**e and m1=2**a by their exponents.  The first
rank rounds n*exp(-H) UP to a power of two, a factor smaller than 2.
For huge m1 the G23 charge is bounded from above using both endpoints
of the rounding interval. Small controls evaluate the true floors.
These are finite decimal checks, not a general proof or interval arithmetic.
"""
import json
from collections import Counter
from decimal import Decimal as D, localcontext, ROUND_FLOOR, ROUND_CEILING
from math import gcd, isqrt


def floor(x):
    return int(x.to_integral_value(rounding=ROUND_FLOOR))


def ceil(x):
    return int(x.to_integral_value(rounding=ROUND_CEILING))


def iterate(x, j):
    for _ in range(j):
        x = x.ln()
    return x


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    ct = Counter()
    ratios = {"g4": D(0), "g5": D(0), "direct_g5": D(0), "terminal_bound_over_Y": D(0)}
    reconstruction = D(0)
    ln2 = D(2).ln()
    for b in (2, 3, 4):
        g = b+1
        k = 4*g
        types = [(p, t) for p in range(1, k//3+1)
                 for t in range(1, g*p//k+1)
                 if gcd(p,t)==1 and 3*((g+1)*p-k*t)<=k]
        assert min(types, key=lambda u: D(u[1])/u[0]) == (4,1)
        # Circles at residues 0,...,g-1 mod g have 4 arcs each.
        assert k//4-1 == b
        ct["types"] += 1
        for power in (42, 60, 84):
            B = D(10)**power
            U = B/iterate(B,b-1)
            root = U.sqrt()
            cap = U**(D(2)/3)
            z = floor(U/(2048*k*k))
            assert z > ceil(cap)
            for center, edge in (("saturation",root),("baseline",cap)):
                for f in ("0.5","0.999","1","1.001","2"):
                    e = ceil(B/(D(f)*edge*ln2))
                    logn = e*ln2
                    Y = max(root, B/logn)
                    ct["b"+str(b)+"_inputs"] += 1
                    ct[center+"_inputs"] += 1
                    if Y > cap:
                        # Measuring n-1 alone gives Phi^2 <= n/(n-1) <= 2.
                        assert U**(D(1)/3)/Y.sqrt() < 1
                        ct["bounded_branch"] += 1
                        continue
                    H = min(logn,B/root)
                    a = max(0,e-floor(H/ln2)) if H < logn else 0
                    h = (e-a)*ln2  # log(n/m1)
                    assert 0 <= a < e and H-ln2 <= h <= H
                    reconstruction = max(reconstruction,
                                         abs((a*ln2+h)/logn-1))
                    ct["power_two_padding" if a else "unit_first_rank"] += 1
                    r = [1]+[ceil(iterate(Y,b-j)) for j in range(2,b+1)]
                    assert all(i<j for i,j in zip(r,r[1:]))
                    assert r[-1]<z and D(z).ln()<h
                    fees = [D(z)/i*D(2*j).ln() for i,j in zip(r,r[1:])]
                    fees.append(D(z)/r[-1]*(ln2+h))
                    charge = h-D(z).ln()+16*k*k*sum(fees)
                    assert 0 < charge < B
                    ratios["g4"] = max(ratios["g4"],charge/B)
                    bound = max(D(r[-1]),1+2*B/(h-D(r[-1]).ln()))
                    assert bound < 3*Y
                    ratios["terminal_bound_over_Y"] = max(
                        ratios["terminal_bound_over_Y"], bound/Y)
                    ct["g22_chains"] += 1
                    for i,t in enumerate((D(z).sqrt(),D(z)/r[-1],
                                          min(D(z), B/(8*logn))),1):
                        assert t >= 2
                        # Actual ratio floor(m1*t)/m1 lies in [floor(t),t].
                        lo = floor(t)
                        upper = next((j for j in r if j>=t),None)
                        lk = D(upper).ln() if upper else h
                        # log(2+2*sqrt(K/m1)), avoiding exp(h) even for huge e.
                        tail = (2+2*D(upper).sqrt()).ln() if upper else 2*ln2+lk/2
                        cost = ln2+h-D(lo).ln()+(ceil(t)-1)*tail
                        assert 2*lo >= t and cost < B
                        ratios["g5"] = max(ratios["g5"],cost/B)
                        ct["g23_witness_"+str(i)] += 1
                        ct["g23_capped" if upper else "g23_ambient"] += 1

        # Direct G23 controls with exact integer floors for the first two
        # witnesses. Both sides of m_b vs floor(m1*sqrt(z)) occur.
        for m1 in (1,3,19):
            for z in (128,1024,8192):
                for last in (b+1,z//4):
                    ranks = [m1*j for j in list(range(1,b))+[last]]
                    N = m1*z
                    for n in (N,2**120,2**300):
                        logn = D(n).ln()
                        B = (D(n)/N).ln()+16*k*k*sum(
                            D(N)/i*(D(2*j)/m1).ln()
                            for i,j in zip(ranks,ranks[1:]+[n]))
                        picks = (isqrt(m1*N),m1*N//ranks[-1],
                                 floor(min(D(N),m1*B/(8*logn))))
                        ct["last_before" if ranks[-1]<picks[0] else "last_after"] += 1
                        for dim in picks:
                            assert m1<dim<=N
                            K = next((v for v in ranks if v>=dim),n)
                            cost = (D(2*n)/dim).ln()+((dim-1)//m1)*(
                                2+2*(D(K)/m1).sqrt()).ln()
                            assert cost < B
                            ct["direct_g23"] += 1
                            ct["direct_g23_capped" if K<n else "direct_g23_ambient"] += 1
                            ratios["direct_g5"] = max(ratios["direct_g5"],cost/B)
    assert reconstruction < D("1e-90")
    return dict(status="pass",counts=ct,tolerance=1e-8,
                max_absolute_or_excess={"relative_log_dimension":float(reconstruction)},
                largest_sample_ratios={k:format(v,".12E") for k,v in ratios.items()},
                decimal_precision=140,log10_B=[42,60,84])


if __name__=="__main__":
    with localcontext() as c:
        c.prec=140
        print(json.dumps(main(),sort_keys=True,indent=2))
