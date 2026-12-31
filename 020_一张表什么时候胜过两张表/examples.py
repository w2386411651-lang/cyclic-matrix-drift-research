"""Use rational arithmetic with lengths measured in units of sqrt(3).
All slopes, thresholds and objective values are multiplied by sqrt(3).
"""
from fractions import Fraction as Q
from pathlib import Path
import json
from math import isqrt

def rows(length,slopes):
    B=E=S=0
    out=[]
    for ell,v in zip(length,slopes):
        B+=ell*v
        E+=ell*v*v
        S+=ell
        out.append((1+B)**2/S-E)
    return E,out

if __name__=="__main__":
    if not __debug__:raise RuntimeError('Enable assertions')
    G=Q(4,3)
    L,A=rows([1],[Q(7,6)])
    R,B=rows([4],[Q(1,24)])
    assert A[0]==3+B[0]==Q(10,3) and A[0]+min(L,R)<12
    separated=G*A[0]-L-R
    assert separated==Q(443,144)
    E,Z=rows([1,3],[Q(13,12),Q(1,12)])
    assert Z[0]==3+Z[1]==Q(19,6) and Z[0]<12
    combined=G*Z[0]-E
    assert combined==Q(109,36)==Q(7,3)+Q(7,36)+Q(3,6)
    assert separated-combined==Q(7,144)
    # The one-row value follows from a cubic in P.
    S=10**40
    lo=isqrt(37*S*S)
    l=Q(10*S+lo,9*S)
    u=l+Q(1,9*S)
    small=12*l*(l-1)*(Q(7,3)-u)
    big=12*u*(u-1)*(Q(7,3)-l)
    a=json.loads(Path(__file__).with_name('certify-results.json').read_bytes())
    first=next(row for row in a['results'] if row['G']==2)
    v,w=first["coefficient_1e24"]
    assert Q(v,10**24)**2<=small<big<=Q(w,10**24)**2
    print(json.dumps(dict(status='pass',separated_times_s=str(separated),
          combined_times_s=str(combined),difference_times_s='7/144',one_row_check=True),indent=2))
