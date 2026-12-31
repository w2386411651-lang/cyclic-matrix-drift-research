"""Feasible finite-row profiles. No network, third-party packages or random input.

Decimal arithmetic chooses candidate endpoints and slopes. Exact integers check
coverage and score after rounding. Ratios use the certified intervals in
solution-results.json. These are construction losses, not finite optima.

Each right endpoint h and slope v is a stored integer divided by S. With
b=S^2+sum((h-left)*v) and H=sum((h-left)*v^2) in integer units, the gate
at h/S is (b^2/h-H)/S^3.  Every assigned cell [left,h] supplies the cap
left + floor((floor(b^2/h)-H)/S^2) for S times the feasible X.  Demand
X-z>0 is assigned to the first right endpoint reaching it. Its left
endpoint is strictly smaller than the demand, so the gate exceeds z.
Table B's first row only accumulates integrals; A serves all demands up
to its endpoint. The last serving endpoint must also reach X+min(EA,EB).
All feasibility checks below run after row rounding, not on the design
grid. A row's stored energy contribution is (h-left)*v^2 in units S^-3.
"""
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import json

S = 10**18
S2, S3 = S**2, S**3

def encode(x):
    return int((x * S).to_integral_value())

def ceildiv(x, y):
    return -((-x)//y)

def display(q, digits=12, up=False):
    assert q >= 0
    z = 10**digits
    n = ceildiv(q.numerator*z, q.denominator) if up else q.numerator*z//q.denominator
    return f"{n//z}.{n%z:0{digits}d}"

def midpoint(pair):
    return (D(pair[0]) + D(pair[1]))/2

def active(a, b, X, n, taper, quadratic):
    """Return the constant prefix slope and n active end/slope pairs."""
    assert 0 < a < b and n > 3
    m = isqrt(n)
    weights = [D(1)]*n
    if taper:
        # First or last tapered weight is 1/n (quadratic) or n^(-1/5).
        small = 1/D(n).sqrt() if quadratic else (-D(n).ln()/5).exp()
        for j in range(m):
            i = j if taper == 'left' else n-1-j
            value = small + (1-small)*j/m
            weights[i] = value**2 if quadratic else value
    d = (b/a).ln()/sum(weights)
    regular = (-d).exp()
    h = a
    mleft = None
    cells = []
    for i, weight in enumerate(weights):
        e = regular if weight == 1 else (-d*weight).exp()
        q = 1-e
        if mleft is None:
            first = (X-a-1/a+a*q)/2
            mleft = first+1/a
            old = q
        raw = mleft-(old/q).sqrt()
        slope = max(D(0), raw)
        assert slope == raw, 'Unexpected clipping in these test cases'
        # The drop of Z on [l,h] is l*(1-l/h)*(m(l)-slope)^2.
        # Before clipping or rounding this gives delta(h) = h-l.
        mleft += (slope-mleft)*q
        old = q
        h = b if i==n-1 else h/e
        cells.append((encode(h), encode(slope)))
    return encode(first), cells

def prefix(X, slope):
    """Subdivide [0,1], maintaining constant slope."""
    h = S
    rev = []
    while h:
        rev.append((h, slope))
        left = max(0, X-S2//h-2*slope)
        assert left < h
        h = left
    return rev[::-1]

def audit(cells, start_index):
    """B/S^2 is 1+integral(V), H/S^3 is integral(V^2).

    Rows from start_index on must carry every demand immediately above their
    left endpoint and through their right endpoint. This requires X<=l+Z(h).
    A second table starts with one row to the switch and is only assigned
    coverage beyond that switch. The earlier row contributes energy as usual.
    """
    B, H, left, cap = S2, 0, 0, None
    for i, (h, v) in enumerate(cells):
        assert h > left and v >= 0
        B += (h-left)*v
        H += (h-left)*v*v
        if i >= start_index:
            bound = left+(B*B//h-H)//S2
            cap = bound if cap is None else min(cap, bound)
        left = h
    return B, H, cap

def extend(cells, X, B, H, minimum):
    """Zero-slope tail through X + min(E_A,E_B), built backwards."""
    start = cells[-1][0]
    h = X+ceildiv(minimum, S2)
    rev = []
    while h > start:
        rev.append((h, 0))
        left = max(start, X-(B*B//h-H)//S2)
        assert left < h
        h = left
    cells.extend(reversed(rev))
    return len(rev)

def build(data, n, quadratic):
    r = Q(data['r'])
    X = midpoint(data['X'])
    split = data['branch'] != 1
    s = midpoint(data['s']) if split else D(r.numerator)/D(r.denominator)
    nB = int((n*midpoint(data['fraction_B'])).to_integral_value())
    nA = n-nB
    start_v, body = active(D(1), s, X, nA, 'right' if split else None, quadratic)
    target = encode(X)
    A = prefix(target, start_v) + body
    B = []
    if split:
        if nB:
            v, active_B = active(s, midpoint(data['T']), X, nB, 'left', quadratic)
        else:
            v = encode((X-s-1/s)/2 + 1/(D(n)*D(n).sqrt()))
            active_B = []
        B = [(encode(s), v)] + active_B
    ma, ea, _ = audit(A, 0)
    mb, eb, _ = audit(B, 1)
    if split:
        tail = extend(B, target, mb, eb, min(ea, eb))
        assert A[-1][0] == B[0][0] and len(B) > 1
    else:
        tail = extend(A, target, ma, ea, 0)

    # Recompute from all rounded rows, including the zero tails.
    _, ea, ca = audit(A, 0)
    _, eb, cb = audit(B, 1)
    last = (B if split else A)[-1][0]
    safe = min(ca, cb if split else ca, last-ceildiv(min(ea,eb), S2))
    assert safe > 0 and safe*S2 + min(ea,eb) <= last*S2
    score = (r-1)*Q(safe,S)-Q(ea+eb,S3)
    k = len(A)+len(B)
    low, high = map(Q, data['value'])
    kl, ku = map(Q, data['K'])
    assert 0 < score < low <= high and 0 < kl <= ku
    lo = (k+1)*(low-score)/ku
    hi = (k+1)*(high-score)/kl
    assert display(lo, 8)==display(hi, 8)
    return dict(r=data['r'], nominal=n, k=k, G=k+1, rows_A=len(A), rows_B=len(B),
                active_A=nA, active_B=nB, prefix=len(A)-nA-(0 if split else tail),
                tail=tail, X_safe=display(Q(safe,S),18), score_lo=display(score),
                score_hi=display(score,up=True), ratio=display(lo,8),
                ratio_lo=display(lo),ratio_hi=display(hi,up=True))

def main():
    if not __debug__: raise RuntimeError("Enable assertions")
    sol = json.loads(Path(__file__).with_name('solution-results.json').read_bytes())
    assert sol['status'] == 'pass'
    values = {z['r']:z for z in sol['values']}
    rows, linear = [], []
    with localcontext() as ctx:
        ctx.prec = 43
        for quadratic, target in ((True,rows),(False,linear)):
            for label in ('7/3','20','100','1000'):
                group = [build(values[label], n, quadratic) for n in (1024,8192,65536)]
                for a,b in zip(group,group[1:]):
                    assert 1<Q(b['ratio_lo'])<=Q(b['ratio_hi'])<Q(a['ratio_lo'])
                target.extend(group)
    assert all(Q(z['ratio_hi'])<Q('1.014') for z in rows if z['nominal']==65536)
    return dict(status='pass', scale=S,
                method='quadratic endpoint taper, minimum weight 1/n',
                rows=rows,total_rows=sum(row['k'] for row in rows),
                alternative='linear endpoint taper, minimum weight n^(-1/5)',
                linear_rows=linear,linear_total_rows=sum(row['k'] for row in linear),
                ratio_definition='(k+1)*(U_infinity-score)/K, where k counts all rows',
                note='Feasible construction, not a certificate of finite optimality.')
if __name__=='__main__':print(json.dumps(main(),indent=2))

