import json
from decimal import Decimal as D,getcontext
getcontext().prec=85
result=[]
for entry in json.load(open(__import__('pathlib').Path(__file__).with_name('grid-results.json')))['runs']:
    X=D(entry['X'])
    t=(X+(X**2-4).sqrt())/2
    def expense(a,b=None):
        # Integrate the actual squared log against y using an antiderivative.
        v=(X-a-1/a)/2
        T=a*((X-a+1/a)/2-1).exp()
        B=min(T,b) if b!=None else T
        def primal(y):
            s=T.ln()-y.ln()
            return y*(s*s+2*s+2)
        E=a*v*v
        if B>a:E+=primal(B)-primal(a)
        return E
    for row in entry['rows']:
        points=[D(1)]+[D(s) if s!='t' else t for s in row['cuts']]
        assert points==sorted(points) and points[-1]<=t and len(points)<=row['n']
        total=sum(expense(a,b) for a,b in zip(points,points[1:]))+expense(points[-1])
        lo,hi=map(D,row['grid_min'])
        assert lo<=total<=hi,(row,total)
        result.append(dict(X=int(X),n=row['n'],estimate=str(total)))
print(json.dumps(dict(status='pass',rows=result,scope='High precision recalculation of feasible paths only.'),indent=2))
