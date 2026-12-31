"""Recover every row from the trial ratios, check original thresholds and cost.
Separate decimal cross-check. No imports from the optimizer.
"""
import json
from pathlib import Path
from decimal import Decimal as D,localcontext
from zipfile import ZipFile

def verify(row,grid):
    k=row['k']
    x=D(row['trial']['X'])/grid
    q=[D(i)/grid for i in row['trial']['q']]
    end=[D(0)]*(k+1)
    end[k]=x
    for i in range(k,0,-1):
        end[i-1]=(1-q[i-1])*end[i]
    assert end[0]==0 and all(a<b for a,b in zip(end,end[1:]))
    # Crossing points of unscaled lines. Last one meets the horizontal cap.
    p=[D(1)]+[((end[i]-end[i-1])/(1/end[i]-1/end[i+1])).sqrt()
                   for i in range(1,k)]+[x*D(row['trial']['t'])/grid]
    assert all(1<=a<b for a,b in zip(p,p[1:]))
    slope=[D(0)]*(k+2)
    for i in range(k,0,-1):
        slope[i]=slope[i+1]+(p[i]-p[i-1])/end[i]
        assert slope[i]>slope[i+1]
    err=D(0)
    def check(key,v):
        a,b=map(D,row[key])
        assert a<=v<=b,(key,k,v,a,b)
    cost=mass=D(0)
    for i in range(1,k+1):
        dy=end[i]-end[i-1]
        cost+=dy*slope[i]**2
        mass+=dy*slope[i]
        observed=(1+mass)**2/end[i]-cost
        err=max(err,abs(observed-(x-end[i-1])))
    c=D(4)/3
    score=c*x-cost
    assert err<D('1e-62') and x*slope[1]<p[k]+1
    check('X',x)
    check('V1',slope[1])
    check('E',cost)
    check('beta',p[k])
    check('score',score)
    check('coefficient',D(3).sqrt()*score)
    # At a stationary point r = beta (1 + final jump / X^2).
    diff=abs(c+1-p[k]*(1+(p[k]-p[k-1])/x**2))
    assert diff<D('1e-62')
    if k==1:
        a=4*c+2
        assert abs(x-((a+(a*a+12).sqrt())/6).sqrt())<D('1e-72')
    return err,diff
def main():
    with localcontext() as ctx:
        ctx.prec=115
        doc=json.loads(Path('single-results.json').read_bytes())
        pairs=[verify(w,D(10)**doc['grid']) for w in doc['rows']]
        with ZipFile('repair.zip') as z:
            old=json.loads(z.read('cert_test-results.json'))
        rows={w['G']:w for w in doc['rows']}
        comparison=[]
        for w in old['rows']:
            n=w['G']
            if n not in rows:continue
            l,h=[D(v)/D(10)**11 for v in w['value_1e11']]
            a,b=map(D,rows[n]['coefficient'])
            assert h<a
            comparison.append(dict(G=n,lower=str(a-h),upper=str(b-l)))
        assert len(comparison)==5
        return dict(status="pass",cases=len(pairs),rows=sum(w['k'] for w in rows.values()),
            worst_endpoint=str(max(x for x,y in pairs)),worst_stationarity=str(max(y for x,y in pairs)),
            improvement_over_old= comparison,scope='Decimal cross-check, not an interval proof.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError("Enable assertions")
    print(json.dumps(main(),indent=2))
