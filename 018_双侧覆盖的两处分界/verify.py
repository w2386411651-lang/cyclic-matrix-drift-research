"""Verify the local bundle, then repeat its two sets of checks.
Requires Python 3.12 with the standard library. No online services.
"""
from pathlib import Path
from hashlib import sha256
import sys,json,subprocess,re
root=Path(__file__).resolve().parent

def data(f):
    return json.loads((root/f).read_bytes())

def main():
    if not __debug__:raise RuntimeError("Enable assertions")
    files=data("SHA256.json")
    for name,checksum in files.items():
        p=(root/name).resolve()
        assert root in p.parents and sha256(p.read_bytes()).hexdigest()==checksum,name
    html=(root/'proofs.html').read_text('utf8')
    assert not any(t in html for t in ('<script','<iframe','<object','katex-error','EQMATH'))
    assert not re.search(r'url\((?!data:)',html)
    assert html.count('<article id=')==24 and html.count('class="katex"')==711
    ids=re.findall(r' id="([^"]+)"',html)
    assert len(set(ids))==len(ids)
    assert '<article id="c21">' in html and '单次交接的全局极小点与第二处分界' in html.split('<article id="c21">')[1].split('</article>')[0]
    for s in [html]:
        for link in re.findall(r' href="([^"]+)"',s):
            link,_,frag=link.partition('#')
            if frag:assert frag in ids,frag
            if link:assert link in files or link=="SHA256.json",link
    pdf=(root/'split.pdf').read_bytes()
    tex=(root/'split.tex').read_text('utf8')
    assert pdf.startswith(b'%PDF-') and b'%%EOF' in pdf[-72:] and len(pdf)>200000
    assert tex.count('\\page{')==19
    for i in range(1,24):
        tag="Q"+str(i)
        assert tex.count('\\tag{'+tag+'}')==1 and tag in html
    scripts=["solution","construction"]
    results=[]
    for s in scripts:
        cmd=[sys.executable,'-I','-B','-X','utf8',s+'.py']
        r=subprocess.run(cmd,cwd=root,
                         capture_output=True,encoding='utf8')
        if r.returncode:raise RuntimeError(s+' '+r.stderr)
        x=json.loads(r.stdout)
        ref=data(s+'-results.json')
        assert x['status']=='pass' and x==ref,s
        results.append(x)
    c,w=results
    from fractions import Fraction as F
    assert len(c['values'])==22
    for key in ('r0','s2','X2','r2','jump0','abs_jump2'):
        l,h=c[key]
        assert 0<F(l)<F(h) and F(h)-F(l)<=F(2,10**18)
    for a in c['values']:
        for name in ['X','K','value','alone','fraction_B']:
            lo,hi=map(F,a[name])
            assert 0<=lo<=hi and hi-lo<=F(2,10**18)
        if a['branch']>1:
            assert F(a['value'][0])>F(a['alone'][1])
        if a['branch']==3:
            assert F(a['T'][0])>F(a['s'][1]) and F(a['fraction_B'][0])>0
        else:assert a['fraction_B']==['0','0']
    assert len(w['rows'])==len(w['linear_rows'])==12
    total=0
    for k in ['rows','linear_rows']:
        for a in w[k]:
            assert a['k']==a['rows_A']+a['rows_B']==a['G']-1
            assert 1<F(a['ratio_lo'])<=F(a['ratio_hi'])
            total+=a['k']
    assert total==603670
    for i in range(0,12,3):
        group=w['rows'][i:i+3]
        row='&'.join([group[0]['r']]+[z['ratio'] for z in group]+[str(group[-1]['k'])])
        assert row in tex,row
    longtex=(root/'complete.tex').read_text('utf8')
    assert longtex.startswith(tex.split(r'\end{document}')[0].rstrip())
    assert longtex.count(r'\page{')==20
    for t in ['双侧覆盖的两处分界','两段增量怎样共同进入损失','第二处分界最早出现在三阶导数']:
        assert t in longtex and t in html
    full=(root/'complete.pdf').read_bytes()
    assert full.startswith(b'%PDF-') and b'%%EOF' in full[-72:] and len(full)>len(pdf)
    solver=(root/'solver.html').read_text('utf8')
    assert "default-src 'none'" in solver and 'function solve(r)' in solver
    assert not any(t in solver for t in ('fetch(','http:','https:','src=','<iframe'))
    return dict(files=len(files),checks=scripts,equations=html.count('class="katex"'),
                finite_cases=24,rows=total,continuous_intervals=len(c['values']),
                r0=c['r0'],r_star=c['r2'],max_large_ratio=max(F(t['ratio_hi']) for t in w['rows'] if t['nominal']==65536).__float__(),
                scope="Numerical certificates only. No external peer review or priority check.")
if __name__=='__main__':print(json.dumps(main(),indent=2))
