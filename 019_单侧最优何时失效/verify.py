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
    assert html.count('<article id=')==20 and html.count('class="katex"')==865
    ids=re.findall(r' id="([^"]+)"',html)
    assert len(set(ids))==len(ids)
    assert '<article id="c16">' in html and '有限步的分表增益与单表端点公式' in html.split('<article id="c16">')[1].split('</article>')[0]
    for s in [html]:
        for link in re.findall(r' href="([^"]+)"',s):
            link,_,frag=link.partition('#')
            if frag:assert frag in ids,frag
            if link:assert link in files or link=="SHA256.json",link
    pdf=(root/'split.pdf').read_bytes()
    tex=(root/'split.tex').read_text('utf8')
    assert pdf.startswith(b'%PDF-') and b'%%EOF' in pdf[-72:] and len(pdf)>200000
    assert tex.count('\\page{')==13
    for i in range(1,17):
        tag="P"+str(i)
        assert tex.count('\\tag{'+tag+'}')==1 and tag in html
    scripts=["witness","critical"]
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
    w,c=results
    assert len(w['rows'])==5 and len(c['values'])==7
    from fractions import Fraction as F
    for a in w['rows']:
        row='&'.join([a['r'],str(a['k']),a['one_hi'],a['two_lo']])
        assert row in tex and F(a['one_hi'])<F(a['two_lo'])
        assert F(a['gap_lo'])>0
    longtex=(root/'complete.tex').read_text('utf8')
    assert longtex.startswith(tex.split(r'\end{document}')[0].rstrip())
    assert longtex.count(r'\page{')==16
    for t in ['大权重下的双表最优值','有限步的分表增益','两行时，保留负门槛']:
        assert t in longtex and t in html
    full=(root/'complete.pdf').read_bytes()
    assert full.startswith(b'%PDF-') and b'%%EOF' in full[-72:] and len(full)>len(pdf)
    for key in ('rc','r0','r1','cubic'):
        l,h=c[key]
        assert F(l)<F(h) and F(h)-F(l)<=F(2,10**18)
        assert l[:11] in tex
    for a in c['values']:
        for k in ['s','X']:
            assert a[k][0][:8]==a[k][1][:8]
        low,up=a["advantage"]
        y=low[:14]
        z='0.'+str(int(up[2:14])+1).zfill(12)
        assert 0<F(y)<=F(low)<F(up)<=F(z)
        row='&'.join([a['r'],a['s'][0][:8],a['X'][0][:8],y,z])
        assert row in tex,row
    return dict(files=len(files),checks=scripts,equations=html.count('class="katex"'),
                finite_certificates=len(w['rows']),continuous_intervals=len(c['values']),
                r0=c['r0'],min_proven_gap=min(t['gap_lo'] for t in w['rows']),
                scope="Numerical certificates only. No external peer review or priority check.")
if __name__=='__main__':print(json.dumps(main(),indent=2))
