"""Verify the local bundle, then repeat its three sets of checks.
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
    assert html.count('<article id=')==23 and html.count('class="katex"')==741
    ids=re.findall(r' id="([^"]+)"',html)
    assert len(set(ids))==len(ids)
    assert '<article id="c20">' in html and '第三侧何时开始降低固定目标的成本' in html.split('<article id="c20">')[1].split('</article>')[0]
    for s in [html]:
        for link in re.findall(r' href="([^"]+)"',s):
            link,_,frag=link.partition('#')
            if frag:assert frag in ids,frag
            if link:assert link in files or link=="SHA256.json",link
    pdf=(root/'paper.pdf').read_bytes()
    tex=(root/'paper.tex').read_text('utf8')
    assert pdf.startswith(b'%PDF-') and b'%%EOF' in pdf[-72:] and len(pdf)>200000
    assert tex.count('\\page{')==18
    for i in range(1,24):
        tag="M"+str(i)
        assert tex.count('\\tag{'+tag+'}')==1 and tag in html
    scripts=["chains","witness","threshold"]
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
    c,w,t=results
    from fractions import Fraction as F
    assert len(c['rows'])==8 and len(w['rows'])==384
    lo,hi=map(F,c['unlimited'])
    assert F('0.72709891882938784255')<lo<hi<F('0.72709891882938784256')
    assert F('0.913')<F(1,4)/(1-lo)<F('0.917')
    assert F(w['counter']['energy'])<F(w['counter']['needed_at_two'])==F(49,8)
    assert F(w['example']['guaranteed_saving_vs_two'])>F('0.2409')
    assert len(set((a['n'],a['k'],a['X']) for a in w['rows']))==384
    assert all(a['used']==min(a['n']-1,a['k']) for a in w['rows'])
    longtex=(root/'complete.tex').read_text('utf8')
    assert longtex.startswith(tex.split(r'\end{document}')[0].rstrip())
    assert longtex.count(r'\page{')==19
    for z in ['多侧覆盖的成本极限','由最低成本回到最高分','第三侧何时开始降低固定目标的成本']+t['X3']:
        assert z in longtex and z in html,z
    full=(root/'complete.pdf').read_bytes()
    assert full.startswith(b'%PDF-') and b'%%EOF' in full[-72:] and len(full)>len(pdf)
    solver=(root/'calculator.html').read_text('utf8')
    assert "default-src 'none'" in solver and 'function solve(' in solver
    assert not any(t in solver for t in ('fetch(','http:','https:','src=','<iframe'))
    lines=json.loads(re.search(r'const coeff=(.*);',solver)[1])
    assert lines==[dict(x=row['x'],c=row['coefficient'][0]) for row in c['rows']]
    return dict(files=len(files),checks=scripts,equations=html.count('class="katex"'),
                finite_cases=len(w['rows']),unlimited=c["unlimited"],X3=t['X3'],
                example=w['example']['guaranteed_saving_vs_two'],
                scope='Model bounds and numerical certificates. No peer review or priority claim.')
if __name__=='__main__':print(json.dumps(main(),indent=2))
