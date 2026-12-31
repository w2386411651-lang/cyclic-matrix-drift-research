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
    assert html.count('<article id=')==24 and html.count('class="katex"')==861
    ids=re.findall(r' id="([^"]+)"',html)
    assert len(set(ids))==len(ids)
    assert '<article id="c21">' in html and '第三侧何时开始降低固定目标的成本' in html.split('<article id="c21">')[1].split('</article>')[0]
    for s in [html]:
        for link in re.findall(r' href="([^"]+)"',s):
            link,_,frag=link.partition('#')
            if frag:assert frag in ids,frag
            if link:assert link in files or link=="SHA256.json",link
    pdf=(root/'paper.pdf').read_bytes()
    tex=(root/'paper.tex').read_text('utf8')
    assert pdf.startswith(b'%PDF-') and b'%%EOF' in pdf[-72:] and len(pdf)>200000
    assert tex.count('\\page{')==19
    for i in range(1,26):
        tag="R"+str(i)
        assert tex.count('\\tag{'+tag+'}')==1 and tag in html
    scripts=["bounds","threshold","examples"]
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
    b,t,e=results
    from fractions import Fraction as F
    assert b['scale']==10**18
    cert=[b[k] for k in ('early','peak_exp','peak_radical')]
    assert [v['accepted'] for v in cert]==[566,125,37]
    assert [v['outside'] for v in cert]==[53,7,0]
    assert [v['max_depth'] for v in cert]==[17,9,9]
    assert all(F(v['min_lower'])>0 for v in cert)
    assert t['X3']==['13.52622857585125','13.52622857585129']
    a,c=t['brackets']
    assert F(a['D_scale14'][1])<0<F(c['D_scale14'][0])
    assert F(a['s'])<F(c['s'])
    for row in [a,c]:
        lo,hi=row['bounds']
        assert F(lo['z'])<F(hi['z'])
        assert lo['psi_scale18'][0]>0>hi['psi_scale18'][1]
    assert [r['X'] for r in e['rows']]==[14,20]
    pct=[r['percent'] for r in e['rows']]
    assert pct==[['0.0010829054','0.0010829055'],['0.4533528477','0.4533528478']]
    for row in e['rows']:
        assert F(row['s'][1])<F(row['t'][0])<F(row['t'][1])<F(row['T'][0])
        assert F(row['saving'][1])<F(row['best_two'][0])
    longtex=(root/'complete.tex').read_text('utf8')
    assert longtex.startswith(tex.split(r'\end{document}')[0].rstrip())
    assert longtex.count(r'\page{')==20
    for z in ['交替覆盖的精确分界','为什么侧数仍会趋向无穷','第三侧何时开始降低固定目标的成本']+t['X3']+[a['s'],c['s']]:
        assert z in longtex and z in html,z
    full=(root/'complete.pdf').read_bytes()
    assert full.startswith(b'%PDF-') and b'%%EOF' in full[-72:] and len(full)>len(pdf)
    return dict(files=len(files),checks=scripts,equations=html.count('class="katex"'),
                accepted=sum(v['accepted'] for v in cert),outside=sum(v['outside'] for v in cert),
                X3=t['X3'],percent=pct,scope='Interval arithmetic and document checks only. The proof requires independent review.')
if __name__=='__main__':print(json.dumps(main(),indent=2))
