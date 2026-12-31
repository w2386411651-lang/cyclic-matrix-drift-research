"""Verify the local bundle, then repeat its five sets of checks.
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
    assert html.count('<article id=')==24 and html.count('class="katex"')==464
    ids=re.findall(r' id="([^"]+)"',html)
    assert len(set(ids))==len(ids)
    assert '<article id="c20">' in html and '只移动中点，最低成本也会跳变' in html.split('<article id="c20">')[1].split('</article>')[0]
    for s in [html]:
        for link in re.findall(r' href="([^"]+)"',s):
            link,_,frag=link.partition('#')
            if frag:assert frag in ids,frag
            if link:assert link in files or link=="SHA256.json",link
    pdf=(root/'paper.pdf').read_bytes()
    tex=(root/'paper.tex').read_text('utf8')
    assert pdf.startswith(b'%PDF-') and b'%%EOF' in pdf[-72:] and len(pdf)>200000
    assert tex.count('\\page{')==20
    for i in range(1,24):
        tag="D"+str(i)
        assert tex.count('\\tag{'+tag+'}')==1 and tag in html
    scripts=["free3","freeaudit","free3extra","sharp","envelope"]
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
    from fractions import Fraction as Q
    two,audit,extra,sharp,env=results
    assert [u['accepted'] for u in results[:3]]==[8019,5925,10714]
    for t in results[:3]:
        assert sum(r['accepted'] for r in t['ranges'])==t['accepted']
        assert str(t['accepted']) in tex and str(t['accepted']) in html
        for r in t['ranges']:
            assert Q(r.get('min_margin',r.get('strict_margin_floor')))>0
    assert sum(r['outside'] for r in audit['ranges'])==16
    assert max(r['max_depth'] for r in two['ranges'])==31
    assert env['tests']==9207 and Q(env['peak_error'])<Q(1,10**52)
    w=sharp['witnesses']
    assert len(w)==4 and len(env['examples'])==2
    for r in w:
        assert len(r['cases'])==13
        assert Q(r['jump']['ratio'][0])>1
        assert Q(r['ratio'][0])>1
        assert Q(r['ABB_lower'])>Q(r['K'][1])
    for ref,dec in zip(w,env['examples']):
        assert ref['X']==dec['X']
        for k in ('J','K'):
            lo,hi=map(Q,ref[k])
            assert lo<=Q(dec[k])<=hi
    assert Q(w[1]['AB_shortfall'])==Q(1,28)
    assert Q('5.247485')<Q(w[1]['ratio'][0])<Q('5.2474855')
    assert Q('573.617460')<Q(w[1]['jump']['JK_at'][0])<Q('573.6174605')
    assert Q(w[3]['AB_shortfall'])==Q(1,10**20)
    assert Q(w[3]['ratio'][1])<Q(sharp['suprema'][0]['ratio'][0])
    for value in w[3]['ratio']+[r['ratio'][0] for r in sharp['suprema']]:
        assert value in tex and value in html
    assert [r['X'] for r in sharp['suprema']]==[64,100,1000]
    return dict(files=len(files),checks=scripts,accepted=[u['accepted'] for u in results[:3]],
                schedules=env['tests'],equations=html.count('class="katex"'),
                scope='Computational checks only. The analysis still needs independent review.')
if __name__=='__main__':print(json.dumps(main(),indent=2))
