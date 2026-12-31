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
    assert html.count('<article id=')==21 and html.count('class="katex"')==470
    ids=re.findall(r' id="([^"]+)"',html)
    assert len(set(ids))==len(ids)
    assert '<article id="c18">' in html and '五个目标下所需的最少侧数' in html.split('<article id="c18">')[1].split('</article>')[0]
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
        tag="F"+str(i)
        assert tex.count('\\tag{'+tag+'}')==1 and tag in html
    scripts=["regions","recheck","grid"]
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
    from zipfile import ZipFile
    with ZipFile(root/'previous.zip') as prev:
        assert prev.testzip()==None
        for key,digest in json.loads(prev.read('SHA256.json')).items():
            assert sha256(prev.read(key)).hexdigest()==digest
        legacy=json.loads(prev.read('examples-results.json'))
    assert files['previous.zip']=='606f87067b388d136ad7e2c981f9ea119a139cdd7c4679cb76886b2e12ee9fc0'
    reg,audit,grid=results
    dom=list(reg['domains'].values())
    assert [v['accepted'] for v in dom]==[21,15,330,945]
    assert all(Q(v['min_lower'])>0 for v in dom)
    assert audit['cells']==[33,17,3183,1405]
    assert grid['full_search_controls']==5
    rows=[(14,3,'253.217818','253.217834','266.990','.00294'),
          (20,3,'893.204739','893.205010','908.868','8.295'),
          (50,4,'18378.239','18378.252','18427.201','2.594'),
          (100,4,'162134.249','162134.437','162199.718','733.98'),
          (1000,5,'179064930','179065230','179065835','27020')]
    out={}
    assert len(grid['runs'])==5
    for (X,n,L,H,C,D),run in zip(rows,grid['runs']):
        assert X==run['X'] and run['K']=={14:16384,1000:20480}.get(X,8192)
        for value in (L,H,C,D):
            assert value in tex and value in html,value
        assert [r['n'] for r in run['rows']]==[2,3,4,5,6]
        a,b=run['rows'][n-3:n-1]
        lo,hi=map(Q,b['enclosure']);u,v=map(Q,a['enclosure'])
        cert=Q(b['strict_gain_floor'])
        assert Q(L)<lo<=hi<Q(H)<Q(C)<cert
        assert b['saturation_proved'] and u-hi>Q(D)
        assert all(not r['saturation_proved'] for r in run['rows'] if r['n']<n)
        if X==20:
            assert Q('.92014')<100*(1-hi/u)<=100*(1-lo/v)<Q('.92021')
            assert 100*(1-hi/u)>2*Q(legacy['rows'][1]['percent'][1])
        if X==1000:assert cert-hi>605
        out[X]=n
    return dict(files=len(files),checks=scripts,counts=out,accepted=sum(x['accepted'] for x in dom),
                equations=html.count('class="katex"'),scope='Numerical enclosures verified. Analytic reasoning needs review.')
if __name__=='__main__':print(json.dumps(main(),indent=2))
