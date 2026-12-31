"""Verify the local bundle, then repeat its four sets of checks.
Requires Python with NumPy. No online services.
"""
from pathlib import Path
from hashlib import sha256
import sys,json,math,subprocess,re
root=Path(__file__).resolve().parent

def data(f):
    return json.loads((root/f).read_bytes())

def compare(a,b):
    if isinstance(a,dict):
        return a.keys()==b.keys() and all(compare(a[k],b[k]) for k in a)
    if isinstance(a,list):
        return len(a)==len(b) and all(compare(x,y) for x,y in zip(a,b))
    if isinstance(a,float) and isinstance(b,float):
        return math.isclose(a,b,rel_tol=1e-9,abs_tol=1e-9)
    return a==b

def main():
    if not __debug__:raise RuntimeError("Enable assertions")
    files=data("SHA256.json")
    for name,checksum in files.items():
        p=(root/name).resolve()
        assert root in p.parents and sha256(p.read_bytes()).hexdigest()==checksum,name
    html=(root/'proofs.html').read_text('utf8')
    assert not any(t in html for t in ('<script','<iframe','<object','katex-error','EQMATH'))
    assert not re.search(r'url\((?!data:)',html)
    assert html.count('<article id=')==19 and html.count('class="katex"')==471
    ids=re.findall(r' id="([^"]+)"',html)
    assert len(set(ids))==len(ids)
    assert '<article id="c16">' in html and '用两种排除方式夹住同一个最优值' in html.split('<article id="c16">')[1].split('</article>')[0]
    for s in [html]:
        for link in re.findall(r' href="([^"]+)"',s):
            link,_,frag=link.partition('#')
            if frag:assert frag in ids,frag
            if link:assert link in files or link=="SHA256.json",link
    pdf=(root/'ratio.pdf').read_bytes()
    tex=(root/'ratio.tex').read_text('utf8')
    assert pdf.startswith(b'%PDF-') and b'%%EOF' in pdf[-72:] and len(pdf)>200000
    assert tex.count('\\page{')==15
    for i in range(1,15):
        tag="R"+str(i)
        assert tex.count('\\tag{'+tag+'}')==1 and tag in html
    scripts=["exact_test","support_test","partition_test","buffer_test"]
    results=[]
    for s in scripts:
        r=subprocess.run([sys.executable,'-I','-B','-X','utf8',s+'.py'],cwd=root,
                         capture_output=True,encoding='utf8')
        if r.returncode:raise RuntimeError(s+' '+r.stderr)
        x=json.loads(r.stdout)
        ref=data(s+'-results.json')
        assert x['status']=='pass' and compare(x,ref),s
        results.append(x)
    a,b,c,d=results
    assert a['lower_floor_1e12']==5022610706 and a['upper_ceiling_1e12']==5022634528
    assert b['counts']['parameters']==28224 and c['counts']['partitions']==27456
    assert c['counts']['tails']==10080 and d['counts']['mixed']==518
    return dict(files=len(files),checks=scripts,equations=html.count('class="katex"'),
                integer_enclosure_times_1e12=[a['lower_floor_1e12'],a['upper_ceiling_1e12']],
                switch=b['counts'],partitions=c['counts'],mixed=d['counts'],
                scope="Internal finite checks. No independent peer review or priority claim.")
if __name__=='__main__':print(json.dumps(main(),indent=2))
