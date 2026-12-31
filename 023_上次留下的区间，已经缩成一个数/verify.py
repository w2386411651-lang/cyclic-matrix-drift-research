"""Verify the local bundle, then repeat its four sets of checks.
Requires Python 3.12 with the standard library. No online services.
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
        return math.isclose(a,b,rel_tol=1e-7,abs_tol=1e-7)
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
    assert html.count('<article id=')==22 and html.count('class="katex"')==381
    ids=re.findall(r' id="([^"]+)"',html)
    assert len(set(ids))==len(ids)
    assert '<article id="c19">' in html and '结论放回原来的问题' in html.split('<article id="c19">')[1].split('</article>')[0]
    for s in [html]:
        for link in re.findall(r' href="([^"]+)"',s):
            link,_,frag=link.partition('#')
            if frag:assert frag in ids,frag
            if link:assert link in files or link=="SHA256.json",link
    pdf=(root/'limit.pdf').read_bytes()
    tex=(root/'limit.tex').read_text('utf8')
    assert pdf.startswith(b'%PDF-') and b'%%EOF' in pdf[-72:] and len(pdf)>200000
    assert tex.count('\\page{')==18
    for i in range(1,19):
        tag="L"+str(i)
        assert tex.count('\\tag{'+tag+'}')==1 and tag in html
    scripts=["tables_test","audit_test","scalar_test","cert_test"]
    results=[]
    for s in scripts:
        cmd=[sys.executable,'-I','-B','-X','utf8',s+'.py']
        r=subprocess.run(cmd,cwd=root,
                         capture_output=True,encoding='utf8')
        if r.returncode:raise RuntimeError(s+' '+r.stderr)
        x=json.loads(r.stdout)
        ref=data(s+'-results.json')
        assert x['status']=='pass' and compare(x,ref),s
        results.append(x)
    a,b,c,d=results
    assert len(a["rows"])==b["cases"]==23 and b["rows"]==190081
    assert b["boundary_cases"]==8 and b["counted_rows"]==b["rows"]
    assert c["checked"]==7977 and c["max_identity_error"]<1e-7
    assert d["C_1e16"]==[83417475051040868,83417475051040869]
    assert d["K_1e16"]==[31958837794448937,31958837794448938]
    assert d["rows"][-1]["value_1e11"]==[834172363902,834172363903]
    return dict(files=len(files),checks=scripts,equations=html.count('class="katex"'),
                tables=b["cases"],rows=b["rows"],boundary_cases=b["boundary_cases"],
                one_side_tests=c["checked"],peak=d["rows"][-1]["G"],
                scope="Internal finite checks. No independent peer review or priority claim.")
if __name__=='__main__':print(json.dumps(main(),indent=2))
