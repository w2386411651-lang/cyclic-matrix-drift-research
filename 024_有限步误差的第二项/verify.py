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
    assert html.count('<article id=')==23 and html.count('class="katex"')==453
    ids=re.findall(r' id="([^"]+)"',html)
    assert len(set(ids))==len(ids)
    assert '<article id="c20">' in html and '这项结果能回答什么' in html.split('<article id="c20">')[1].split('</article>')[0]
    for s in [html]:
        for link in re.findall(r' href="([^"]+)"',s):
            link,_,frag=link.partition('#')
            if frag:assert frag in ids,frag
            if link:assert link in files or link=="SHA256.json",link
    pdf=(root/'edge.pdf').read_bytes()
    tex=(root/'edge.tex').read_text('utf8')
    assert pdf.startswith(b'%PDF-') and b'%%EOF' in pdf[-72:] and len(pdf)>200000
    assert tex.count('\\page{')==19
    for i in range(1,21):
        tag="B"+str(i)
        assert tex.count('\\tag{'+tag+'}')==1 and tag in html
    scripts=["tables_test","audit_test","profile_test","cert_test"]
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
    assert len(a["rows"])==b["cases"]==23 and b["rows"]==368894
    assert b["boundary_cases"]==8 and b["counted_rows"]==b["rows"]
    assert c["variations"]==16 and c["worst_identity_error"]<1e-10
    assert d["C_1e16"]==[83417475051040868,83417475051040869]
    assert d["K_1e16"]==[31958837794448937,31958837794448938]
    assert d["J_1e14"]==[1460390510617952,1460390510617953]
    assert d["B_1e14"]==[205576855605465,205576855605466]
    assert d["rows"][-2]["value_1e11"]==[834172356439,834172356440]
    assert d["paired"][-1]["gain_over_gap_1e9"]==[2200868,2200869]
    assert d["paired"][-1]["gain_over_residual_1e6"]==[151298,151299]
    assert len(d["paired"])==7
    for new,old in zip(d["rows"][::2],d["rows"][1::2],strict=True):
        assert new["corrected"] and not old["corrected"] and new["G"]==old["G"]
        def fmt(t):
            lo,hi=t["scaled_remainder_1e6"]
            val=f"{lo/1e6:.4f}"
            assert val==f"{hi/1e6:.4f}"
            return val
        row="&".join(map(str,[new["G"],fmt(old),fmt(new),*new["outside"]]))
        assert row in tex,row
    return dict(files=len(files),checks=scripts,equations=html.count('class="katex"'),
                tables=b["cases"],rows=b["rows"],boundary_cases=b["boundary_cases"],
                paired=len(d["paired"]),profile_tests=c["variations"],peak=d["rows"][-1]["G"],
                scope="Internal finite checks. No independent peer review or priority claim.")
if __name__=='__main__':print(json.dumps(main(),indent=2))
