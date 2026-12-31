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
    assert html.count('<article id=')==33 and html.count('class="katex"')==1182
    ids=re.findall(r' id="([^"]+)"',html)
    assert len(set(ids))==len(ids)
    assert '<article id="c27">' in html and '哪些旧结论应当停用' in html.split('<article id="c27">')[1].split('</article>')[0]
    for s in [html]:
        for link in re.findall(r' href="([^"]+)"',s):
            link,_,frag=link.partition('#')
            if frag:assert frag in ids,frag
            if link:assert link in files or link=="SHA256.json",link
    pdf=(root/'repair.pdf').read_bytes()
    tex=(root/'repair.tex').read_text('utf8')
    assert pdf.startswith(b'%PDF-') and b'%%EOF' in pdf[-72:] and len(pdf)>200000
    assert tex.count('\\page{')==26
    for i in range(1,21):
        tag="Y"+str(i)
        assert tex.count('\\tag{'+tag+'}')==1 and tag in html
    scripts=["tables_test","audit_test","counter_test","cert_test"]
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
    assert len(a["rows"])==b["cases"]==8 and b["rows"]==298181
    assert len(c["examples"])==8 and sum(u["windows"] for u in c["examples"])==120
    assert c["integer_cases"]==4647
    assert d["C_1e14"]==[684862706889684,684862706889685]
    assert d["K_1e14"]==[290141353103309,290141353103310]
    assert d["J_1e14"]==[840543723427677,840543723427678]
    assert d["B_1e14"]==[130330743155023,130330743155024]
    assert d["rows"][-1]["value_1e11"]==[684861398602,684861398603]
    for t in d["rows"]:
        def fmt(which,power,decimal):
            lo,hi=t[which]
            val=f"{lo/10**power:.{decimal}f}"
            assert val==f"{hi/10**power:.{decimal}f}",(lo,hi,which)
            return val
        row="&".join(map(str,[t["G"],fmt("value_1e11",11,8),fmt("scaled_gap_1e8",8,5),
                    fmt("scaled_remainder_1e6",6,4),*t["outside"]]))
        assert row in tex,row
    return dict(files=len(files),checks=scripts,equations=html.count('class="katex"'),
                tables=b["cases"],rows=b["rows"],integer_cases=c["integer_cases"],
                counterexamples=len(c["examples"]),peak=d["rows"][-1]["G"],
                scope="Internal finite checks. No independent peer review or priority claim.")
if __name__=='__main__':print(json.dumps(main(),indent=2))
