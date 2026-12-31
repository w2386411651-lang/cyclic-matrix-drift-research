"""Verify the local bundle, then repeat its four sets of checks.
Requires Python with NumPy and SciPy. No online services.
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
    assert html.count('<article id=')==26 and html.count('class="katex"')==614
    ids=re.findall(r' id="([^"]+)"',html)
    assert len(set(ids))==len(ids)
    assert '<article id="c23">' in html and '如何把结论放回原来的问题' in html.split('<article id="c23">')[1].split('</article>')[0]
    for s in [html]:
        for link in re.findall(r' href="([^"]+)"',s):
            link,_,frag=link.partition('#')
            if frag:assert frag in ids,frag
            if link:assert link in files or link=="SHA256.json",link
    pdf=(root/'width.pdf').read_bytes()
    tex=(root/'width.tex').read_text('utf8')
    assert pdf.startswith(b'%PDF-') and b'%%EOF' in pdf[-72:] and len(pdf)>200000
    assert tex.count('\\page{')==22
    for i in range(1,26):
        tag="W"+str(i)
        assert tex.count('\\tag{'+tag+'}')==1 and tag in html
    scripts=["exact_test","branch_test","list_test","lift_test"]
    results=[]
    for s in scripts:
        cmd=[sys.executable,'-I','-B','-X','utf8',s+'.py']
        if s=='branch_test':cmd.extend(sys.argv[1:])
        r=subprocess.run(cmd,cwd=root,
                         capture_output=True,encoding='utf8')
        if r.returncode:raise RuntimeError(s+' '+r.stderr)
        x=json.loads(r.stdout)
        ref=data(s+'-results.json')
        assert x['status']=='pass' and compare(x,ref),s
        results.append(x)
    a,b,c,d=results
    assert len(a['rows'])==7 and all(x['scaled_coefficient']=='9/5' for x in a['rows'])
    assert all(x['gap_vs_three_sites_floor_1e40']>0 for x in a['rows'])
    assert sum(x['total'] for x in b['rows'])==972
    assert sum(x['feasible'] for x in b['rows'])==252
    assert c['random_checks']==500 and c['tables'][-1]['floor_1e9']==8338817978
    assert d['total']==204 and max(row[-1]['error'] for row in d['suites'])<.0043
    return dict(files=len(files),checks=scripts,equations=html.count('class="katex"'),
                rational_cases=len(a['rows']),lp_branches=sum(x['total'] for x in b['rows']),
                random_tables=c['random_checks'],large_table=c['tables'][-1]['floor_1e9'],
                matrix_windows=d['total'],
                scope="Internal finite checks. No independent peer review or priority claim.")
if __name__=='__main__':print(json.dumps(main(),indent=2))
