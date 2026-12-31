"""Fresh checks for this manuscript. Python 3.12 with NumPy and Node.js. No network access."""
from pathlib import Path
from hashlib import sha256
from urllib.parse import unquote
import sys,subprocess,re,json,math
root=Path(__file__).resolve().parent
def load(name):
    return json.loads((root/name).read_bytes())
def run(name):
    p=root/name
    r=subprocess.run([sys.executable,'-I','-B','-X','utf8',p.name],
                    cwd=p.parent,capture_output=True,encoding='utf8')
    if r.returncode:raise RuntimeError(name+' '+r.stderr)
    return json.loads(r.stdout)
def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    files=load('SHA256.json')
    for name,h in files.items():
        f=(root/name).resolve()
        assert root in f.parents and sha256(f.read_bytes()).hexdigest()==h,name
    s=(root/'proofs.html').read_text('utf8')
    assert not any(t in s for t in ('<script','<iframe','<object','katex-error','EQMATH'))
    assert not re.search(r'url\((?!data:)',s)
    ids=set(re.findall(r' id="([^"]+)"',s))
    for link in re.findall(r' href="([^"]+)"',s):
        if link.startswith('https://'):continue
        if link.startswith('#'):assert link[1:] in ids,link
        else:assert unquote(link) in files or link=='SHA256.json',link
    scripts=["shear_test", "envelope_test", "walks_test", "switch_test", "pooling_test", "linked_test"]
    assert s.count('<article id=')==13 and s.count('class="katex"')==436
    assert len(ids)==len(re.findall(r' id="([^"]+)"',s))
    page=(root/'calculator.html').read_text('utf8')
    assert not re.search(r' (src|href)="(?:https?:|data:|//)',page)
    for link in re.findall(r' href="([^"]+)"',page):assert link in files
    tex=(root/'limits.tex').read_text('utf8')
    pdf=(root/'limits.pdf').read_bytes()
    assert tex.count('\\page{')==11 and len(pdf)>100000
    assert pdf.startswith(b'%PDF-') and b'%%EOF' in pdf[-64:]
    assert not re.search(r'(?m)^\$$',tex)
    for doc,prefix,N in [(tex,'L',23)]:
        doc=doc if prefix=='L' else (root/(doc+'.md')).read_text('utf8')
        for j in range(1,N+1):
            tag=prefix+str(j)
            assert doc.count('\\tag{'+tag+'}')==1 and tag in s,tag
    def compare(x,y):
        if isinstance(x,dict):return x.keys()==y.keys() and all(compare(x[k],y[k]) for k in x)
        if isinstance(x,list):return len(x)==len(y) and all(compare(a,b) for a,b in zip(x,y))
        if isinstance(x,float) and isinstance(y,float):
            return math.isclose(x,y,abs_tol=1e-10,rel_tol=1e-9)
        return x==y
    for n in scripts:
        x=run(n+'.py')
        ref=load(n+'-results.json')
        for z in (x,ref):
            v=z.pop('max_absolute_or_excess')
            assert z['tolerance']==(0 if n=='walks_test' else 1e-8) and v and all(0<=i<=1e-8 for i in v.values())
        assert compare(x,ref) and x['status']=='pass',n
    a,b,c,d,e,f=[load(n+'-results.json')['counts'] for n in scripts]
    assert (a['constructions'],a['exact_trace_scale'],a['random_signed_diagonals'])==(10,1,120)
    assert (b['scalar_points'],b['matrix_cases'],b['summation_cases'])==(79200,49,80)
    assert (c['graphs'],c['simple_cycles'],c['unordered_distinct_pairs'])==(55,2750,154283)
    assert (d['cases'],d['rectangular'],d['gaussian_integer_w4'])==(140,84,3)
    assert (e['inputs'],e['adaptive_constructions'],e['diagonal_realizations'])==(1080,990,2970)
    assert (f['matrix_rings'],f['settings'],f['different_circuits'])==(72,580,379)
    return dict(files=len(files),checks=scripts,equations=s.count('class="katex"'),
        interactive_settings=f['settings'],total_scales=f['scales'],
        graphs=c['graphs'],switch_cases=d['cases'],diagonal_solutions=e['diagonal_realizations'],
        scope='Finite checks only. No formal proof, independent review or priority claim.')
if __name__=='__main__':print(json.dumps(main(),indent=2))
