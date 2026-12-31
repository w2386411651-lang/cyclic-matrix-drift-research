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
    scripts=["cycle_test", "gap_test", "finite_test", "paired_test", "six_test"]
    assert s.count('<article id=')==14 and s.count('class="katex"')==740
    assert len(ids)==len(re.findall(r' id="([^"]+)"',s))
    page=(root/'calculator.html').read_text('utf8')
    assert not re.search(r' (src|href)="(?:https?:|data:|//)',page)
    for link in re.findall(r' href="([^"]+)"',page):assert link in files
    tex=(root/'cyclic.tex').read_text('utf8')
    pdf=(root/'cyclic.pdf').read_bytes()
    assert tex.count('\\page{')==8 and len(pdf)>100000
    assert pdf.startswith(b'%PDF-') and b'%%EOF' in pdf[-64:]
    assert not re.search(r'(?m)^\$$',tex)
    for doc,prefix,N in [(tex,'Cy',15),('six','Si',11),('paired','Pa',12)]:
        doc=doc if prefix=='Cy' else (root/(doc+'.md')).read_text('utf8')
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
            assert z['tolerance']==1e-8 and v and all(0<=i<=1e-8 for i in v.values())
        assert compare(x,ref) and x['status']=='pass',n
    a,b,c,d,e=[load(n+'-results.json')['counts'] for n in scripts]
    assert (a['constructions'],a['segments_recomputed'],a['independent_random_cycles'])==(504,2835,480)
    assert (b['exact_recovered_segments'],b['exact_ratio_bound'],b['Cy12_feasible_diagonals'])==(38,1,216)
    assert (c['constructed'],c['complex'],c['windows'],c['small_exact_segments'])==(312,400,5616,6)
    assert (d['comparisons'],d['chain_pairs_enumerated'],d['full_grid_cases'])==(1802,2165,13)
    assert (e['matrix_triples'],e['squared_tail_checks'])==(41,1818)
    return dict(files=len(files),checks=scripts,equations=s.count('class="katex"'),
        constructed_cycles=a['constructions'],exact_segments=b['exact_recovered_segments'],
        interactive_settings=c['constructed'],interactive_windows=c['windows'],
        scope='Finite checks only. No formal proof, independent review or priority claim.')
if __name__=='__main__':print(json.dumps(main(),indent=2))
