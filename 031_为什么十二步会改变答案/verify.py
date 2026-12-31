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
    scripts=["counter_test", "geometry_test", "selector_test", "joint_test", "price_test"]
    assert s.count('<article id=')==26 and s.count('class="katex"')==862
    assert len(ids)==len(re.findall(r' id="([^"]+)"',s))
    page=(root/'calculator.html').read_text('utf8')
    assert not re.search(r' (src|href)="(?:https?:|data:|//)',page)
    for link in re.findall(r' href="([^"]+)"',page):assert link in files
    tex=(root/'closure.tex').read_text('utf8')
    pdf=(root/'closure.pdf').read_bytes()
    assert tex.count('\\page{')==18 and len(pdf)>100000
    prior=(root/'hierarchy.pdf').read_bytes()
    assert prior.startswith(b'%PDF-') and b'%%EOF' in prior[-64:] and len(prior)>100000
    assert pdf.startswith(b'%PDF-') and b'%%EOF' in pdf[-64:]
    assert not re.search(r'(?m)^\$$',tex)
    supp=(root/'polynomial.tex').read_text('utf8')
    appendix=(root/'polynomial.pdf').read_bytes()
    assert supp.count('\\page{')==6 and len(appendix)>100000
    assert appendix.startswith(b'%PDF-') and b'%%EOF' in appendix[-64:]
    for doc,prefix,N in [(tex,'G',24),(supp,'P',9)]:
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
    assert (a['exact_small_cases'],a['exact_contractions'],a['exact_tail_caps'],a['sixth_power_certificates'])==(3,36,6,17)
    assert (b['dense_cases'],b['distinct_pairs'],b['disjoint_pairs'],b['all_starts'])==(10,190868,1780,117)
    assert (c['direct_graphs'],c['direct_cycles'],c['direct_triples'],c['parameter_pairs'],c['visible_pairs'])==(56,6856,3093,1521,196)
    assert (d['g22_chains'],d['direct_g23'],d['bounded_branch'])==(72,486,18)
    assert all(d['g23_witness_'+str(i)]==72 for i in range(1,4))
    assert (e['cases'],e['common_tails'],e['allocation_cones'],e['groups'])==(120,47729,68172,9388)
    assert e['rejected_cut_weight']==e['positive_columns'] and e['rejected_raised_u']==e['cases']
    front=(root/'frontier.pdf').read_bytes()
    assert front.startswith(b'%PDF-') and b'%%EOF' in front[-64:] and len(front)>100000
    return dict(files=len(files),checks=scripts,equations=s.count('class="katex"'),
        price_cases=e['cases'],direct_triples=c['direct_triples'],parameter_pairs=c['parameter_pairs'],
        first=load('selector_test-results.json')['first'],exact_cases=a['exact_small_cases'],
        scope='Finite checks only. No formal proof, independent review or priority claim.')
if __name__=='__main__':print(json.dumps(main(),indent=2))
