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
    scripts=["projection_test", "blocks_test", "pair_test", "balance_test", "viewer_test", "flat_test"]
    assert s.count('<article id=')==25 and s.count('class="katex"')==715
    assert len(ids)==len(re.findall(r' id="([^"]+)"',s))
    page=(root/'calculator.html').read_text('utf8')
    assert not re.search(r' (src|href)="(?:https?:|data:|//)',page)
    for link in re.findall(r' href="([^"]+)"',page):assert link in files
    tex=(root/'exact.tex').read_text('utf8')
    pdf=(root/'exact.pdf').read_bytes()
    assert tex.count('\\page{')==19 and len(pdf)>100000
    prior=(root/'frontier.pdf').read_bytes()
    assert prior.startswith(b'%PDF-') and b'%%EOF' in prior[-64:] and len(prior)>100000
    assert pdf.startswith(b'%PDF-') and b'%%EOF' in pdf[-64:]
    assert not re.search(r'(?m)^\$$',tex)
    supp=(root/'flat.tex').read_text('utf8')
    appendix=(root/'flat.pdf').read_bytes()
    assert supp.count('\\page{')==3 and len(appendix)>100000
    assert appendix.startswith(b'%PDF-') and b'%%EOF' in appendix[-64:]
    for doc,prefix,N in [(tex,'R',14),(supp,'S',3)]:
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
    a,b,c,d,e,f=[load(n+'-results.json')['counts'] for n in scripts]
    assert (a['cases'],a['intervals'],a['tail_checks'])==(1078,53592,375144)
    assert (b['full_starts'],b['rectangular'],b['multiple_blocks'],b['rank_rounding'])==(5346,324,405,1080)
    assert (c['exact_examples'],c['real_challenges'],c['complex_challenges'])==(4,800,800)
    assert (d['balanced_cases'],d['same_cases'],d['mixed_cases'])==(282,66,66)
    assert (e['interactive'],e['extra_layouts'],e['decimal_pairs'])==(1066,585,8)
    assert (f['real'],f['complex'],f['pairs'],f['single'],f['cuts'])==(336,336,210,210,6180)
    from fractions import Fraction
    for row in load('pair_test-results.json')['examples']:
        for key in ('V','D','R','q'):
            l,r=map(Fraction,row['rational_enclosures'][key])
            assert 0<l<=r and r-l<=Fraction(1,10**18)
    return dict(files=len(files),checks=scripts,equations=s.count('class="katex"'),
        cuts=f['cuts'],tail_tests=a['tail_checks'],interactive=e['interactive'],exact_cases=c['exact_examples'],
        scope='Finite checks only. No formal proof, independent review or priority claim.')
if __name__=='__main__':print(json.dumps(main(),indent=2))
