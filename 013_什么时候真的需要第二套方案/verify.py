"""Verify the local bundle, then repeat its six sets of checks.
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
    assert html.count('<article id=')==21 and html.count('class="katex"')==965
    ids=re.findall(r' id="([^"]+)"',html)
    assert len(set(ids))==len(ids)
    assert '<article id="c13">' in html and '一张能逐行复算的最短清单' in html.split('<article id="c13">')[1].split('</article>')[0]
    for s in [html]:
        for link in re.findall(r' href="([^"]+)"',s):
            link,_,frag=link.partition('#')
            if frag:assert frag in ids,frag
            if link:assert link in files or link=="SHA256.json",link
    pdf=(root/'paper.pdf').read_bytes()
    tex=(root/'paper.tex').read_text('utf8')
    assert pdf.startswith(b'%PDF-') and b'%%EOF' in pdf[-72:] and len(pdf)>200000
    assert tex.count('\\page{')==18
    for tag in ["U"+str(i) for i in range(1,15)]+["A"+str(i) for i in range(1,12)]:
        assert tex.count('\\tag{'+tag+'}')==1 and tag in html
    scripts=["critical","witness","splitcheck","two","fourmid","growth"]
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
    assert files['previous.zip']=='4c4435802725bca8c3a70a9fdad0e9cdad7647b46cee7e5f6ad754d0777ec980'
    with ZipFile(root/'previous.zip') as prev:
        assert prev.testzip() is None
        for name,digest in json.loads(prev.read('SHA256.json')).items():
            assert sha256(prev.read(name)).hexdigest()==digest
    crit,example,split,two,more,growth=results
    sequence=[x['minimum_rows'] for x in crit['samples']]
    assert sequence==[9,11,21,39,71,128,411]
    th={r['n']:list(map(Q,r['X'])) for r in crit['thresholds']}
    assert th[20][0]>Q('3.001')>th[21][1]
    assert len(th)==16
    last=4
    for n,(lo,hi) in th.items():
        assert 3<lo<hi<last and hi-lo<=Q(2,10**24)
        last=lo
        if n in (9,10,12,16,20,21,32,64,100,1000):
            term='3.'+str((lo-3)*10**12//1).zfill(12)
            assert term in tex and term in html,term
    assert len(example['cases'])==2
    for r,n in zip(example['cases'],(21,9)):
        assert len(r['rows'])==r['n']==n
        assert all(Q(t['slack'])>=0 for t in r['rows'])
        assert Q(r['J'][1])<Q(r['K'][0])
        assert Q(r['deficit'][0])>0
        if n==21:
            assert all(t['end'] in tex and t['end'] in html for t in r['rows'])
            a,b=map(Q,r['difference'])
            assert Q('0.00000000024882794522')<a<b<Q('0.00000000024882794523')
    assert split['tests']==4836 and split['below_nine']==3328
    assert two['medium_total']==112466 and more['accepted']==299109
    assert all(str(n) in tex and str(n) in html for n in (112466,299109))
    pair={'AABA','ABAA','ABBA','ABAB'}
    multi={'ABAC','ABCA','ABCB'}
    assert all({j['word'] for j in q['summary']}==pair for q in two['ranges'])
    assert {(r['word'],r['mode']) for r in more['cases']}==(
        {(s,'base') for s in pair|multi}|{(s,'spare') for s in multi}|
        {('ABCA','tail'),('ABCB','tail')})
    assert sum(v['accepted'] for r in two['ranges'] for v in r['summary'])==112466
    assert sum(v['accepted'] for r in more['cases'] for v in r['ranges'])==299109
    assert all(v['min_margin']>0 for r in two['ranges'] for v in r['summary'])
    assert all(Q(v['min_gap'])>0 for r in more['cases'] for v in r['ranges'])
    assert growth['tests']==sum(len(r['observations']) for r in growth['rows'])==36
    assert all(Q(v['max_error'])<Q(1,10**62) for r in growth['rows'] for v in r['observations'])
    return dict(files=len(files),checks=scripts,boxes=411575,partitions=split['tests'],
                first_failures=sequence,thresholds=len(th),upper_checks=growth['tests'],
                scope='Computational checks only. Analytical arguments need independent review.')
if __name__=='__main__':print(json.dumps(main(),indent=2))
