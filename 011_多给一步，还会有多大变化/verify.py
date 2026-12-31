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
    assert html.count('<article id=')==20 and html.count('class="katex"')==539
    ids=re.findall(r' id="([^"]+)"',html)
    assert len(set(ids))==len(ids)
    assert '<article id="c14">' in html and '原始增量与平方调整后的增量' in html.split('<article id="c14">')[1].split('</article>')[0]
    for s in [html]:
        for link in re.findall(r' href="([^"]+)"',s):
            link,_,frag=link.partition('#')
            if frag:assert frag in ids,frag
            if link:assert link in files or link=="SHA256.json",link
    pdf=(root/'paper.pdf').read_bytes()
    tex=(root/'paper.tex').read_text('utf8')
    assert pdf.startswith(b'%PDF-') and b'%%EOF' in pdf[-72:] and len(pdf)>200000
    assert tex.count('\\page{')==17
    for tag in [p+str(i) for p,n in [("J",11),("H",9),("I",5)] for i in range(1,n+1)]:
        assert tex.count('\\tag{'+tag+'}')==1 and tag in html
    scripts=["prefix","scaled","moments","large","series","overlap"]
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
    from zipfile import ZipFile
    assert files['finite.zip']=='3aa24b0f11d8929c84715288c8ae5f255b7e58ab1c668b36d177d541d3b48be2'
    with ZipFile(root/'finite.zip') as prev:
        assert prev.testzip() is None
        for name,digest in json.loads(prev.read('SHA256.json')).items():
            assert sha256(prev.read(name)).hexdigest()==digest
        old=json.loads(prev.read('single-results.json'))['rows']
    prefix,scaled,moments,large,series,overlap=results
    assert prefix['steps']==402 and scaled['pairs']==prefix['concavity']==401
    assert scaled['peak']==6 and scaled['rational_constants']=='pass'
    assert moments['first_failure']==16 and len(moments['tests'])==5
    assert all(Q(x)<0 for f in ['signed_difference','witness'] for x in moments[f])
    assert moments['best_error']==['0.0000000000018402628660','0.0000000000018402628662']
    tested=0
    for r in old:
        if r['k']<=402:
            w=prefix['rows'][r['k']-1]
            for key in ['score','coefficient']:
                a,b=map(Q,w[key])
                lo,hi=map(Q,r[key])
                assert 0<a<=lo<=hi<=b and b-a<=Q(2,10**24)
            tested+=1
    assert tested==69
    assert series['orders']==[4,2,4] and series['negative_control']=='detected'
    assert len(overlap['cases'])==10
    assert (root/'increments.png').read_bytes().startswith(b'\x89PNG\r\n\x1a\n')
    assert 'src="increments.png"' in html
    with (root/'increments.csv').open(encoding='utf8',newline='') as f:
        table=list(csv.reader(f))
    assert table==expected()
    example=(root/'table.md').read_text('utf8')
    for i in [1,2,3,4,5,6,7,8,10,16,21,64,100,200,400,401,402]:
        row=table[i]
        for k in (1,2):
            vals=[format(D(u),'.10f') for u in row[k::2]]
            assert ' '+row[0]+'&'+'&'.join(vals) in example
            assert all(t in html and t in tex for t in vals)
    big=(root/'huge.md').read_text('utf8')
    assert [w['G'] for w in large['cases']]==[10**i for i in (4,5,6,8,10,12,15,18)]
    for w in large['cases']:
        g=w['G']
        lo,hi=map(Q,w['gain'])
        assert 0<lo<hi and hi-lo<=Q(2,10**56)
        for v in w['gain']:
            a,b=format(D(v),'.10E').split('E')
            mark=a+'\\times10^{'+str(int(b))+'}'
            assert mark in tex and mark in big and a in html
    return dict(files=len(files),checks=scripts,steps=402,comparisons=401,overlap_with_prior=tested,
                peak=6,moment_failure=16,large_cases=8,largest_G=10**18,
                scope='File integrity and calculation checks. Independent mathematical review remains necessary.')
from pathlib import Path
from decimal import Decimal as D,localcontext
from fractions import Fraction as Q
import csv,json
def expected():
    rows=json.loads((root/'prefix-results.json').read_bytes())['rows']
    v=[(D(0),D(0))]+[tuple(map(D,w['coefficient'])) for w in rows]
    out=[['G','C_lower','C_upper','gain_lower','gain_upper','scaled_lower','scaled_upper']]
    with localcontext() as ctx:
        ctx.prec=50
        for i,((a,b),(c,d)) in enumerate(zip(v,v[1:]),1):
            out.append([str(i)]+[format(y,'f') for y in [a,b,c-b,d-a,i*i*(c-b),i*i*(d-a)]])
    return out

if __name__=='__main__':print(json.dumps(main(),indent=2))
