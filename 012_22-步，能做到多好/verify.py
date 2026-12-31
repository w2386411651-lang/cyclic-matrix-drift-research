"""Verify the local bundle, then repeat its three sets of checks.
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
    assert html.count('<article id=')==19 and html.count('class="katex"')==473
    ids=re.findall(r' id="([^"]+)"',html)
    assert len(set(ids))==len(ids)
    assert '<article id="c15">' in html and '有限步数的可复算数值' in html.split('<article id="c15">')[1].split('</article>')[0]
    for s in [html]:
        for link in re.findall(r' href="([^"]+)"',s):
            link,_,frag=link.partition('#')
            if frag:assert frag in ids,frag
            if link:assert link in files or link=="SHA256.json",link
    pdf=(root/'paper.pdf').read_bytes()
    tex=(root/'paper.tex').read_text('utf8')
    assert pdf.startswith(b'%PDF-') and b'%%EOF' in pdf[-72:] and len(pdf)>200000
    assert tex.count('\\page{')==16
    for tag in ["M"+str(i) for i in range(1,16)]+["S"+str(i) for i in range(1,7)]:
        assert tex.count('\\tag{'+tag+'}')==1 and tag in html
    scripts=["single","rebuild","proofcheck"]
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
    from decimal import Decimal as D,localcontext
    from zipfile import ZipFile
    import csv
    assert files['repair.zip']=='4bb4401b74c0aead364668d0f2875edd15d54a422fd53faef7c27061fac9834f'
    with ZipFile(root/'repair.zip') as prev:
        assert prev.testzip() is None
        for name,digest in json.loads(prev.read('SHA256.json')).items():
            assert sha256(prev.read(name)).hexdigest()==digest
        old=json.loads(prev.read('cert_test-results.json'))
    single,rebuild,dual=results
    rows=single['rows']
    assert [w['k'] for w in rows]==list(range(1,65))+[69,96,128,248,256,512,931,1024,2048,3598]
    assert rebuild['cases']==len(rows)==74 and rebuild['rows']==sum(w['k'] for w in rows)==10990
    assert all(Q(rebuild[k])<Q(1,10**70) for k in ('worst_endpoint','worst_stationarity'))
    assert len(rebuild['improvement_over_old'])==5
    assert dual['partitions']==12163 and dual['strict']==7355 and dual['outside']==3922
    assert Q(dual['bound'])>Q(59,25)
    assert (root/'comparison.png').read_bytes().startswith(b'\x89PNG\r\n\x1a\n')
    assert 'src="comparison.png"' in html
    fields=['coefficient','X','E','beta']
    with (root/'coefficients.csv').open(encoding='utf8',newline='') as f:
        table=list(csv.reader(f))
    assert len(table)==75 and len(table[0])==10
    chosen=[2,3,4,5,8,16,21,22,32,64,70,249,932,2049,3599]
    num=(root/'numbers.md').read_text('utf8')
    last=Q(0)
    for r,record in zip(rows,table[1:]):
        k=r['k']
        assert r['G']==k+1 and len(r['q'])==k and r['q'][0]==['1','1']
        assert record==[str(k+1),str(k)]+[s for f in fields for s in r[f]]
        lo,hi=map(Q,r['coefficient'])
        assert last<lo<=hi and hi-lo<=Q(2,10**42)
        last=hi
        if k+1 in chosen:
            words=[]
            for f in fields[:3]:
                a,b=[format(D(t),'.10f') for t in r[f]]
                assert a==b and a in tex and a in html
                words.append(a)
            assert str(k+1)+'&'+'&'.join(words) in num
    vals={r['G']:r['coefficient'] for r in rows}
    with localcontext() as ctx:
        ctx.prec=60
        assert old['rows'][0]['G']==22
        for new,oldv in zip(vals[22],old['rows'][0]['value_1e11'][::-1]):
            assert format(D(new)-D(oldv)/10**11,'.8f')=='0.06002504'
            assert format(D(new),'.8f')=='6.62506940'
            assert format(D(oldv)/10**11,'.8f')=='6.56504436'
        for u,v in zip(vals[22],vals[21][::-1]):
            assert format(D(u)-D(v),'.8f')=='0.01299020'
    assert last<Q(old['C_1e14'][0],10**14)
    return dict(files=len(files),checks=scripts,certificates=len(rows),endpoints=rebuild['rows'],
                partitions=dual['partitions'],printed_cases=len(chosen),prior_bundle_verified=True,
                scope='Checks of calculations and files only. The proofs have not undergone independent peer review.')
if __name__=='__main__':print(json.dumps(main(),indent=2))
