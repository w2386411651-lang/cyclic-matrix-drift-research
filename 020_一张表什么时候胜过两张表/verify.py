"""Verify the local bundle, then repeat its four sets of checks.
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
    assert html.count('<article id=')==20 and html.count('class="katex"')==291
    ids=re.findall(r' id="([^"]+)"',html)
    assert len(set(ids))==len(ids)
    assert '<article id="c16">' in html and '两个固定节点就能使结论反转' in html.split('<article id="c16">')[1].split('</article>')[0]
    for s in [html]:
        for link in re.findall(r' href="([^"]+)"',s):
            link,_,frag=link.partition('#')
            if frag:assert frag in ids,frag
            if link:assert link in files or link=="SHA256.json",link
    pdf=(root/'chain.pdf').read_bytes()
    tex=(root/'chain.tex').read_text('utf8')
    assert pdf.startswith(b'%PDF-') and b'%%EOF' in pdf[-72:] and len(pdf)>200000
    assert tex.count('\\page{')==16
    for i in range(1,15):
        tag="F"+str(i)
        assert tex.count('\\tag{'+tag+'}')==1 and tag in html
    scripts=["certify","thresholds","examples","audit"]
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
    cert,fracs,ex,audit=results
    assert cert['sets']==74 and cert['highest_G']==8192
    assert cert['max_eta_1e48']<11*10**11
    assert cert['min_margin1_1e9']>690000000
    assert cert['max_upper2_1e9']<95000000 and cert['max_upper3_1e9']<267000000
    assert ex['difference_times_s']=='7/144' and ex['one_row_check']
    assert audit['profiles']==74 and audit['nodes']==29046 and audit['coloured_tests']==19680
    assert fracs['limit_floor30'][:20] in tex
    from decimal import Decimal as D,localcontext
    with localcontext() as ctx:
        ctx.prec=60
        def dec(t,k,s):
            a,b=t[k]
            v=[f"{D(i)/10**s:.9f}" for i in [a,b]]
            assert v[0]==v[1]
            return v[0]
        for t in cert['results']:
            if t['G'] not in {2,3,4,8,16,32,64,128,512,1024,8192}:continue
            row='&'.join([str(t['G']),dec(t,'coefficient_1e24',24),
                          dec(t,'X_1e20',20),dec(t,'K_1e20',20)])
            assert row in tex,row
        for t in fracs['thresholds']:
            row='&'.join([format(D(t['per_10000'])/100,'f')+r'\%',str(t['first_G']),
                          t['previous_floor12'],t['first_floor12']])
            assert row in tex,row
    assert len(fracs['thresholds'])==7
    return dict(files=len(files),checks=scripts,equations=html.count('class="katex"'),
                certified=cert['sets'],peak=cert['highest_G'],nodes=audit["nodes"],
                tests=audit['coloured_tests'],thresholds=[a['first_G'] for a in fracs['thresholds']],
                scope="Internal checks only. Independent peer review and priority not established.")
if __name__=='__main__':print(json.dumps(main(),indent=2))
