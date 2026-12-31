"""Execute the actual offline example and compare derivative-based optimization
to an independent ternary search using only function values. Node.js and Python.
"""
import math,json,subprocess,re
from pathlib import Path
from itertools import product
src=Path('example.html').read_text(encoding="utf8")
script=src.split('<script>')[1].split('</script>')[0]
elements={s:{} for s in re.findall(r' id="(.*?)"',src)}
assert not re.search(r'https?://|fetch\(|XMLHttpRequest',src)
for i,x in re.findall(r'<input id="(\w+)" [^>]+value="(\d+)"',src):
    elements[i]['value']=x
fixtures=list(product([3,4,5,8,10,17,20,55,76,129,200,501,1001], [.002,.005,.01,.025,.05,.1,.2,.25], [2,3,12,64]))
test='const elements='+json.dumps(elements)+';'+"""
for (const e of Object.values(elements))e.addEventListener=(name,f)=>e[name]=f
const document={getElementById:id=>elements[id]};
"""+script+"""
const result=[];
for(const [k,t,n] of """+json.dumps(fixtures)+"""){
  const ans=solve(k,t,n);
  if(!(ans.loss>=0&&ans.loss<1.01&&ans.percent>0))throw Error('range');
  result.push(ans);
}
for(let i=2;i<=250;i++){
  elements.t.value=i;
  elements.t.input();
  if(!elements.chart.innerHTML.includes('circle')||/NaN|undefined|Infinity/.test(elements.chart.innerHTML))throw Error('plot');
}
for(const key of ['long','short','reset']){
  elements[key].onclick();
  if(+elements.k.value!==(key==='long'?501:5))throw Error(key);
}
console.log(JSON.stringify(result));
"""
result=json.loads(subprocess.run(['node','-'],input=test.encode(),check=True,capture_output=True).stdout)
err=0.
for (k,t,n),v in zip(fixtures,result,strict=True):
    s=1-t
    H=2*s*s+t*t*(1-s*s)**2
    mu=(math.sqrt(H+2*s*s)-t*(1-s*s))/2
    def objective(x):
        return s*s*((x/(s*s))**((k-2)/(k-1)))+math.sqrt(H-x*x)
    a=s*s;b=mu
    for j in range(100):
        x=(a*2+b)/3;y=(b*2+a)/3
        if objective(x)>objective(y):b=y
        else:a=x
    D=n-2+max(s+mu,objective((a+b)/2))
    V=n-2+math.sqrt(H+2*s*s)
    err=max(err,abs(v["V"]-V),abs(v["D"]-D),abs(v['percent']-100*(V/D-1)))
assert err<1e-10
print(json.dumps(dict(status='pass',comparisons=len(result),curve_checks=249,
                      max_error=err,default=result[fixtures.index((5,.05,3))]),indent=2))
