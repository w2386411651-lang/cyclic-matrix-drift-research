// Local calculation and interaction checks. Run with Node.js.
'use strict';
const fs=require('node:fs'), vm=require('node:vm'), assert=require('node:assert/strict');
const html=fs.readFileSync(__dirname+'/solver.html','utf8');
const code=[...html.matchAll(/<script>([\s\S]*?)<\/script>/g)].map(m=>m[1]);
assert.equal(code.length,2);
const records=JSON.parse(fs.readFileSync(__dirname+'/solution-results.json','utf8'));
const idNames=[...html.matchAll(/ id="([^"]+)"/g)].map(m=>m[1]);
function element(){
  return {events:{},dataset:{},style:{},classList:{toggle(k,b){this[k]=b}},
    setAttribute(k,v){this[k]=v},getAttribute(k){return this[k]},
    addEventListener(k,fn){this.events[k]=fn}};
}
const ids=Object.fromEntries(idNames.map(key=>[key,element()]));
const presets=[...html.matchAll(/<button data-r="([^"]+)"/g)].map(m=>Object.assign(element(),{dataset:{r:m[1]}}));
const phases=Array.from({length:3},element);
const document={getElementById:i=>ids[i],querySelectorAll:s=>s==='[data-r]'?presets:phases};
const window=vm.createContext({document});
code.forEach(src=>vm.runInContext(src,window,{timeout:2000}));
const solve=window.solve;
function check(x,a,tol=2e-11){
  assert(Number.isFinite(x));
  assert(Math.abs(x-Number(a))<=tol*Math.max(1e-13,Math.abs(+a)),[x,a]);
}
let checked=0;
for (const p of records.values){
  const r=p.r==='7/3'?7/3:+p.r;
  if (r>10000)continue;
  let q=solve(r);
  assert.equal(p.branch,q.phase);
  for (const key of ['X','value','alone','K','s','T'])if(p[key])check(q[key],p[key][0]);
  check(q.frac,p.fraction_B[0]);
  if(p.advantage)check(q.gap,(+p.advantage[0]+Number(p.advantage[1]))/2,3e-9);
  checked++;
}
assert.equal(checked,21);
const near=solve(100);
for (let t of [near.r0,near.rStar,near.r1])for(let dx of [-1e-7,0,1e-7]){
  let p=solve(t+dx);
  assert(p.gap>=0 && p.K>0 && p.frac>=0 && p.frac<1);
}
for(let p of presets){
  p.events.click();
  assert.equal(+ids.number.value,+p.dataset.r);
}
let last=-1;
for(let i=0;i<=12000;i+=10){
  ids.range.value=i;
  ids.range.events.input();
  const q=solve(+ids.number.value);
  assert(q.value>last && q.gap>=0 && q.frac>=0 && q.frac<1 && q.K>0);
  assert(!/NaN|Infinity|undefined/.test(ids.aPlot.innerHTML+ids.bPlot.innerHTML));
  assert.equal(phases.filter(t=>t.classList.active).length,1);
  check(parseFloat(ids.propB.textContent),q.frac*100,5.1e-6);
  check(parseFloat(ids.cost.textContent),q.K,5.1e-8);
  check(q.value,(q.r-1)*q.X-q.EA-q.EB);
  last=q.value;
}
ids.number.valueAsNumber=0.8;ids.number.events.input();
assert.equal(ids.number['aria-invalid'],'true');
ids.number.events.blur();
assert.equal(ids.number['aria-invalid'],'false');
console.log(JSON.stringify({status:'pass',checked,slider:1201,buttons:presets.length}));
