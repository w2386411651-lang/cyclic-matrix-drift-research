const fs=require('node:fs'),vm=require('node:vm'),assert=require('node:assert/strict');
const read=f=>fs.readFileSync(__dirname+'/'+f,'utf8');
const records=JSON.parse(read('witness-results.json')).rows;
const html=read('calculator.html');
const code=Array.from(html.matchAll(/<script>([\s\S]*?)<\/script>/g),m=>m[1]);
assert.equal(code.length,2);
function elem(){return {style:{},events:{},append(){},addEventListener(n,fn){this.events[n]=fn}}}
const ids=Object.fromEntries(Array.from(html.matchAll(/ id="([^"]+)"/g),m=>[m[1],elem()]));
const ctx=vm.createContext({document:{getElementById:i=>ids[i],createElement:elem}});
for(let s of code)vm.runInContext(s,ctx,{timeout:2000});
assert.equal(ids.answer.textContent,'24.09%');
for(let p of records){
 let a=ctx.solve(p.X,p.n,p.k);
 let [u,v]=a.norm;
 assert.equal((u*10n**18n+v-1n)/v,BigInt(p.normalized_cost.replace('.','')));
 if(p.guaranteed_saving_vs_two){
   let [x,y]=a.gain;
   assert.equal((x*10n**12n)/y,BigInt(p.guaranteed_saving_vs_two.replace('.','')));
 }
 for(let key of ['X','n','k'])ids[key].value=String(p[key]);
 ids.k.events.change();
 assert.equal((ids.body.innerHTML.match(/<tr>/g)||[]).length,p.used);
 assert(!/NaN|undefined|Infinity/.test(ids.body.innerHTML));
}
ids.reset.events.click();
assert.equal(ids.answer.textContent,'24.09%');
console.log(JSON.stringify({cases:records.length,status:'pass'}));
