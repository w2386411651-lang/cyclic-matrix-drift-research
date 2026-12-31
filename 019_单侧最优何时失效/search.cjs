// Numerical search only. Output is checked by witness.py without this code.
const solve=(word,r=7/3,N=500,initial=null)=>{
let n=word.length,a=initial?.slice()??Array(n+1).fill((r-1)/(n+1)),x=[],t=[],s=[],g=[],b=[]
let f=0,err=1
for(let it=0;it<N;it++){
 let P=[1,1],u=[1,1],E=[0,0],p=[0,0]
 for(let i=0;i<n;i++)P[word[i]]+=a[i]
 f=0
 for(let i=n-1;i>=0;i--){
 let c=word[i],d=u[c]
 u[c]+=a[i]
 x[i]=a[i]/u[c]; t[i]=P[c]/d
 s[i]=Math.sqrt((a[i]*t[i]*P[c])/(u[c]*a[i+1]))
 f+=a[i+1]*s[i]
 E[c]+=((t[i]-1)**2)*(1/s[i]-(i+1<n?1/s[i+1]:0))
 }
 E=[0,0]
 let last=[0,0]
 for(let i=n-1;i>=0;i--){
 let c=word[i],d=1/s[i]-last[c];last[c]=1/s[i];E[c]+=(t[i]-1)**2*d;p[c]+=t[i]*t[i]*d
 g[i]=p[c]+(s[i-1]||0)
 }
 g[n]=s[n-1];err=0;let asum=0
 for(let i=0;i<=n;i++){
 if(i<n)g[i]-=E[word[i]]
 err=Math.max(err,Math.abs(g[i]-g[n]))
 asum+=a[i]*=Math.exp(Math.min(2, .6*(g[i]*(r-1)/2/f-1)))
 }
 for(let i=0;i<=n;i++)a[i]=a[i]*(r-1)/asum
 if(err<1e-11)break
}
return {word,f:2*f,s,t,a,x,err,ord:s.every((y,i)=>i==0||y>s[i-1])}
}
const scale=1e14
const rows=[]
for(const [num,den,k] of [[5,1,46],[4,1,103],[4,1,128],[19,5,200],[18,5,512]]){
 const r=num/den
 const q=solve('0'.repeat(k),r,32000)
 const p=solve('0'.repeat(k-1)+'1',r,32000)
 const round=y=>Math.round(y*scale)
 const xs=q.x.map(round)
 const ends=p.s.slice(0,-1).map(round)
 let slopes=[],v=0
 for(let i=k-2;i>=0;i--){
   v+=(p.t[i]-(i?p.t[i-1]:1))/p.s[i]
   slopes[i]=round(v)
 }
 const X=p.s[k-1],w=p.a[k-1]/X
 const vn=X-Math.sqrt(X*X-2*w*X)
 const other=[round(X/(1-vn*vn)),round(vn)]
 rows.push({num,den,k,x:xs,ends,slopes,other})
}
process.stdout.write(JSON.stringify({scale,rows},null,1)+'\n')
