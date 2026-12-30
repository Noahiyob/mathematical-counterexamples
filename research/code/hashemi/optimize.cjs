// Adversarial search for violations of Hashemi's Conjecture 5.2 (arXiv:2604.11922): minimize
// J = log( |s(f+g)|_p^{-q} / (|s(f)|_p^{-q}+|s(g)|_p^{-q}) ), conjectured >=0. Floating point, (1+1)-CMA-ES with restarts.
// Usage: node optimize.cjs seconds-per-cell threads
'use strict';const{Worker,isMainThread,workerData,parentPort}=require('worker_threads');const F=require('../p-stam/finite-free.cjs');
const lp=(v,p)=>Math.pow(v.reduce((s,x)=>s+Math.abs(x)**p,0),1/p);
const G=()=>Math.sqrt(-2*Math.log(1-Math.random()))*Math.cos(2*Math.PI*Math.random());
const mk=(z,p)=>{let a=[0],x=0;for(const g of z){x+=Math.exp(g);a.push(x)}const m=a.reduce((s,y)=>s+y,0)/a.length;const c=lp(F.score(a),p);return a.map(y=>(y-m)*c)};// normalized to |s|_p=1
function J(z,n,p,rho){const q=p/(p-1),a=mk(z.slice(0,n-1),p),b=mk(z.slice(n-1),p).map(x=>x*rho);const g=F.roots(F.conv(F.poly(a),F.poly(b),n));const s=lp(F.score(g),p);const v=-q*Math.log(s)-Math.log(1+rho**q);return isFinite(v)?v:1e9}
const HP=require('./hp.cjs');
const J0=J;J=function(z,n,p,rho){const v=J0(z,n,p,rho);if(v>.6*(p/(p-1)/2*Math.log(1+rho*rho)-Math.log(1+rho**(p/(p-1)))))return v;const a=mk(z.slice(0,n-1),p),b=mk(z.slice(n-1),p).map(x=>x*rho);return HP.J(a,b,p)};
if(isMainThread){const cells=[];for(const n of[4,5,6,8,10])for(const p of[1.1,1.3,1.5,1.7,1.9])for(const rho of[1,.6,.3])cells.push([n,p,rho]);const T=+process.argv[2]||20,W=+process.argv[3]||6;let k=0,min=1e9;
 const go=w=>k<cells.length?w.postMessage(cells[k++]):w.terminate();
 for(let i=0;i<W;i++){const w=new Worker(__filename,{workerData:T});w.on('message',m=>{min=Math.min(min,m.best);console.log(m.line);go(w)});go(w)}
 process.on('exit',()=>console.log('overall minimum',min))}
else parentPort.on('message',([n,p,rho])=>{const t0=Date.now(),d=2*(n-1);let best=1e9,arg,runs=0;
 while(Date.now()-t0<workerData*1000){runs++;let x=Array.from({length:d},()=>G()*1.5),f=J(x,n,p,rho),A=Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>+(i===j))),sg=.5,ps=.18;
  for(let it=0;it<400*d&&sg>1e-7;it++){const z=x.map(G),y=A.map(r=>r.reduce((s,c,j)=>s+c*z[j],0)),x2=x.map((v,i)=>Math.max(-9,Math.min(9,v+sg*y[i]))),f2=J(x2,n,p,rho);const ok=f2<=f;ps=.917*ps+.083*ok;sg*=Math.exp((ps-.18)/(.82*(1+d/2)));if(ok){x=x2;f=f2;if(ps<.44){const c=2/(d*d+6),n2=z.reduce((s,v)=>s+v*v,0),k=Math.sqrt(1-c)/n2*(Math.sqrt(1+c*n2/(1-c))-1);// A <- sqrt(1-c)A + k y z^T
     for(let i=0;i<d;i++)for(let j=0;j<d;j++)A[i][j]=Math.sqrt(1-c)*A[i][j]+k*y[i]*z[j]}}}
  if(f<best){best=f;arg=x}}
 const q=p/(p-1),herm=q/2*Math.log(1+rho*rho)-Math.log(1+rho**q);
 parentPort.postMessage({best,line:`n=${n} p=${p} rho=${rho} runs=${runs} min J=${best.toFixed(6)} Hermite J=${herm.toFixed(6)} f=${mk(arg.slice(0,n-1),p).map(x=>x.toFixed(2))} g=${mk(arg.slice(n-1),p).map(x=>x.toFixed(2))}`})});
