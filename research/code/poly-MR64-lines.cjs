"use strict";
const fs=require("node:fs"), assert=require("node:assert/strict");
const known=fs.readFileSync(__dirname+"/../checkpoints/mr64.jsonl","utf8").trim().split(/\r?\n/).map(x=>JSON.parse(x));
function coeff(p,v,q,G) {
 const W=BigInt(((BigInt(q)+2n)**BigInt(p)).toString(2).length),X=1n<<W;
 const strip=l=>(X**BigInt(l)-1n)/(X-1n);
 const blocks=new Map();
 function block(s,t,l) {
  const id=[s,t,l].join();
  if(!blocks.has(id)){
   const a=strip(l),b=strip(l+1);
   // all legs represented, one short empty, or one long empty.
   let value=a**BigInt(s)*b**BigInt(t);
   if(s)value+=BigInt(s)*X**BigInt(l)*a**BigInt(s-1)*b**BigInt(t);
   if(t)value+=BigInt(t)*X**BigInt(l+1)*a**BigInt(s)*b**BigInt(t-1);
   blocks.set(id,value);
  }
  return blocks.get(id);
 }
 const n=q*p+v,l=Math.floor((n-G.length)/p);
 let h=G.reduce((a,[r,t])=>a*block(r-t,t,l),1n),c=[];
 while(h){c.push(h&(X-1n));h>>=W;}
 assert.equal(c.length,n-p+1);
 return c.reverse();
}
function constantSign(values) {
 const s=values[0]>0n?1n:values[0]<0n?-1n:0n;
 if(!s)return 0;
 while(values.length){
   if(s*values[0]<0n)return 0;
   values=values.slice(1).map((a,i)=>a-values[i]);
 }
 return s>0n?1:2;
}
let weaker=[],count=0;
for(let {p,v,front,failures} of known){
 if(p<Number(process.argv[2]||5))continue;const Q=3*p+1,cut=v?2*p:p;
 const A=front.map(G=>Array.from({length:p},(_,i)=>coeff(p,v,Q+i,G)));
 const lines=[];
 for(let j=0;j<=p;j++){
    for(let b=cut-3*p;b<cut;b++)lines.push([j,b]);
    if(j<p)lines.push([j,cut],[j+1,cut-Q]);
 }
 for(let i=0;i<A.length;i++)for(let j=0;j<i;j++){
   if(failures.some(([a,b])=>a===i&&b===j))continue;
   let m=0;count++;
   for(let [s,b] of lines){
     const t=s*Q+b;
     if(A[i][0][t]===A[j][0][t])continue;
     m|=constantSign(A[i].map((C,h)=>C[t+s*h]-A[j][h][t+s*h]));
     if(m===3)break;
   }
   if(m!==3)weaker.push([p,v,i,j]);
 }
}
console.log({count,weaker});

