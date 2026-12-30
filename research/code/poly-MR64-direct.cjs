"use strict";
// Independent direct check of stabilized fronts at q=4p+1.
// Each polynomial is evaluated in the radix 2^W. Every coefficient is
// bounded by (q+2)^p choices of prefixes, so no carries cross digits.
const fs=require("node:fs"), assert=require("node:assert/strict");
const out=__dirname+"/../checkpoints/";
const known=fs.readFileSync(out+"mr64.jsonl","utf8").trim().split(/\r?\n/).map(x=>JSON.parse(x));
let result=process.argv[2]?JSON.parse(fs.readFileSync(out+"poly-MR64-direct.json","utf8")):[];
function* partitions(m,lower=2) {
 if(m===0){yield [];return}
 for(let r=lower;r<=m;r++)for(let tail of partitions(m-r,r)) yield [r,...tail];
}
for(let p=Number(process.argv[2]||6);p<=15;p++) {
 result=result.filter(row=>row.p!==p);const q=4*p+1,W=BigInt(((BigInt(q)+2n)**BigInt(p)).toString(2).length),X=1n<<W;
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
 let counts=[];
 for(let v=0;v<p;v++){
  const n=p*q+v,P=new Map();
  let total=0;
  for(let R of partitions(p)) {
    const l=Math.floor((n-R.length)/p), T=n-R.length-l*p;
    function assign(i,left,G,h){
      if(i===R.length){
        if(!left){
          total++;
          if(!P.has(h))P.set(h,{G:[],c:Array(n-p+1)});
          P.get(h).G.push(JSON.stringify(G));
        }
        return;
      }
      const r=R[i], t0=R[i-1]===r?G.at(-1)[1]:0;
      for(let t=t0;t<=Math.min(r,left);t++) assign(i+1,left-t,[...G,[r,t]],h*block(r-t,t,l));
    }
    assign(0,T,[],1n);
  }
  for(let [H,f] of P) {
   let h=H;
   for(let j=0;j<f.c.length;j++){f.c[j]=h&(X-1n);h>>=W;}
   assert.equal(h,0n);
   assert.equal(f.c[0],1n);
   assert.equal(f.c[1],BigInt(p));
  }
  const C=[...P.values()];
  const maximal=C.filter(f=>!C.some(g=>g!==f&&g.c.every((a,j)=>a>=f.c[j])));
  const row=known.find(t=>t.p===p&&t.v===v);
  assert(row);
  assert.equal(total,row.profiles);
  assert.equal(maximal.length,row.front.length);
  for(let f of maximal) assert(row.front.some(g=>f.G.includes(JSON.stringify(g))));
  counts.push(maximal.length);
  result.push({p,v,q,n,total,distinct:C.length,count:maximal.length,duplicates:maximal.filter(f=>f.G.length>1).map(f=>f.G)});
 }
 console.log(p,counts.join(" "));
}
fs.writeFileSync(out+"poly-MR64-direct.json",JSON.stringify(result,null,1));

