// A second certificate for the pairs surviving the first interval test.
// No repeated full enumeration. Consume latest completed row for each p,v.
const fs=require('fs'), assert=require('node:assert/strict');
const rows=new Map();
for(const l of fs.readFileSync(__dirname+'/../checkpoints/mr64.jsonl','utf8').trim().split(/\r?\n/)){
  const r=JSON.parse(l);rows.set([r.p,r.v].join(),r);
}
function choose(n,k){
  if(k<0||n<k)return 0n;
  let c=1n;for(let i=1;i<=k;i++)c=c*BigInt(n+1-i)/BigInt(i);return c;
}
function obstruction(p,v,G){
  // At least three omissions from omitted full legs cost 3(q-1).
  // Count forbidden pairs, with remaining p-2 losses a weak composition.
  let a=[0n,0n,0n];
  for(let [r,t] of G){
    const s=r-t;
    a[0]+=choose(s,2);a[1]+=BigInt(s*t);a[2]+=choose(t,2);
  }
  let out=[],l=G.length>v?-1:0;
  for(let b=-2;b<=3*p-3;b++)
    out.push(-a.reduce((z,c,i)=>z+c*choose(p-3+b-2*l-i,p-3),0n));
  // Low colors j extra: no upper bounds active for j<q-1.
  let L=[1n];for(let [r] of G){
    let u=Array(L.length+1).fill(0n);
    L.forEach((c,j)=>{u[j]+=c*BigInt(r);u[j+1]-=c*BigInt(r-1);});L=u;
  }
  for(let j=0;j<3*p;j++)
    out.push(L.reduce((a,c,i)=>a+c*choose(p-1+j-i,p-1),0n));
  return out;
}
let total=0,proven=0,tests=0;
for(let p of new Set([...rows.values()].map(x=>x.p))){
 let nums=[];
 for(let v=0;v<p;v++){
   const row=rows.get([p,v].join());if(!row){nums.push('?');continue;}
   const {front,failures,profiles}=row;total+=profiles;
   for(const [i,j] of failures){
     const A=front[i],B=front[j];tests++;
     assert.equal(A.length,B.length);
     const a=obstruction(p,v,A),b=obstruction(p,v,B);
     assert(a.some((x,k)=>x>b[k])&&a.some((x,k)=>x<b[k]),[p,v,i,j].join());
   }
   proven++;nums.push(front.length);
 }
 console.log(p,nums.join(' '));
}
console.log({total,proven,tests});

