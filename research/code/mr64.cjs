// Exact coefficientwise comparisons simultaneously at n=p*q+v for all q>=3p+1.
// See the proof note for why each chamber has degree at most p-1.
const fs=require('fs'), assert=require('node:assert/strict');
function sum(a,b){
  return Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0n)+(b[i]||0n));
}
function box(a,l){
  if(!a.length)return [];
  let s=0n;return Array.from({length:a.length+l-1},(_,i)=>s+=(a[i]||0n)-(a[i-l]||0n));
}
function poly(p,v,q,G){
  let a=[1n],b=[],L=q-(G.length>v?1:0);
  for(const [r,t] of G){
    b=[];
    for(let i=0;i<r;i++){
      const l=L+(i<t?1:0);
      b=sum(a,box(b,l));a=box(a,l);
    }
    a=sum([0n,...a],b);
  }
  assert.equal(a.length,p*q+v-p+1);return a;
}
function profiles(p,v){
  let out=[];
  for(let k=1;k<=Math.floor(p/2);k++){
    function gen(P,T,G){
      if(G.length===k){if(!P&&!T)out.push(G);return}
      const [r0,t0]=G.at(-1)||[2,0];
      for(let r=r0;r*(k-G.length)<=P;r++)for(let t=r===r0?t0:0;t<=Math.min(r,T);t++)
        if(T-t<=P-r)gen(P-r,T-t,[...G,[r,t]]);
    }
    gen(p,(v-k+p)%p,[]);
  }
  return out;
}
function diff(a){
  for(let k=1;k<a.length;k++)for(let i=a.length-1;i>=k;i--)a[i]-=a[i-1];
  return a;
}
function signature(p,v,G){
  const Q=3*p+1, cut=v===0?p:2*p;
  let A=Array.from({length:p},(_,i)=>poly(p,v,Q+i,G));
  let vec=[],lines=[];
  for(let j=0;j<=p;j++){
    const at=(i,b)=>A[i][j*(Q+i)+b]||0n;
    for(let b=cut-3*p;b<cut;b++){
      let row=diff(A.map((_,i)=>at(i,b)));
      vec.push(...row);lines.push(row);
    }
    if(j===p)continue;
    let T=Array.from({length:p},(_,u)=>diff(Array.from({length:p-u},(_,w)=>at(u+w,cut+u))));
    lines.push(T[0]);
    for(let w=0;w<p;w++){
      let col=diff(Array.from({length:p-w},(_,u)=>T[u][w]));
      vec.push(...col);if(!w)lines.push(col);
    }
  }
  return {G,vec,lines};
}
function cmp(A,B){
  let m=0;
  for(let i=0;i<A.length;i++){
    if(A[i]>B[i])m|=1;else if(A[i]<B[i])m|=2;
    if(m===3)return 3;
  }
  return m;
}
function witness(A,B){
  let m=0;
  for(let j=0;j<A.length;j++){
    if(A[j][0]===B[j][0])continue; const s=cmp(A[j],B[j]); if(s!==3)m|=s;
    if(m===3)return true;
  }
  return false;
}
function run(p,v){
  let M=[],P=profiles(p,v);
  for(const G of P){
    const C=signature(p,v,G);
    let ok=true;
    for(let i=M.length-1;i>=0;i--){
      const m=cmp(C.vec,M[i].vec);
      if(m===0||m===2){ok=false;break}
      if(m===1)M.splice(i,1);
    }
    if(ok)M.push(C);
  }
  let failures=[];
  for(let i=0;i<M.length;i++)for(let j=0;j<i;j++)
    if(!witness(M[i].lines,M[j].lines))failures.push([i,j]);
  const data={p,v,profiles:P.length,front:M.map(x=>x.G),failures};
  console.log(p,v,P.length,M.length,failures.length);
  fs.appendFileSync('research/checkpoints/mr64.jsonl',JSON.stringify(data)+'\n');
}
for(let p=+process.argv[2];p<=+process.argv[3];p++)
for(let v=Number(process.argv[4]||0);v<Math.min(p,Number(process.argv[5]||p));v++)run(p,v);



