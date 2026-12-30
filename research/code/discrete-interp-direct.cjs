// Independent subset verification from the forcing rule for the n=23,24 pairs.
const fs=require('node:fs'),assert=require('node:assert/strict')
function test(n,{as,bs,p,z}) {
  const adj=Array(n).fill(0)
  let next=bs.length
  function join(i,j){adj[i]|=1<<j;adj[j]|=1<<i}
  function leg(i,l){
    while(l-->0){join(i,next);i=next++}
  }
  if(bs.length===2){
    leg(0,as.length)
    join(next===2?0:next-1,1)
  }else{
    assert(bs.length===3&&as.length===0)
    for(let i=0;i<3;i++)join(i,3)
    next++
  }
  for(let i=0;i<as.length;i++)leg(2+i,as[i])
  for(let i=0;i<bs.length;i++){leg(i,1);leg(i,bs[i])}
  assert(next===n&&adj.filter(x=>!(x&(x-1))).length===p)
  const all=(1<<n)-1,coeff=Array(n+1).fill(0)
  for(let S=1;S<=all;S++){
    let seen=S&-S,q=seen,k=0
    while(q){
      let bit=q&-q,a=adj[31-Math.clz32(bit)]&S&~seen
      q=(q-bit)|a;seen|=a;k++
    }
    if(S!==seen)continue
    while(seen!==all){
      let old=seen
      for(let bits=old;bits;bits&=bits-1){
        let w=adj[31-Math.clz32(bits&-bits)]&~seen
        if(!(w&(w-1)))seen|=w
      }
      if(seen===old)break
    }
    if(seen===all)coeff[n-k]++
  }
  assert.deepEqual(coeff,z.concat(Array(n+1-z.length).fill(0)))
  return coeff
}
const log=fs.readFileSync('research/checkpoints/discrete-interp.jsonl','utf8').trim().split('\n').map(JSON.parse)
for(const {n,results} of log.filter(({n})=>n===23||n===24)){
  const {u,v,signs}=Object.values(results)[0]
  const a=test(n,u),b=test(n,v)
  const diff=a.map((c,i)=>c-b[i]).filter(Boolean)
  let changes=0
  for(let i=1;i<diff.length;i++)if(diff[i-1]*diff[i]<0)changes++
  assert.equal(changes,3)
  const deltas=signs.map(([x,y,s])=>{
    const gap=a.reduce((sum,c,i)=>sum+BigInt(c-b[i])*BigInt(x)**BigInt(i)*BigInt(y)**BigInt(n-i),0n)
    assert(gap*BigInt(s)>0n)
    return gap.toString()
  })
  const report={n,changes,signs,deltas}
  console.log(report)
  fs.writeFileSync('research/checkpoints/discrete-interp-direct-'+n+'.json',JSON.stringify(report))
}
