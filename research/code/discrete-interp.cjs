// Subcubic stem profiles from order 6 in increasing order.
// Check strict signs at positive rational arguments of the omission polynomial.
const fs = require('node:fs');
const grid = [[1,100],[1,20],[1,10],[1,5],[1,3],[1,2],[2,3],[3,4],[4,5],[9,10],[1,1],
              [11,10],[5,4],[3,2],[2,1],[3,1],[5,1],[10,1],[20,1],[100,1]];
function* fill(n,a,b,as=[],bs=[]){
  if(a){
    for(let i=as.at(-1)||1;i*a+b<=n;i++)yield* fill(n-i,a-1,b,[...as,i],bs)
  }else if(b){
    for(let i=bs.at(-1)||1;i*b<=n;i++)yield* fill(n-i,a,b-1,as,[...bs,i])
  }else if(!n)yield {as,bs}
}
function times(a,b){
  const c=Array(a.length+b.length-1).fill(0);
  for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j]
  return c
}
function* profiles(n){
  for(let p=4;2*p-2<=n;p++)for(let b=2;2*b<=p;b++){
    const a=p-2*b
    for(let {as,bs} of fill(n-a-3*b+2,a,b)){
      let z=[1]
      for(let i of as)z=times(z,Array(i+1).fill(1))
      for(let i of bs)z=times(z,[1,...Array(i).fill(2)])
      if(!z.every(Number.isSafeInteger))throw Error('overflow')
      const ev=grid.map(([x,y])=>{
        let r=0n,h=1n
        for(let i=n;i>=0;i--){r=r*BigInt(x)+BigInt(z[i]||0)*h;h*=BigInt(y)}
        return r
      })
      yield {as,bs,p,z,ev}
    }
  }
}
const log='research/checkpoints/discrete-interp.jsonl'
const findings={}
let start=6
if(fs.existsSync(log))for(let line of fs.readFileSync(log,'utf8').trim().split('\n')){
  const prev=JSON.parse(line)
  Object.assign(findings,prev.results);start=prev.n+1
}
for(let n=start;n<=34&&Object.keys(findings).length<3;n++){
  const A=[...profiles(n)],results={}
  for(let i=0;i<A.length;i++)for(let j=0;j<i;j++){
    const u=A[i],v=A[j]
    const kind=u.p!==v.p?'different':u.as.length!==v.as.length?'same':'sameStem'
    if(findings[kind])continue
    let prev=0
    const signs=[]
    for(let k=0;k<grid.length;k++){
      const delta=u.ev[k]-v.ev[k]
      const s=delta>0n?1:delta<0n?-1:0
      if(s&&prev!==s){signs.push([...grid[k],s]);prev=s}
    }
    if(signs.length>=4){
      const r=({ev,...data})=>data
      findings[kind]=results[kind]={n,u:r(u),v:r(v),signs}
    }
  }
  const line=JSON.stringify({n,profiles:A.length,results})
  fs.appendFileSync(log,line+'\n');console.log(line)
}
