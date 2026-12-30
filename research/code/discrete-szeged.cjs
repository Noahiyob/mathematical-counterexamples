// Compare the neutral clique formula in the note to direct BFS histograms.
const assert = require("node:assert/strict");
let count = 0;
for(const N of [2,3,7]) for(const r of [1,2,3])
for(const classes of [[2],[3,3],[2,5,3]]) for(const arms of [[2],[2,2],[4,2,5]]) {
  const adj=[];
  function group(k) {return Array.from({length:k},()=>adj.push([])-1)}
  function join(a,b) {for(const u of a) for(const v of b){adj[u].push(v);adj[v].push(u)}}
  function clique(k) {let a=group(k); a.forEach((v,j)=>join([v],a.slice(0,j)));return a}
  const C=clique(N), H=clique(r), core=[...C,...H];join(C,H);
  for(const size of classes){let a=group(size);join(core,a);core.push(...a)}
  for(const len of arms){
    let prev=H;
    for(let i=0;i<len;i++){let a=clique(r);join(prev,a);prev=a}
  }
  const dist=adj.map((_,s)=>{
    const d=adj.map(()=>Infinity), queue=[s];d[s]=0;
    for(const v of queue)for(const w of adj[v]) if(!isFinite(d[w])){
      d[w]=1+d[v];queue.push(w)
    }
    return d
  });
  const diff=new Map;
  const add=(b,n)=>diff.set(b,(diff.get(b)||0)+n);
  for(const u of C)for(let v=u+1;v<adj.length;v++){
    add(dist[u][v],-1);
    if(adj[u].includes(v)){
      const side=(a,b)=>dist.filter(row=>row[a]<row[b]).length;
      add(side(u,v)*side(v,u),1)
    }
  }
  add(1+r*arms.reduce((a,b)=>a+b),-N*r);add(1,N*r);
  for(const s of classes){add(s,-N*s);add(1,N*s)}
  for(const len of arms)for(let d=1;d<=len;d++)add(d+1,N*r);
  for(const n of diff.values())assert.equal(n,0);
  count++;
}
console.log("PASS. Exact histograms of pairs meeting the neutral clique:", count);
