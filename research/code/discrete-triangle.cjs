// Enumerate all connected noncomplete labeled graphs through order six.
const assert = require('node:assert/strict');
for (let n=3;n<=6;n++){
  const V=Array.from({length:n},(_,i)=>i), pairs=V.flatMap(i=>V.slice(i+1).map(j=>[i,j]));
  let graphs=0, triangleFree=0;
  for(let mask=1;mask<(1<<pairs.length)-1;mask++){
    const edges=pairs.filter((_,k)=>mask>>k&1), m=edges.length;
    if(m<n-1)continue;
    const d=V.map(i=>V.map(j=>i===j?0:n));
    for(const [i,j] of edges)d[i][j]=d[j][i]=1;
    for(const k of V)for(const i of V)for(const j of V)d[i][j]=Math.min(d[i][j],d[i][k]+d[k][j]);
    const D=Math.max(...d.flat());
    if(D===n)continue;
    let omega=2;
    for(let s=7;s<(1<<n);s++){
      const A=V.filter(i=>s>>i&1);
      if(A.length>omega&&A.every(i=>A.every(j=>d[i][j]<=1)))omega=A.length;
    }
    const k=omega-1;
    let B=1n;
    for(const [i,j] of edges){
      const side=(a,b)=>V.filter(v=>d[a][v]<d[b][v]).length;
      B*=BigInt(side(i,j)*side(j,i));
    }
    const W=pairs.reduce((s,[i,j])=>s+d[i][j],0);
    assert(B*BigInt(k*n)**BigInt(2*m)>=BigInt(2*m)**BigInt(2*m));
    assert(6*W>=n*D*(D+2));
    graphs++;
    if(k===1){
      triangleFree++;
      assert(W>=m*D || B>=BigInt(D)**BigInt(m));
    }
  }
  console.log({n,graphs,triangleFree});
}
