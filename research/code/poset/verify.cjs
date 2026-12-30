// Independent check (shares no code with search.cjs). (1) candidate: all n! labellings filtered by P, Leibniz determinants in BigInt,
// cubic discriminant. (2) exhaustive n<=6: all posets up to isomorphism x all labelled graphs, via Pfaffian pair correlations.
// (3) greedy simplification of the n=7 example. Part (4): rational isolation is not needed, disc<0 proves nonreal zeros.
'use strict';
const perms=n=>{const R=[];const f=(p,u)=>{if(p.length===n)return R.push(p);for(let i=0;i<n;i++)if(!(u>>i&1))f([...p,i],u|1<<i)};f([],0);return R};
const sgn=p=>{let s=1;for(let i=0;i<p.length;i++)for(let j=0;j<i;j++)if(p[j]>p[i])s=-s;return s};
const disc3=(a,b,c,d)=>b*b*c*c-4n*a*c*c*c-4n*b*b*b*d+18n*a*b*c*d-27n*a*a*d*d;
const PM={};// signed derangement-type expansion: det(xI+iB)=sum over sigma; coefficient of x^{fix}
function avg(n,edges,rel){const adj=Array.from({length:n},()=>Array(n).fill(0));for(const[a,b]of edges)adj[a][b]=adj[b][a]=1;
 const L=perms(n).filter(l=>rel.every(([a,b])=>l[a]<l[b]));PM[n]??=perms(n).map(p=>[p,sgn(p),p.filter((v,i)=>v===i).length]);
 const Sg=PM[n].filter(([p])=>p.every((v,i)=>v===i||adj[i][v]));const co=Array(n+1).fill(0n);
 for(const l of L)for(const[p,s,f]of Sg){const m=n-f;if(m%2)continue;let q=s;for(let i=0;i<n;i++)if(p[i]!==i&&l[i]>l[p[i]])q=-q;co[f]+=BigInt(m%4===0?q:-q)} // i^m=+-1 for even m
 return{N:L.length,co}}
module.exports={avg,disc3};
if(require.main===module){
 const c4=avg(4,[[0,1],[1,2],[2,3],[3,0]],[]);if(c4.co.join()!=='32,0,-96,0,24')throw Error('C4 '+c4.co);
 const E=[118,109,27,118,109,27,27],ed=[];E.forEach((m,i)=>{for(let j=i+1;j<7;j++)if(m>>j&1)ed.push([i,j])});let rel=[[0,4],[1,2],[3,4],[0,5],[1,5],[4,5],[0,1],[5,6]];
 const test=(e,r)=>{const{N,co}=avg(7,e,r);return{N,co,d:disc3(co[7],co[5],co[3],co[1])}};
 let t=test(ed,rel);console.log('candidate: linear extensions',t.N,'y-cubic',[t.co[7],t.co[5],t.co[3],t.co[1]].join(' '),'other coefficients zero',t.co.filter((_,i)=>i%2===0).every(x=>x===0n),'disc',t.d,t.d<0n?'NONREAL ZEROS':'ok');
 let cur=[ed,rel],ch=true;while(ch){ch=false;for(const w of [1,0])for(let i=0;i<cur[w].length;i++){const c=[...cur];c[w]=cur[w].filter((_,j)=>j!==i);const u=test(...c);if(u.d<0n){cur=c;ch=true;i--}}}
 t=test(...cur);console.log('simplified: edges',JSON.stringify(cur[0]),'relations',JSON.stringify(cur[1]),'ext',t.N,'cubic',[t.co[7],t.co[5],t.co[3],t.co[1]].join(' '),'disc',t.d);
 for(let n=2;n<=6;n++){const pr=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pr.push([i,j]);const id=(a,b)=>pr.findIndex(([x,y])=>x===Math.min(a,b)&&y===Math.max(a,b));const pp=perms(n),seen=new Set(),Ps=[];
  for(let m=0;m<1<<pr.length;m++){const r=pr.filter((_,k)=>m>>k&1),h=new Set(r.map(x=>x.join()));if(!r.every(([a,b])=>r.every(([c,d])=>b!==c||h.has(a+','+d))))continue;
   const deg=v=>r.filter(x=>x[0]===v).length*10+r.filter(x=>x[1]===v).length;const D=[...Array(n).keys()].map(deg);let best=null;const so=[...D].sort((a,b)=>a-b).join();for(const p of pp){let ok=true;for(let i=1;i<n;i++)if(D[p[i-1]]>D[p[i]]){ok=false;break}if(!ok)continue;const q=[];p.forEach((v,i)=>q[v]=i);const k=r.map(([a,b])=>q[a]*n+q[b]).sort((a,b)=>a-b).join();if(best===null||k<best)best=k}
   const key=so+'|'+best;if(!seen.has(key)){seen.add(key);Ps.push(r)}}
  const mats=S=>{if(!S.length)return[[]];const[a,...R]=S;return R.flatMap((b,i)=>mats(R.filter((_,j)=>j!==i)).map(M=>[[a,b],...M]))};
  const pairs=[];for(let S=0;S<1<<n;S++){const V=[...Array(n).keys()].filter(i=>S>>i&1);if(V.length<4||V.length%2)continue;const Ms=mats(V).map(M=>({M,s:sgn(M.flat()),m:M.reduce((q,e)=>q|1<<id(...e),0)}));for(let i=0;i<Ms.length;i++)for(let j=i;j<Ms.length;j++)pairs.push({k:V.length/2,m:Ms[i].m|Ms[j].m,s:Ms[i].s*Ms[j].s*(i===j?1:2),x:[...Ms[i].M,...Ms[j].M],eq:i===j})}
  let bad=0,tot=0;const G=1<<pr.length;for(const r of Ps){const L=pp.filter(l=>r.every(([a,b])=>l[a]<l[b])),N=L.length;const Q=pairs.map(p=>{let c=0;if(p.eq)c=N;else for(const l of L){let s=1;for(const[a,b]of p.x)if(l[a]>l[b])s=-s;c+=s}return[p.k,p.m,c*p.s]}).filter(q=>q[2]);
   const c2=new Float64Array(G),c3=new Float64Array(G);for(const[k,m,v]of Q)(k===2?c2:c3)[m]+=v;for(const T of[c2,c3])for(let b=0;b<pr.length;b++)for(let g=0;g<G;g++)if(g>>b&1)T[g]+=T[g^1<<b]; // subset sums
   for(let g=0;g<G;g++){tot++;let e=0;for(let q=g;q;q&=q-1)e++;const a=N,b=-N*e,c=c2[g],d=-c3[g];const x=b*b*c*c,D=x-4*a*c*c*c-4*b*b*b*d+18*a*b*c*d-27*a*a*d*d;if(n<4)continue;if(D<1e-6*x+1&&disc3(BigInt(a),BigInt(b),BigInt(c),BigInt(d))<0n){if(!bad++)console.log('  first failure n',n,'relations',JSON.stringify(r),'edges',JSON.stringify(pr.filter((_,k)=>g>>k&1)),'cubic',a,b,c,d)}}}
  console.log(`n=${n}: ${Ps.length} posets, ${tot} pairs (poset up to isomorphism, labelled graph), failures ${bad}`)}}
