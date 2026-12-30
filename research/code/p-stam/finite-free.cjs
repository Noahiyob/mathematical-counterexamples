// finite free convolution coupling matrices and p-contraction tests
const fac=[1];for(let i=1;i<30;i++)fac[i]=fac[i-1]*i;
const poly=r=>{let c=[1];for(const a of r){const d=Array(c.length+1).fill(0);c.forEach((v,i)=>{d[i+1]+=v;d[i]-=a*v});c=d}return c};// low->high
function conv(p,q,n){ // sum_{i+j<=n} : coefficient of x^{n-k}: sum_{i+j=k} (n-i)!(n-j)!/(n!(n-k)!) a_i b_j ; a_i=coef x^{n-i}
 const r=Array(n+1).fill(0);for(let i=0;i<=n;i++)for(let j=0;i+j<=n;j++)r[n-i-j]+=fac[n-i]*fac[n-j]/(fac[n]*fac[n-i-j])*(p[n-i]||0)*(q[n-j]||0);return r}
const ev=(p,x)=>{let v=0;for(let i=p.length-1;i>=0;i--)v=v*x+p[i];return v};const der=p=>p.slice(1).map((c,i)=>c*(i+1));
function roots(p){ // real-rooted: recursive via derivative interlacing & bisection
 const n=p.length-1;if(n===1)return[-p[0]/p[1]];const d=roots(der(p));let B=1;for(let i=0;i<n;i++)B=Math.max(B,1+Math.abs(p[i]/p[n]));const L=[-B,...d,B],R=[];for(let i=0;i<n;i++){let a=L[i],b=L[i+1],fa=ev(p,a);for(let k=0;k<200;k++){const m=(a+b)/2,f=ev(p,m);if(m===a||m===b)break;if((f>0)===(fa>0)){a=m}else b=m}R.push((a+b)/2)}return R}
function coupling(al,be){const n=al.length,p=poly(al),q=poly(be),r=conv(p,q,n),g=roots(r),dr=der(r);const mk=(A,other)=>{const M=Array.from({length:n},()=>Array(n));for(let j=0;j<n;j++){const pj=poly(A.filter((_,k)=>k!==j));const c=conv(pj,other,n);for(let i=0;i<n;i++)M[i][j]=ev(c,g[i])/ev(dr,g[i])}return M};return{g,E:mk(al,q),F:mk(be,p)}}
const score=a=>a.map((x,i)=>a.reduce((s,y,j)=>i===j?s:s+1/(x-y),0));
const np=(v,p)=>v.reduce((s,x)=>s+Math.abs(x)**p,0);const app=(M,u)=>M.map(r=>r.reduce((s,x,j)=>s+x*u[j],0));
module.exports={poly,conv,roots,coupling,score,np,app,ev,der};
if(false){const G=()=>{let s=0;for(let i=0;i<12;i++)s+=Math.random();return s-6};
 {const a=[-1.3,.2,2.1,2.9],b=[-2,-.4,.1,1.5],{g,E,F}=coupling(a,b);const s=score(g);console.log('score check',s.map(x=>x.toFixed(6)).join(),'|',app(E,score(a)).map(x=>x.toFixed(6)).join(),'|',app(F,score(b)).map(x=>x.toFixed(6)).join(),'minE',Math.min(...E.flat(),...F.flat()).toFixed(4))}
 const n=+process.argv[2],p=+process.argv[3],T=+process.argv[4];const t0=Date.now();let best=0,arg,minS=1e9,argS;
 const cen=u=>{const m=u.reduce((a,b)=>a+b)/n;return u.map(x=>x-m)};
 const rr=()=>Array.from({length:n},()=>Math.random()<.5?G():G()**3).sort((x,y)=>x-y);
 const ratio=(E,F,u,v)=>{const a=app(E,u),b=app(F,v);return np(a.map((x,i)=>x+b[i]),p)/(np(u,p)+np(v,p))};
 let st=null;while(Date.now()-t0<T){let al,be,u,v,cur=0;if(best>0&&Math.random()<.4){({al,be,u,v}=arg)}else{al=rr();be=rr().map(x=>x*Math.exp(G()/2));u=cen(rr());v=cen(rr())}
  let C=coupling(al,be);cur=ratio(C.E,C.F,u,v);let h=.5;for(let k=0;k<400;k++){const j=()=>Math.random()<.5?G()*h:0;let a2=al,b2=be,u2=u,v2=v;if(k%4===0){a2=al.map(x=>x+j()).sort((x,y)=>x-y);b2=be.map(x=>x+j()).sort((x,y)=>x-y)}else{const su=Math.max(...u.map(Math.abs),1e-3),sv=Math.max(...v.map(Math.abs),1e-3);u2=cen(u.map(x=>x+su*j()));v2=cen(v.map(x=>x+sv*j()))}
   const D=k%4===0?coupling(a2,b2):C;const r=ratio(D.E,D.F,u2,v2);if(r>cur&&isFinite(r)&&r<3){cur=r;al=a2;be=b2;u=u2;v=v2;C=D}else h=Math.max(h*.985,1e-4)}
  if(cur>best){best=cur;arg={al,be,u,v}}
  // score p-Stam ratio
  const e=1/(p-1),d=np(score(C.g),p)**-e,x=np(score(al),p)**-e,y=np(score(be),p)**-e;const q=d/(x+y);if(isFinite(q)&&q<minS){minS=q;argS=[al,be]}}
 console.log(`n${n} p${p} max linear ratio ${best.toFixed(6)}`,JSON.stringify(Object.values(arg).map(z=>z.map(x=>+x.toFixed(3)))),'min Stam quotient',minS.toFixed(4))}
