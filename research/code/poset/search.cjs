// Schubr's conjecture (zenodo 25635226, last section): the average of det(xI+iB_lambda) over linear extensions of P is real-rooted.
// Hill climbing on (G,P); every decision is exact (integer coefficients, Hermite/Sturm test in BigInt).
// usage: node search.cjs seconds threads [nmin nmax maxLE]
'use strict';const{Worker,isMainThread,workerData,parentPort}=require('worker_threads');
function sturm(p){ // number of distinct real zeros == number of distinct zeros and all >=0 in y ; p low->high BigInt
 const trim=a=>{while(a.length&&a[a.length-1]===0n)a.pop();return a},abs=x=>x<0n?-x:x,g=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
 const norm=a=>{let d=0n;for(const x of a)d=g(d,abs(x));return d>1n?a.map(x=>x/d):a};
 const f=norm(trim([...p])),s=[f,norm(trim(f.map((c,i)=>c*BigInt(i)).slice(1)))];
 while(s[s.length-1].length>1){let a=[...s[s.length-2]];const b=s[s.length-1],lb=b[b.length-1];while(a.length>=b.length){const la=a[a.length-1],k=a.length-b.length;a=a.map(x=>x*abs(lb));const q=la*(lb<0n?-1n:1n);b.forEach((c,i)=>{a[i+k]-=q*c});trim(a);if(!a.length)break}if(!a.length)break;s.push(norm(a.map(x=>-x)))}
 const v=S=>{let c=0,l=0;for(const x of S)if(x){if(l&&x!==l)c++;l=x}return c},sg=x=>x>0n?1:x<0n?-1:0;
 const real=v(s.map(a=>sg(a[a.length-1])*(a.length%2?1:-1)))-v(s.map(a=>sg(a[a.length-1])));return real===f.length-s[s.length-1].length}
function average(n,E,P,cap){ // E adjacency bitmasks, P predecessor masks. returns integer sums c_k of coefficients of y^{h-k}
 const h=n>>1,c=new Array(h+1).fill(0),ord=[];let cnt=0;const B=new Float64Array(n*n),M=new Float64Array(n*n),T=new Float64Array(n*n),S=new Float64Array(n*n);
 const leaf=()=>{cnt++;B.fill(0);for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){const u=ord[a],v=ord[b];if(E[u]>>v&1){B[u*n+v]=1;B[v*n+u]=-1}}
  // Faddeev-LeVerrier for det(xI-B)=sum e_j x^{n-j}; e_{2k}>=0; det(xI+iB) has coefficients (-1)^k e_{2k}
  M.fill(0);for(let i=0;i<n;i++)M[i*n+i]=1;for(let k=1;k<=2*h;k++){let tr=0;for(let i=0;i<n;i++)for(let j=0;j<n;j++){let s=0;for(let l=0;l<n;l++){const b=B[i*n+l];if(b)s+=b*M[l*n+j]}T[i*n+j]=s;if(i===j)tr+=s}const e=-tr/k;for(let i=0;i<n*n;i++)M[i]=T[i];for(let i=0;i<n;i++)M[i*n+i]+=e;if(k%2===0)c[k/2]+=(k/2%2?-1:1)*Math.round(e)}};
 const rec=m=>{if(cnt>cap)return;if(ord.length===n)return leaf();for(let v=0;v<n;v++)if(!(m>>v&1)&&(P[v]&~m)===0){ord.push(v);rec(m|1<<v);ord.pop()}};rec(0);c[0]=cnt;return cnt>cap?null:{cnt,c}}
module.exports={average,sturm};
{const r=average(4,[10,5,10,5],[0,0,0,0],100);if(r.c.join()!=="24,-96,32"||average(4,[14,13,11,7],[0,1,3,7],9).c.join()!=="1,-6,1"||!sturm([3n,-4n,1n])||sturm([5n,-4n,1n])||!sturm([0n,0n,-4n,1n]))throw Error("self-test")}
const disc=c=>{ // floating discriminant proxy: min relative gap between numerically found zeros in y, by Hankel determinant of power sums
 const h=c.length-1,a=c.map(x=>x/c[0]);const p=[h];for(let k=1;k<=2*h-2;k++){let s=k<=h?-k*a[k]:0;for(let i=1;i<k&&i<=h;i++)s-=a[i]*p[k-i];p.push(s)}const sc=p[1]/h||1;const H=Array.from({length:h},(_,i)=>Array.from({length:h},(_,j)=>p[i+j]/sc**(i+j)));let d=1;for(let i=0;i<h;i++){let q=i;for(let r=i;r<h;r++)if(Math.abs(H[r][i])>Math.abs(H[q][i]))q=r;if(Math.abs(H[q][i])<1e-13)return 0;if(q!==i){[H[q],H[i]]=[H[i],H[q]];d=-d}d*=H[i][i];for(let r=i+1;r<h;r++){const f=H[r][i]/H[i][i];for(let s=i;s<h;s++)H[r][s]-=f*H[i][s]}}return d};
if(!isMainThread){const{sec,nmin,nmax,cap,seed}=workerData;let s=seed;const rnd=()=>{s=(s+0x6D2B79F5)|0;let t=Math.imul(s^s>>>15,1|s);t=t+Math.imul(t^t>>>7,61|t)^t;return((t^t>>>14)>>>0)/4294967296};const ri=k=>Math.floor(rnd()*k);
 const t0=Date.now();let tests=0,fail=[],byN={};
 const close=(n,R)=>{for(let k=0;k<n;k++)for(let i=0;i<n;i++)if(R[i]>>k&1)R[i]|=R[k];return R};
 while(Date.now()-t0<sec*1000&&fail.length<3){const n=nmin+ri(nmax-nmin+1),w=1+ri(4);const ch=Array.from({length:n},()=>ri(w));const den=.35+.6*rnd();
  let rel=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(ch[i]===ch[j]&&w>1||rnd()<.06)rel.push([i,j]);let E=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(rnd()<den){E[i]|=1<<j;E[j]|=1<<i}
  const ev=(E,rel)=>{const P=Array(n).fill(0);for(const[i,j]of rel)P[j]|=1<<i;const r=average(n,E,close(n,P),cap);if(!r)return null;tests++;byN[n]=(byN[n]||0)+1;if(!r.c.every(Number.isSafeInteger))return null;const y=r.c.map(BigInt).reverse();if(!sturm(y))fail.push({n,edges:E,rel,cnt:r.cnt,coeff:r.c});return disc(r.c)};
  let cur=ev(E,rel);if(cur===null)continue;for(let it=0,st=0;it<120&&st<35&&!fail.length&&Date.now()-t0<sec*1000;it++){const E2=[...E];let r2=rel;if(rnd()<.65){const i=ri(n),j=(i+1+ri(n-1))%n;E2[i]^=1<<j;E2[j]^=1<<i}else if(rnd()<.5&&rel.length){const k=ri(rel.length);r2=rel.filter((_,q)=>q!==k)}else{let i=ri(n),j=(i+1+ri(n-1))%n;if(i>j)[i,j]=[j,i];r2=[...rel,[i,j]]}
   const v=ev(E2,r2);if(v===null)continue;if((v>1e-12&&v<=cur)||cur<=1e-12||rnd()<.04){if(v<cur)st=0;E=E2;rel=r2;cur=v}else st++}}
 parentPort.postMessage({tests,fail,byN})}
else{const a=process.argv.slice(2).map(Number),sec=a[0]||45,T=a[1]||12;Promise.all(Array.from({length:T},(_,i)=>new Promise((ok,no)=>{const w=new Worker(__filename,{workerData:{sec,nmin:a[2]||6,nmax:a[3]||9,cap:a[4]||1500,seed:(a[5]||1)*1000+i}});w.on('message',ok);w.on('error',no)}))).then(R=>{const by={};let t=0;const F=[];R.forEach(r=>{t+=r.tests;F.push(...r.fail);for(const k in r.byN)by[k]=(by[k]||0)+r.byN[k]});F.sort((x,y)=>x.n-y.n);console.log('pairs tested',t,'by n',JSON.stringify(by),'failures',F.length);F.slice(0,4).forEach(f=>console.log(JSON.stringify(f)))})}
