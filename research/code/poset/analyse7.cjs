// Independent recheck (Leibniz determinants from verify.cjs) of one stored graph for each of the 80 failing posets, and structure.
const{avg,disc3}=require('./verify.cjs');const F=require('./failing7.json');const n=7,pr=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pr.push([i,j]);
let ok=0;const st={};for(const f of F){const rel=[];f.down.forEach((d,v)=>{for(let u=0;u<n;u++)if(d>>u&1)rel.push([u,v])});const ed=pr.filter((_,k)=>f.ex[5]>>k&1);const{N,co}=avg(n,ed,rel);const c=[co[7],co[5],co[3],co[1]];if(N===f.N&&c.join()===f.ex.slice(0,4).join()&&disc3(...c)<0n)ok++;
 const lt=(a,b)=>f.down[b]>>a&1,inc=(a,b)=>a!==b&&!lt(a,b)&&!lt(b,a),V=[...Array(n).keys()];let w=1;for(let S=1;S<1<<n;S++){const T=V.filter(i=>S>>i&1);if(T.every(a=>T.every(b=>a===b||inc(a,b))))w=Math.max(w,T.length)}
 const weak=V.every(a=>V.every(b=>V.every(c=>!(inc(a,b)&&inc(b,c)&&a!==c)||inc(a,c))));const t22=V.some(a=>V.some(b=>lt(a,b)&&V.some(c=>V.some(d=>lt(c,d)&&inc(a,c)&&inc(a,d)&&inc(b,c)&&inc(b,d)))));const N4=V.some(a=>V.some(b=>lt(a,b)&&V.some(c=>lt(c,b)&&inc(a,c)&&V.some(d=>lt(c,d)&&inc(d,b)&&inc(d,a)))));
 const conn=(()=>{let m=1;for(let k=0;k<n;k++)for(const[a,b]of rel)if(m>>a&1||m>>b&1)m|=1<<a|1<<b;return m===127})();const k=`width${w} weak:${weak} interval:${!t22} seriesparallel:${!N4} connected:${conn}`;st[k]=(st[k]||0)+1}
console.log('independently confirmed',ok,'of',F.length);console.log(st);
const f=F.reduce((a,b)=>a.N<b.N?a:b);const ed=pr.filter((_,k)=>f.ex[5]>>k&1);console.log('6-extension example down',f.down.join(),'nonedges',JSON.stringify(pr.filter((_,k)=>!(f.ex[5]>>k&1))));
const rel=[];f.down.forEach((d,v)=>{for(let u=0;u<n;u++)if(d>>u&1)rel.push([u,v])});
const pos=[];(function g(o){if(o.length===n){pos.push(o);return}for(let v=0;v<n;v++)if(!o.includes(v)&&rel.every(([a,b])=>b!==v||o.includes(a)))g([...o,v])})([]);
for(const o of pos){const r=[];for(let i=1;i<n;i++)r.push([o[i-1],o[i]]);const c=avg(n,ed,r).co;console.log(o.join(''),[c[7],c[5],c[3],c[1]].join(' '))}
