// Floating-point checks for notes/p-stam.md (not part of the proof). node p-stam-verify.cjs [ms]
const {poly,conv,roots,coupling,score,np,app}=require('./finite-free.cjs');const T=+process.argv[2]||15000;
const G=()=>{let s=0;for(let i=0;i<12;i++)s+=Math.random();return s-6};const P=[1.05,1.2,1.5,1.8,1.95,2];
// roots with gaps bounded away from 0 to keep double precision meaningful
const gen=n=>{let x=0;const a=[];for(let i=0;i<n;i++){a.push(x);x+=.15+Math.random()**4*4}const m=a.reduce((p,q)=>p+q)/n;return a.map(v=>v-m)};
const sym=n=>{const a=gen(n);return a.map((v,i)=>(v-a[n-1-i])/2)};
let c=0,min=1e9,mr=1e9,maxsc=0,maxds=0,t0=Date.now();
while(Date.now()-t0<T){const n=2+Math.floor(Math.random()*9),k=Math.exp(G()/2);const al=sym(n),be=gen(n).map(x=>x*k);const f=gen(n),h=f.map(x=>-x).reverse();
 for(const [a,b,w] of[[al,be,0],[f,h,1]]){const C=coupling(a,b),sg=score(C.g),sa=score(a),sb=score(b);const ea=app(C.E,sa),eb=app(C.F,sb);const S=Math.max(...sg.map(Math.abs),1);for(let i=0;i<n;i++)maxsc=Math.max(maxsc,Math.abs(ea[i]-sg[i])/S,Math.abs(eb[i]-sg[i])/S);
  for(const M of[C.E,C.F])for(let i=0;i<n;i++){maxds=Math.max(maxds,-Math.min(...M[i]),Math.abs(M[i].reduce((x,y)=>x+y)-1),Math.abs(M.reduce((x,r)=>x+r[i],0)-1))}
  for(const p of P){const e=1/(p-1),q=np(sg,p)**-e/(np(sa,p)**-e+np(sb,p)**-e);if(w)mr=Math.min(mr,q);else min=Math.min(min,q)}c++}}
console.log('pairs',c,'min quotient LHS/RHS: one symmetric',min.toFixed(12),' reflected pair',mr.toFixed(12));console.log('max error score identity',maxsc.toExponential(2),' double stochasticity',maxds.toExponential(2));
// Limit of the method. alpha=beta=(n-1,-1,...,-1): P_alpha # P_alpha has the exact roots n-2+-sqrt(n) and -2 (n-2 times).
// (Root finding is useless here because of the multiple root, so the closed form is used. p=2 must give exactly 1.)
const R=(n,p)=>((n-2+Math.sqrt(n))**p+(n-2-Math.sqrt(n))**p+(n-2)*2**p)/(2*((n-1)**p+n-1));
for(const n of [4,6,8,10,20,50,200])console.log('n',n,[1.05,1.2,1.5,1.8,1.95,2].map(p=>p+': '+R(n,p).toFixed(5)).join('  '));
for(const p of [1.05,1.2,1.5,1.8,1.95]){let n=4;while(R(n,p)<=1+1e-12&&n<1e7)n++;console.log('p',p,'first n>=4 with linear ratio >1:',n,R(n,p).toFixed(7))}
