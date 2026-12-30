'use strict';
// Fixed-point enclosures [l/S,h/S]. BigInt only for all analytic computations.
const assert = require('node:assert/strict');
const S=10n**24n, PI=[3141592653589793238462643n,3141592653589793238462644n];
const N=32768n;
// Certify the decimal enclosure of pi by Machin's formula and alternating series.
function atanReciprocal(q) {
  const W=S*S;
  let l=0n,h=0n;
  for(let j=0n;j<=40n;j++){
    const v=(2n*j+1n)*q**(2n*j+1n);
    if(j%2n){l-=ceil(W,v);h-=W/v;}
    else {if(j<40n)l+=W/v;h+=ceil(W,v);}
  }
  return [l,h];
}
const u=atanReciprocal(5n),v=atanReciprocal(239n);
assert(PI[0]*S<=16n*u[0]-4n*v[1]&&16n*u[1]-4n*v[0]<=PI[1]*S);
function ceil(a,b){assert(a>=0n&&b>0n);return (a+b-1n)/b;}
function ratio([a,b],u,v){return [a*u/v,ceil(b*u,v)];}
function mul([a,b],[c,d]){return [a*c/S,ceil(b*d,S)];}
function div([a,b],[c,d]){assert(a>=0n&&c>0n);return [a*S/d,ceil(b*S,c)];}
const one=[S,S];
// Taylor lower partial sum j=17 and upper j=18, alternating tail decreasing.
function trig(t,odd=1n){
  const sq=mul(t,t);
  let term=odd?t:one,[lo,hi]=term;
  for(let j=1n;j<=18n;j++){
    const k=2n*j+odd;
    term=ratio(mul(term,sq),1n,k*(k-1n));
    if(j%2n){lo-=term[1]; hi-=term[0];}
    else {if(j<18n) lo+=term[0]; hi+=term[1];}
  }
  return [lo,hi];
}
function pow(x,n){
  let r=one;
  for(;n>0n;n/=2n){if(n%2n) r=mul(r,x); x=mul(x,x);}
  return r;
}
// max(0,1-t/m)^m <= exp(-t) <= (1+t/m)^(-m).
function expneg([l,h]){
  const m=1n<<40n;
  let a=S-ceil(h,m),b=ceil(S*S,S+l/m);
  if(a<0n) a=0n;
  for(let j=0;j<40;j++){a=a*a/S; b=ceil(b*b,S);}
  return [a,b];
}
const points=[101n,106n,111n];
const powers=points.map(p=>pow(ratio(one,p,100n),99n));
const sums=points.map(()=>[0n,S]); // endpoints bounded by 0 and 1
for(let j=1n;j<N;j++){
  const t=ratio(PI,j,N), den=trig(t);
  const a=div(trig(ratio(t,99n,100n)),den);
  const b=div(trig(ratio(t,1n,100n)),den);
  const B=mul(pow(a,99n),b);
  powers.forEach((v,i)=>{
    const [l,h]=expneg(div(B,v));
    sums[i][0]+=l; sums[i][1]+=h;
  });
}
const G=sums.map(([l,h],i)=>{
  const F=ratio([l,h],1n,N);
  assert(F[0]>S/2n&&F[1]<S);
  const t=mul(PI,[S-F[1],S-F[0]]);
  const H=div(trig(t,0n),trig(t));
  console.log('100y, F bounds, Cauchy quantile bounds (all bounds scaled by 10^6)',
    points[i],ratio(F,10n**6n,S),ratio(H,10n**6n,S));
  return H;
});
assert(G[0][0]+G[2][0]>2n*G[1][1]);
console.log('PASS: strict violation of midpoint concavity.');
