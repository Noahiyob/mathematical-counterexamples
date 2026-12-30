// Checks for papers/lp-stam-skew.tex. Floating point (supporting evidence), except the integer certificate in part 3.
'use strict';const F=require('./finite-free.cjs');const G=()=>Math.sqrt(-2*Math.log(1-Math.random()))*Math.cos(6.283185307179586*Math.random());
const N=(v,p)=>v.reduce((s,x)=>s+Math.abs(x)**p,0),clip=(x,t)=>Math.max(-t,Math.min(t,x));
// skew sign: +1 if sum clip_t(s)>=0 for all t, -1 if <=0 for all t, 0 if symmetric, NaN if mixed (breakpoints |s_i| suffice, piecewise linear in t)
const sk=s=>{let lo=0,hi=0;for(const t of s.map(Math.abs)){const m=s.reduce((a,x)=>a+clip(x,t),0);lo=Math.min(lo,m);hi=Math.max(hi,m)}const e=1e-9*N(s,1);return lo>=-e?(hi<=e?0:1):hi<=e?-1:NaN};
const rnd=n=>{const c=Math.random()<.5?1.5:.5,r=[0];for(let i=1;i<n;i++)r.push(r[i-1]+Math.exp(c*G()));return r};
let T=0,opp=0,badA=0,badB=0,minA=9,minB=9,mixed=0,badL=0;const t0=Date.now();
while(Date.now()-t0<20000){const n=3+Math.floor(Math.random()*6),a=rnd(n),b=rnd(n).map(x=>x*Math.exp(G()));const m=a.reduce((x,y)=>x+y)/n,k=b.reduce((x,y)=>x+y)/n;const A=a.map(x=>x-m),B=b.map(x=>x-k);const g=F.roots(F.conv(F.poly(A),F.poly(B),n));
 // numerical sanity: variance is additive
 const v=z=>z.reduce((s,x)=>s+x*x,0);if(Math.abs(v(g)-v(A)-v(B))>1e-8*v(g))continue;const sa=F.score(A),sb=F.score(B),sg=F.score(g),x=sk(sa),y=sk(sb);if(x!==x||y!==y)mixed++;
 for(const p of[1.05,1.2,4/3,1.5,1.7,1.9]){const e=-1/(p-1),l=Math.log(N(sg,p))*e,X=Math.log(N(sa,p))*e,Y=Math.log(N(sb,p))*e,M=Math.max(X,Y),q=Math.exp(l-M)/(Math.exp(X-M)+Math.exp(Y-M));T++;if(x*y<=0){opp++;minA=Math.min(minA,q);if(q<1-1e-7)badA++}const K=1+Math.min(p-1,1-p/2);const qb=q*K**(1/(p-1));minB=Math.min(minB,q);if(qb<1-1e-7)badB++;}}
console.log({tests:T,oppositeSkew:opp,violationsA:badA,minQuotientA:minA,violationsB:badB,minQuotientAll:minB,mixedSkewPairs:mixed});
// 2: linear estimate, family alpha=beta=(-1,..,-1,n-1): ratio >1 from n0(p) on
for(const p of[1.02,1.1,1.25,1.5,1.75,1.9,1.98]){const R=n=>((n-2+Math.sqrt(n))**p+Math.abs(n-2-Math.sqrt(n))**p+(n-2)*2**p)/(2*((n-1)**p+n-1));let n0=3;while(R(n0)<=1&&n0<1e9)n0=n0<1e5?n0+1:Math.ceil(n0*1.01);let best=0,arg=0;for(let n=3;n<1e12;n=Math.ceil(n*1.1)){if(R(n)>best){best=R(n);arg=n}}console.log(`p=${p}: first n with ratio>1: ${n0<1e5?n0:'about '+n0}, largest ratio ~${best.toFixed(4)} near n~${arg}, bound K_p=${(1+Math.min(p-1,1-p/2)).toFixed(4)}`)}
// 3: exact certificate p=3/2, n=16: (18^1.5+10^1.5+14*2^1.5)=  sqrt terms: 54*sqrt2 + 10*sqrt10 + 28*sqrt2 ; rhs 2*(15*sqrt15+15)
{const S=10n**40n,sq=x=>{let r=BigInt(Math.floor(Math.sqrt(Number(x))));let z=x,y=(z+1n)>>1n;while(y<z){z=y;y=(z+x/z)>>1n}return z};const s=k=>sq(BigInt(k)*S*S);const L=82n*s(2)+10n*s(10),R=30n*(s(15)+1n)+30n*S;console.log('n=16 p=3/2 exact: lhs>rhs',L>R,Number(L)/1e40,Number(R)/1e40)}
