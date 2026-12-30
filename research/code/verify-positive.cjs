// Independent rational bounds for Z_{99/100}: compare F directly with known
// Cauchy probability thresholds, no trigonometric inversion of F.
// Node.js. Uses the classical 20-place decimal enclosure of pi.
const assert=require("node:assert/strict");
const S=10n**20n,pi=314159265358979323846n,N=16384n;
const factorial=[1n]; for(let j=1n;j<=43n;j++)factorial.push(factorial.at(-1)*j);
// Evaluate sine of pi*j/(100N) to absolute error 32/S by exact term division.
// Substitution error <2/S, truncation through degree 41 <1/S, 21 floors.
function sin(j){
 let v=pi*j/(100n*N),a=0n,b=v;
 for(let k=1;k<=41;k+=2){
   a+=(k%4===1?1n:-1n)*(b/factorial[k]); b=b*v*v/(S*S);
 }
 // floors in b account for <(1+pi^2+...+pi^(k-3))/k! per term
 // in scaled units, total <1. The signed sum has ample extra allowance.
 assert(a>32n);return a;
}
function expBound(a,b,up){
 if(a>=64n*b)return up?1n:0n; // exp(-64)<10^-20
 const v=a*S/(64n*b)+(up?0n:1n);
 // v/S in [0,1]. Bound exp(-v/S) by alternating sum through 23.
 let sum=0n,t=S;
 for(let k=0;k<=23;k++){
   sum+=(k%2? -t:t);t=t*v/(S*BigInt(k+1));
 }
 // each truncated term error <2/S, alternating tail <1/S
 let z=sum+(up?50n:-50n);
 return z**64n/(S**63n)+(up?1n:0n);
}
// F_Cauchy(c/1000)=1-atan(1000/c)/pi. Bound by alternating series.
function threshold(c,up){
 let l=0n,h=0n;
 for(let j=0n;j<100n;j++){
   let k=2n*j+1n,t=S*1000n**k/(k*c**k);
   if(j%2n){l-=t+1n;h-=t;}else{l+=t;h+=t+1n;}
 }
 h+=S*1000n**201n/(201n*c**201n)+1n;
 return up?S-l*S/(pi+1n):S-h*S/pi-1n;
}
const checks=[[101n,1357n],[106n,2826n],[111n,4307n]];
let sums=[0n,S,0n];
for(let j=1n;j<N;j++){
 const a=sin(99n*j),b=sin(j),c=sin(100n*j);
 for(let i=0;i<3;i++){
   const up=i===1,e=up?-32n:32n;
   sums[i]+=expBound(((a+e)*100n)**99n*(b+e),((c-e)*checks[i][0])**99n*(c-e),up);
 }
}
for(let i=0;i<3;i++){
 const h=threshold(checks[i][1],i!==1);
 const margin=(i===1?-1n:1n)*(sums[i]-N*h);
 console.log(checks[i],"margin in 10^-8 units at least",margin*100000000n/(N*S));assert(margin>0n);
}
assert(checks[0][1]+checks[2][1]>2n*checks[1][1]);
