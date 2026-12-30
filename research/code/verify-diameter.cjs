/* Integer certificate of two strict interior signs for diameter five.
   Units of 10^-6 for base powers. The upper error bound follows the note. */
const assert=require("node:assert/strict");
const t=10n**80n, scale=10n**6n;
function floorPow(b,p,q){
  const n=b**p * scale**q;
  let l=0n,h=b*scale+1n;
  while(h-l>1n){
    const m=(l+h)/2n;
    if(m**q<=n)l=m;else h=m;
  }
  assert(l**q<=n&&(l+1n)**q>n);
  return l;
}
for(const [p,q,sgn] of [[4n,5n,1],[19n,20n,-1]]){
  const a=floorPow(2n,p,q), b=floorPow(5n,p,q);
  let lower=1000n*(a-scale)-203n*(b+1n),upper=lower+1203n;
  console.log(p,q,'main term in millionths',lower,upper);
  assert(sgn>0?lower>scale:upper< -scale);
}
// H <= 2000t outside neutral clique. Bound the total error divided by Nt by
// 9/t + 204/t^(1/20) + 2*2000^3/t^3. Here N=t^100.
const u=10n**4n;assert(u**20n===t);
assert(10n*(9n*t**2n+204n*t**3n/u+2n*2000n**3n)<t**3n);
console.log('PASS, absolute normalized error below 0.1');
