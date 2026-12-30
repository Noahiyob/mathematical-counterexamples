'use strict';
// node research/code/ineq-star.cjs
// Exact comparisons of CDFs at x=log(1+1/a). No log or exp evaluation.
const assert = require('node:assert/strict');
function compare(L,T,a) {
  const b = a + 1n;
  const numerator = R => R.reduce((p,k) => p*(b**k - a**k), 1n);
  const sum = R => R.reduce((s,k) => s+k, 0n);
  const B = T.map(k => 2n*k);
  const d = numerator(L)*b**sum(B) - numerator(B)*b**sum(L);
  return d < 0n ? '-' : d > 0n ? '+' : '=';
}
function check(L,T,A,expected) {
  assert.equal(L.length,T.length);
  let gap = 0n;
  for (let i=0; i<L.length; ++i) {
    for (const V of [L,T]) assert(V[i]>(V[i-1]??0n));
    gap += L[i]-T[i];
    assert(i===L.length-1 ? gap===0n : gap>0n);
  }
  for (let j=1; j<A.length; ++j) assert(A[j]<A[j-1]);
  const signs = A.map(a => compare(L,T,a)).join('');
  assert.equal(signs,expected);
  console.log(L.join(','),T.join(','),A.join(','),signs);
}
check([2n,5n,6n], [1n,2n,10n], [20n,1n], '-+');
check([2n,5n,6n,7n], [1n,2n,8n,9n], [20n,1n], '-+');
check([16n,20n,1200n,7189n], [5n,20n,400n,8000n], [8000n,2000n,200n,10n], '-+-+');
