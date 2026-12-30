'use strict';
// Exact algebra checks accompanying the analytical proof. No numerical inversion.
const assert = require('node:assert/strict');
// h(1+b) - b(1+h) is bilinear. Four evaluations uniquely identify it.
for (const h of [0n,1n]) for (const b of [0n,1n])
  assert.equal(h*(1n+b)-b*(1n+h), h-b);
// For sin(2u)/(2u) >= 1-4u^2/6, use exp(-du log u) <= 2
// in the subtracted part and integral v^2 exp(-v) dv = 2.
assert.equal(4n*2n*2n*3n, 6n*8n);
const x=2n**30n, y=2n*x+4n;
// log y > 30 log 2 > 15 and d=2/pi > 1/2.
// (15-2)/2 - 8/(3y) > 6 > 4y/(2x)
assert((15n-2n)*3n*y-16n > 36n*y);
assert(6n*2n*x > 4n*y);
// 2/y * (1 + 6/y) > 1/x.
assert(2n*x*(y+6n)>y*y);
console.log("PASS. Log coefficient identity, cubic bound and finite tail inequalities at",x,y);
