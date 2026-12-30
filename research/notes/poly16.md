# A connected graph with simple ordinary domination root −16

**PEAK Conjecture Lab · Noah Iyob (project owner) · Research checkpoint: 29 December 2026**
Research note, posted 30 December 2026 after internal mathematical review. Not peer-reviewed; priority remains provisional.

## Result and scope

For a finite simple connected graph H write D(H,x) for the sum of x raised to the cardinality of S over all dominating vertex subsets S. A vertex in S dominates itself. Connectivity of S is immaterial.

**Theorem.** A connected simple graph on 2,484 vertices with 4,833 edges has −16 as a simple zero of D. The same polynomial is nonzero at −4, −6, −8, −10, −12, −14, −18 and −20.

[Alikhani and Griswold](https://arxiv.org/pdf/2608.00109), §4 question 1, ask which additional negative integers after −4 can be reached by cancellations of branch factors. Their particular examples −6 and −8 were previously attained. The literature review in [Schubr, edition 4](https://research.luminaryoddities.org/LO-2026-0633/v/4/files/domination_roots_minus_six_minus_eight_prescribed_multiplicities_ed4.pdf), pp. 1–2, credits MathArena with −6 and −8 and [Aryan Poonacha](https://doi.org/10.5281/zenodo.24606431) with independent multiplicities at −4 through −10 in steps of two. We use the same central vertex method. The contribution proposed here is a further value, −16. Neither the order nor the number of branch types is claimed optimal.

## Graph and proof

Each row below gives the number of copies, an attachment mask A and the closed-neighborhood masks of a graph B on vertices numbered from 0. Bit j means 2^j. Use disjoint copies of all rows, add a new center w and in every copy join w to precisely the vertices in A. The masks include their own bits and are symmetric. Each component of each copy meets A. The code below checks these properties and counts the vertices and edges, establishing simplicity and connectivity.

~~~
copies  A  closed neighborhoods
    44   1  1
     1  13  11 7 30 29 60 48
    14   4  11 7 46 29 120 116 112
     9  10  11 23 78 29 58 48 68
     5   7  23 79 47 30 25 100 98
     2  98  23 15 47 126 121 60 88
     5  14  75 23 46 29 58 116 97
    26   1  39 103 95 60 124 123 118
     5  19  15 15 95 63 28 104 100
    16  67  15 15 47 31 120 116 112
     5  15  111 31 31 63 126 121 113
     1 187  7 23 15 12 114 112 240 192
     8  16  7 7 15 28 56 240 96 160
     7  19  15 15 31 63 92 168 208 224
    23 165  71 199 31 60 60 56 195 194
    15   1  7 71 15 124 152 104 106 144
     1  19  79 47 31 31 60 50 193 192
     5   8  23 79 31 62 61 184 66 160
    10  12  151 143 31 62 61 120 96 131
     2  25  23 143 63 62 61 124 96 130
     6  37  23 47 31 94 61 50 200 192
    10 162  55 15 79 62 25 105 228 192
     1  70  55 143 143 126 25 41 200 198
     9  64  39 39 31 188 124 59 208 200
    13  23  15 15 63 127 60 188 200 224
    22  77  139 39 94 29 124 50 212 193
     2 105  139 39 94 29 124 50 212 193
     7  21  11 71 174 157 56 116 226 204
     3  27  151 47 95 158 61 50 68 137
     9 137  23 47 95 30 189 50 196 208
     7  52  55 47 159 62 125 123 240 196
    16   7  23 15 159 126 125 184 216 228
     4  73  23 111 111 30 185 54 70 144
    15 128  23 111 31 30 253 50 210 208
     1  75  7 143 127 142 20 36 196 202
     1 103  151 143 127 158 157 36 68 155
    10 160  151 143 127 158 157 36 68 155
     7 145  143 207 175 159 120 116 114 143
    13  37  79 159 63 255 190 124 233 218
~~~

Let P be the product of D(B,x) over all copies and Q the analogous product using subsets required to dominate only the vertices outside A. A singleton branch forces the center to be dominated whenever it is omitted. When w is selected, all of A are dominated from outside each branch. The choices in distinct copies are therefore independent in each case and

    D(H,x) = P(x) + x Q(x).

For clarity the entire finite calculation is specified below. In each branch enumerate masks i from 0 through 2^n−1. A vertex j is dominated precisely if its neighborhood mask intersects i. Add x^k for each qualifying subset of cardinality k to the appropriate sum and k x^(k−1) to its derivative, interpreted as zero at k=0. Each sum has at most 256 terms. The product rule combines these evaluations using integer arithmetic.

The calculation gives P(−16) = 16 Q(−16) exactly. The derivative P′(−16) + Q(−16) − 16 Q′(−16) is 601 modulo 1009 and hence nonzero. The values of D at the other eight points in the order listed in the theorem are respectively 684, 953, 34, 1003, 560, 573, 567, 182 modulo 1009. These computations prove the theorem.

## Reproduction

Run the following standalone Node.js program (version 18 or later). It embeds the table as rows in the same order. No packages are required.

~~~js
"use strict";
// Direct subset enumeration. Run with Node 18 or later. No dependencies.
const assert=require("node:assert/strict");

const order=2484,certificate=[
[44,1,1],
[1,13,11,7,30,29,60,48],
[14,4,11,7,46,29,120,116,112],
[9,10,11,23,78,29,58,48,68],
[5,7,23,79,47,30,25,100,98],
[2,98,23,15,47,126,121,60,88],
[5,14,75,23,46,29,58,116,97],
[26,1,39,103,95,60,124,123,118],
[5,19,15,15,95,63,28,104,100],
[16,67,15,15,47,31,120,116,112],
[5,15,111,31,31,63,126,121,113],
[1,187,7,23,15,12,114,112,240,192],
[8,16,7,7,15,28,56,240,96,160],
[7,19,15,15,31,63,92,168,208,224],
[23,165,71,199,31,60,60,56,195,194],
[15,1,7,71,15,124,152,104,106,144],
[1,19,79,47,31,31,60,50,193,192],
[5,8,23,79,31,62,61,184,66,160],
[10,12,151,143,31,62,61,120,96,131],
[2,25,23,143,63,62,61,124,96,130],
[6,37,23,47,31,94,61,50,200,192],
[10,162,55,15,79,62,25,105,228,192],
[1,70,55,143,143,126,25,41,200,198],
[9,64,39,39,31,188,124,59,208,200],
[13,23,15,15,63,127,60,188,200,224],
[22,77,139,39,94,29,124,50,212,193],
[2,105,139,39,94,29,124,50,212,193],
[7,21,11,71,174,157,56,116,226,204],
[3,27,151,47,95,158,61,50,68,137],
[9,137,23,47,95,30,189,50,196,208],
[7,52,55,47,159,62,125,123,240,196],
[16,7,23,15,159,126,125,184,216,228],
[4,73,23,111,111,30,185,54,70,144],
[15,128,23,111,31,30,253,50,210,208],
[1,75,7,143,127,142,20,36,196,202],
[1,103,151,143,127,158,157,36,68,155],
[10,160,151,143,127,158,157,36,68,155],
[7,145,143,207,175,159,120,116,114,143],
[13,37,79,159,63,255,190,124,233,218]
].map(([count,A,...G])=>({G,A,count}));
let vertices=1,edges=0,leaf=false;
function pop(i){return i?pop(i&(i-1))+1:0}
for(let {G,A,count} of certificate){
 let n=G.length, full=(1<<n)-1, m=Number(count);
 assert(n>0&&n<=15&&A>0&&A<=full&&Number.isInteger(A)&&Number.isSafeInteger(m)&&m>0);
 let seen=A;
 for(let i=0;i<n;i++){
   assert(Number.isInteger(G[i])&&G[i]>0&&G[i]<=full&&(G[i]>>i&1));
   for(let j=0;j<n;j++){
     assert.equal(G[i]>>j&1,G[j]>>i&1);
     if(seen>>j&1)seen|=G[j];
   }
 }
 assert.equal(seen,full); leaf||=n===1;
 vertices+=n*m;
 edges+=m*(pop(A)+(G.reduce((z,g)=>z+pop(g),0)-n)/2);
}
assert(leaf);assert.equal(vertices,Number(order));
console.log({vertices,edges,types:certificate.length});
for(let r=2n;r<=20n;r+=2n){
 let P=1n,Q=1n,dP=0n,dQ=0n,x=-r;
 for(let {G,A,count} of certificate){
   let a=0n,b=0n,c=0n,d=0n,full=(1<<G.length)-1,m=BigInt(count);
   for(let i=0;i<=full;i++){
     let k=BigInt(pop(i)),w=x**k,dw=w*k/x;
     let hits=G.map(g=>Boolean(g&i));
     if(hits.every(Boolean)){a+=w;c+=dw}
     if(hits.every((z,j)=>z||(A>>j&1))){b+=w;d+=dw}
   }
   if(r===16n)assert(a&&b);
   dP=dP*a**m+P*m*a**(m-1n)*c; P*=a**m;
   dQ=dQ*b**m+Q*m*b**(m-1n)*d; Q*=b**m;
 }
 let D=P+x*Q,Der=dP+Q+x*dQ;
 console.log(x,D===0n?"root":"nonroot","D mod 1009",(D%1009n+1009n)%1009n,"derivative mod 1009",(Der%1009n+1009n)%1009n);
 if(r===16n){assert.equal(D,0n);assert.notEqual(Der,0n)}
}


~~~

## Discovery and attribution

One required singleton contributes the ratio 16/15 between its two sums at −16. Other branches therefore need ratios multiplying to 15. We screened rational ratios by their prime factors and used a linear program to find a sparse rational combination of their prime exponent vectors representing 15. To make the multiplicities integral, we supplemented the chosen basis with four additional columns and matched pairs by a residue of a basis coordinate. All resulting multiplicities were checked for nonnegativity and integrality. The resulting graph can be checked without reproducing the optimization.

A separate computational check used inclusion–exclusion to evaluate the branch sums. The prior-work attribution to Poonacha is via Schubr. The original Zenodo deposit was unavailable during drafting.


## Scope and priority

This is an additional construction at -16, not the first disproof of the integer-root conjecture or a solution for all negative integers. Some cited prior deposits were not directly accessible, so priority remains especially uncertain. A bounded literature screen did not identify an earlier equivalent result for the specified new scope; this is not a worldwide priority claim.
