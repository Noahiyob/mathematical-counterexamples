# Independent inclusion-exclusion on undominated vertices; reads only the archive.
import json,itertools
from pathlib import Path
z=json.loads((Path(__file__).parent/'../checkpoints/poly16small.json').read_text(encoding='utf-8-sig'))
V=1;E=0
for row in z['certificate']:
 g=row['G'];a=row['A'];n=len(g);m=int(row['count']);assert 0<a<1<<n and m>0
 for i,x in enumerate(g):
  assert (x & (1<<i)) and 0<x<1<<n
  for j in range(n):assert bool(x & (1<<j))==bool(g[j]&(1<<i))
 seen=a
 while True:
  old=seen
  for i,x in enumerate(g):
   if old & (1<<i):seen |= x
  if seen==old:break
 assert seen==(1<<n)-1
 V+=m*n;E+=m*(a.bit_count()+sum(g[j].bit_count()-1 for j in range(n))//2)
assert (V,E)==(2484,4833)
print('order',V,'size',E,'types',len(z['certificate']))

def ie(g,req,x):
 # Each chosen undominated vertex forbids selecting any of its closed neighbors.
 s=ds=0; D=len(g);c=req
 while True:
  U=0
  for i,v in enumerate(g):
   if c>>i&1:U|=v
  k=D-U.bit_count();sign=(-1)**c.bit_count()
  s+=sign*(1+x)**k
  if k:ds+=sign*k*(1+x)**(k-1)
  if c==0:break
  c=(c-1)&req
 return s,ds
for x in range(-2,-22,-2):
 P=Q=1;dp=dq=0
 for r in z['certificate']:
  g=r['G'];A=r['A'];n=len(g);m=int(r['count']);f=(1<<n)-1
  a,da=ie(g,f,x);b,db=ie(g,f^A,x)
  dp=dp*a**m+P*m*a**(m-1)*da;P*=a**m
  dq=dq*b**m+Q*m*b**(m-1)*db;Q*=b**m
 D=P+x*Q;dD=dp+Q+x*dq
 print(x,'zero',D==0,'mod1009',D%1009,'derivative mod1009',dD%1009)
 if x==-16:assert D==0 and dD!=0
 elif x!=-2:assert D!=0
