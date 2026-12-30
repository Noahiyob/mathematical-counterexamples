// Integer-only exhaustion for averages over linear extensions, orders 4..7. No floating point. Shares no code with the JavaScript programs.
// Posets: all transitive relations contained in i<j (every finite poset has such a labelling), reduced by a brute-force canonical form.
// Coefficients: Leibniz expansion of det(xI+iB) over permutations; the average for the graph g is a sum over permutations whose edge support lies in g.
// y=x^2: x^(n mod 2) * (a y^h + b y^(h-1) + ...). For h=2: disc=b^2-4ac. For h=3: cubic discriminant in Int128.
// Magnitudes (n=7): a<=5040, |b|<=21a, |c|<=35*9a, |d|<=7*225a, so every term is below 2^90. The bounds are asserted.
using System.Collections.Concurrent; using System.Numerics;
static class P {
  static List<int[]> Perms(int n){ var r=new List<int[]>(); void F(int[] p,int k){ if(k==n){r.Add((int[])p.Clone());return;} for(int i=k;i<n;i++){(p[k],p[i])=(p[i],p[k]);F(p,k+1);(p[k],p[i])=(p[i],p[k]);} } F(Enumerable.Range(0,n).ToArray(),0); return r; }
  static int Sign(int[] p){ int s=1; for(int i=0;i<p.Length;i++) for(int j=0;j<i;j++) if(p[j]>p[i]) s=-s; return s; }
  static void Main(string[] args){
    foreach(int n in new[]{4,5,6,7}) Run(n);
  }
  static void Run(int n){
    var sw=System.Diagnostics.Stopwatch.StartNew(); int m=n*(n-1)/2; var id=new int[n,n]; var pr=new List<(int,int)>();
    for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){ id[i,j]=id[j,i]=pr.Count; pr.Add((i,j)); }
    var perms=Perms(n); var map=perms.Select(p=>pr.Select(e=>(p[e.Item1],p[e.Item2])).ToArray()).ToArray();
    // transitive relations
    var rel=new List<int>(); for(int r=0;r<1<<m;r++){ bool ok=true; for(int i=0;i<n&&ok;i++) for(int j=i+1;j<n&&ok;j++) if((r>>id[i,j]&1)!=0) for(int k=j+1;k<n;k++) if((r>>id[j,k]&1)!=0&&(r>>id[i,k]&1)==0){ok=false;break;} if(ok) rel.Add(r); }
    // canonical form: maximum over all relabellings that keep the relation inside i<j
    var canon=new ConcurrentDictionary<int,byte>(); Parallel.ForEach(Partitioner.Create(0,rel.Count),new ParallelOptions{MaxDegreeOfParallelism=12},R=>{ for(int q=R.Item1;q<R.Item2;q++){ int r=rel[q],best=-1; foreach(var mp in map){ int v=0; bool ok=true; for(int t=r;t!=0;t&=t-1){ var (a,b)=mp[BitOperations.TrailingZeroCount(t)]; if(a>b){ok=false;break;} v|=1<<id[a,b]; } if(ok&&v>best) best=v; } canon.TryAdd(best,0);} });
    var posets=canon.Keys.OrderBy(x=>x).ToArray(); int h=n/2, G=1<<m;
    // Leibniz terms with an even number 2k>=4 of moved points: value sign * i^{2k} * prod_{i} o(i,s(i)), o=+1 if i before s(i), else -1
    var terms=perms.Select(p=>(p,s:Sign(p),mv:Enumerable.Range(0,n).Count(i=>p[i]!=i))).Where(t=>t.mv>=4&&t.mv%2==0).Select(t=>{int sup=0; for(int i=0;i<n;i++) if(t.p[i]!=i) sup|=1<<id[i,t.p[i]]; return (t.p,s:t.mv%4==0?t.s:-t.s,k:t.mv/2,sup);}).ToArray();
    long badPairs=0; int badPosets=0; long pairs=0; var bag=new ConcurrentBag<(int r,int N,int cnt)>();
    Parallel.ForEach(Partitioner.Create(posets,EnumerablePartitionerOptions.NoBuffering),new ParallelOptions{MaxDegreeOfParallelism=12},()=>(new int[G],new int[G]),(r,st,buf)=>{
      var (c,d)=buf; Array.Clear(c); Array.Clear(d);
      // linear extensions as rank vectors
      var L=perms.Where(l=>{ for(int t=r;t!=0;t&=t-1){ var e=pr[BitOperations.TrailingZeroCount(t)]; if(l[e.Item1]>l[e.Item2]) return false; } return true; }).ToArray(); int N=L.Length;
      foreach(var t in terms){ int sum=0; foreach(var l in L){ int s=t.s; for(int i=0;i<n;i++) if(t.p[i]!=i&&l[i]>l[t.p[i]]) s=-s; sum+=s; } if(t.k==2) c[t.sup]+=sum; else d[t.sup]+=sum; }
      foreach(var T in new[]{c,d}) for(int b=1;b<G;b<<=1) for(int g=0;g<G;g+=2*b) for(int q=g;q<g+b;q++) T[q+b]+=T[q];
      int bad=0; for(int g=0;g<G;g++){ long a=N,b=-(long)N*BitOperations.PopCount((uint)g),cc=c[g],dd=d[g]; if(cc<0||cc>315L*N||dd>0||-dd>1575L*N) throw new Exception("bound");
        if(h==2){ if(b*b-4*a*cc<0) bad++; }
        else { long bb=b*b,c2=cc*cc; Int128 D=(Int128)bb*c2-(Int128)(4*a*cc)*c2-(Int128)(4*bb)*(b*dd)+(Int128)(18*a*b)*(cc*dd)-(Int128)(27*a*a)*(dd*dd); if(D<0) bad++; } }
      Interlocked.Add(ref badPairs,bad); Interlocked.Add(ref pairs,G); if(bad>0){Interlocked.Increment(ref badPosets); bag.Add((r,N,bad));} return buf; },_=>{});
    Console.WriteLine($"n={n}: posets {posets.Length}, pairs {pairs}, failing posets {badPosets}, failing pairs {badPairs}, {sw.Elapsed.TotalSeconds:F1}s");
    if(n==7) Console.WriteLine("profile (extensions:failing graphs) "+string.Join(" ",bag.OrderBy(x=>x.N).ThenBy(x=>x.cnt).Select(x=>$"{x.N}:{x.cnt}")));
  }
}
