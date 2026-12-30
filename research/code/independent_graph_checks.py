"""Independent integer checks for the uploaded diameter-five witness and cycle subclass."""
from collections import Counter
from itertools import combinations, product
from math import comb
from fractions import Fraction


def diameter_hist(N, M, L):
    """Compute full H coefficient dictionary by grouping graph symmetry classes."""
    assert M%2 == 0
    n=N+M+L+4
    h=Counter()
    def E(b,k): h[b]+=k
    def W(d,k): h[d]-=k
    # All edge product categories
    E(1,comb(N,2))
    E(4+L,N)
    E(2,N*M)
    E(5+L,M)
    E(4,comb(M,2)-M//2)
    for k in range(3): # bridge h-p1, p1-p2, p2-p3
        c=N+M+1+k
        E(c*(n-c),1)
    E(n-1,L)
    # Wiener categories
    W(1,comb(N+M+1,2)-M//2)
    W(2,M//2)
    for i in [1,2,3]:
        W(i+1,N+M)
        W(i,1)
    W(5,(N+M)*L)
    W(4,L)
    W(1,2); W(2,1) # p1-p2, p2-p3, p1-p3
    for i in [1,2,3]: W(i,L) # p3/p2/p1 to leaf
    W(2,comb(L,2))
    return {b:f for b,f in h.items() if f}


def diameter_direct(N,M,L):
    n=N+M+L+4
    g=[set() for _ in range(n)]
    def edge(a,b):
        g[a].add(b);g[b].add(a)
    for a,b in combinations(range(N+M+1),2):
        if not (a>=N+1 and (a-(N+1))%2==0 and b==a+1): edge(a,b)
    for a,b in [(N,N+M+1),(N+M+1,N+M+2),(N+M+2,N+M+3)]: edge(a,b)
    for v in range(N+M+4,n): edge(N+M+3,v)
    d=[]
    for s in range(n):
        row={s:0}; q=[s]
        for u in q:
            for v in g[u]:
                if v not in row:
                    row[v]=row[u]+1;q.append(v)
        d.append(row)
    hist=Counter()
    for a,b in combinations(range(n),2):
        hist[d[a][b]]-=1
        if b in g[a]:
            hist[sum(d[v][a]<d[v][b] for v in range(n))*sum(d[v][a]>d[v][b] for v in range(n))]+=1
    assert max(max(row.values()) for row in d)==5
    return {b:f for b,f in hist.items() if f}


def root_floor(a,q):
    # Newton iteration on positive integers; maintain upper estimate.
    x=1<<((a.bit_length()+q-1)//q)
    while True:
        y=((q-1)*x+a//(x**(q-1)))//q
        if y>=x: break
        x=y
    assert x**q <= a < (x+1)**q
    return x


def exact_eval_interval(hist,p,q,scale):
    lo=hi=0
    for b,c in hist.items():
        z=root_floor(b**p*scale**q,q)
        if c>=0: lo+=c*z;hi+=c*(z+1)
        else: lo+=c*(z+1);hi+=c*z
    return lo,hi


def cycle_direct(leaves):
    k=len(leaves);n=k+sum(leaves)
    adj=[0]*n
    def e(u,v):
        adj[u]|=1<<v;adj[v]|=1<<u
    for i in range(k): e(i,(i+1)%k)
    v=k
    for i,c in enumerate(leaves):
        for j in range(c): e(i,v);v+=1
    out=[0]*(n+1)
    def bits(s):
        while s:
            b=s&-s;s^=b;yield b.bit_length()-1
    for s in range(1,1<<n):
        seen=s&-s;todo=seen
        while todo:
            b=todo&-todo;todo^=b
            more=adj[b.bit_length()-1]&s&~seen
            todo|=more;seen|=more
        if seen!=s:continue
        color=s
        while True:
            orig=color
            for u in bits(color):
                f=adj[u]&~color
                if f and not(f&(f-1)):color|=f
            if orig==color:break
        if color==(1<<n)-1:out[n-s.bit_count()]+=1
    return out


def cycle_formula(leaves):
    n=len(leaves)+sum(leaves);k=len(leaves)
    roots=[i for i,c in enumerate(leaves) if c>=2]
    A=[1]
    def mul(a,b):
        z=[0]*(len(a)+len(b)-1)
        for i,u in enumerate(a):
            for j,v in enumerate(b):z[i+j]+=u*v
        return z
    for i in roots:A=mul(A,[1,leaves[i]])
    Z=A+[0]*(n+1-len(A))
    for j,u in enumerate(roots):
        v=roots[(j+1)%len(roots)];h=(v-u-1)%k
        for off in range(1,h+1):
            for i,c in enumerate(A):Z[i+off]+=(h-off+1)*c
        if h:
            B=[0,0,leaves[u]*leaves[v]]
            for i in roots:
                if i not in (u,v):B=mul(B,[1,leaves[i]])
            for i,c in enumerate(B):Z[i+h]-=c
    return Z


if __name__=="__main__":
    for N,M,L in product([2,4,6],[2,4,6],[1,3,5]):
        assert diameter_direct(N,M,L)==diameter_hist(N,M,L)
    print("PASS independent full diameter histograms matched BFS on 27 reduced witnesses",flush=True)
    t=10**80;N=t**100;hist=diameter_hist(N,1000*t,203*t)
    assert sum(hist.values())<0
    assert sum(b*c for b,c in hist.items())>0
    for p,q,sign in [(4,5,1),(19,20,-1)]:
        s=10**8
        lo,hi=exact_eval_interval(hist,p,q,s)
        assert lo>0 if sign==1 else hi<0
        # exact coarse enclosure in thousandths (no float)
        d=s*N*t
        a=lo*1000//d; b=(hi*1000+d-1)//d
        print("PASS full diameter witness x=%d/%d, H/(Nt) in [%d/1000,%d/1000]"%(p,q,a,b),flush=True)
    tested=0
    for k in range(3,7):
        for leaves in product([0,2,3],repeat=k):
            if sum(v>0 for v in leaves)<2 or k+sum(leaves)>12:continue
            direct=cycle_direct(leaves);formula=cycle_formula(leaves)
            assert direct==formula,(leaves,direct,formula)
            while direct and direct[-1]==0:direct.pop()
            down=False
            for a,b in zip(direct,direct[1:]):
                if a>b:down=True
                if down:assert a>=b,(leaves,direct)
            tested+=1
    print("PASS independent brute connected zero forcing vs cycle subclass formula on",tested,"graphs",flush=True)
