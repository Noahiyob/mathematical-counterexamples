# A minimal eight-vertex counterexample to single crossing for connected zero-forcing polynomials

**PEAK Conjecture Lab — Noah Iyob (project owner), 27 December 2026**

## Statement

For a nonempty finite graph T, let Z_T(x) = sum_k c_k(T) x^k, where c_k(T) counts connected zero-forcing sets of cardinality k. An initially colored set S is a zero-forcing set if the repeated rule that a colored vertex with exactly one uncolored neighbor colors that neighbor eventually colors all vertices; it is connected if the subgraph induced by S is connected.

In [Mukherjee and Ray, *On the connected zero forcing polynomial of finite trees*, arXiv:2611.10985v4 (17 Dec 2026), Problem 6.7(3)](https://arxiv.org/html/2611.10985v4), the authors ask, among other questions, about a single-crossing property for graphs of equal order and different leaf counts.

The universal, orientation-independent version fails even for trees: there need not exist an ordering of two equal-order trees and a cutoff such that their coefficients are weakly ordered one way before the cutoff and the other way afterwards.

## Theorem and explicit counterexample

Take two trees on vertices 0 through 7 with edges:

- G: 01, 02, 03, 04, 05, 16, 67 (five leaves).
- H: 01, 02, 03, 14, 25, 46, 47 (four leaves).

Their connected zero-forcing polynomials are

    Z_G(x) = 5x^5 + 5x^6 + 5x^7 + x^8
    Z_H(x) = 4x^5 + 6x^6 + 4x^7 + x^8
    Z_G(x) - Z_H(x) = x^5 - x^6 + x^7.

The nonzero coefficient differences thus have signs +, -, +. Reversing the order gives -, +, -, so neither order gives a single crossing.

## Direct proof

Both examples consist of a stem joining all branching vertices (a single vertex in G) and disjoint pendant paths, called legs, attached to it.

Every branching vertex must belong to a connected zero-forcing set: if such a vertex v were initially uncolored, the connected initial set would lie in just one component of T-v, leaving at least two other components entirely uncolored. Even after v becomes colored, it cannot force into either such component, since it has at least two uncolored neighbors. Thus every branching vertex and the paths joining them are initially colored.

Along any leg, connectedness implies that initially colored vertices form a prefix (possibly empty) starting next to its branching vertex. At any branching vertex at most one attached leg can have an empty prefix: two empty legs would block forcing into either. Conversely these conditions suffice, because all initially represented legs can be forced to their ends, and each single unrepresented leg can be started by its branching vertex.

In G the branching vertex is 0, and the five leg lengths are 3,1,1,1,1. Set f=x+x^2+x^3. The possible prefixes on the long leg have weight f; each represented short leg contributes x. Counting no omitted leg, the omitted long leg, and one omitted short leg gives

    Z_G = x (f x^4 + x^4 + 4 f x^3)
        = 5x^5 + 5x^6 + 5x^7 + x^8.

In H the stem is 0-1-4. At vertex 0 the two leg lengths are 2,1; at vertex 4 both are 1. Each branching vertex must have at least one of its two leg prefixes nonempty. The corresponding factors are 2x+2x^2+x^3 and 2x+x^2. Therefore

    Z_H = x^3(2x + 2x^2 + x^3)(2x + x^2)
        = 4x^5 + 6x^6 + 4x^7 + x^8.

This proves the counterexample without relying on search.

## Discovery and minimality: exhaustive computational certificate

The example was found by enumerating all nonisomorphic trees of small order, calculating the connected zero-forcing polynomial by testing every nonempty vertex subset, and comparing pairs of equal order. All arithmetic is exact.

| vertices | nonisomorphic trees | unordered pairs with at least two sign changes |
|---:|---:|---:|
| 1 | 1 | 0 |
| 2 | 1 | 0 |
| 3 | 1 | 0 |
| 4 | 2 | 0 |
| 5 | 3 | 0 |
| 6 | 6 | 0 |
| 7 | 11 | 0 |
| 8 | 23 | 1 |

Consequently the minimum order for this failure among trees is 8, and the pair above is unique at that order up to isomorphism and exchange. This is a finite exhaustive computational result, not a Lean formalization. The following standard-library-only Python verifier enumerates parent arrays p[v] < v; every tree admits a labeling of this type by rooting it and assigning parents earlier labels than children. Sorting rooted canonical encodings, minimized over every root, removes isomorphic copies. Counts use the definition and exact integer arithmetic.

Save the following as verify.py and run python3 verify.py.

```python
from itertools import product, combinations

def adjacency(parents):
    n = len(parents) + 1
    adj = [set() for _ in range(n)]
    for v, u in enumerate(parents, 1):
        adj[v].add(u)
        adj[u].add(v)
    return adj

def canonical(adj):
    def rooted(v, p):
        return "(" + "".join(sorted(rooted(w, v) for w in adj[v] if w != p)) + ")"
    return min(rooted(v, -1) for v in range(len(adj)))

def polynomial(adj):
    n = len(adj)
    V = set(range(n))
    out = [0] * (n + 1)
    for k in range(1, n + 1):
        for subset in combinations(range(n), k):
            S = set(subset)
            C = {subset[0]}
            while True:
                D = C | (set().union(*(adj[v] for v in C)) & S)
                if D == C:
                    break
                C = D
            if C != S:
                continue
            B = set(S)
            while True:
                D = B | set().union(*(adj[v] - B for v in B if len(adj[v] - B) == 1))
                if D == B:
                    break
                B = D
            out[k] += B == V
    return tuple(out)

def sign_changes(a, b):
    d = [x - y for x, y in zip(a, b) if x != y]
    return sum(x * y < 0 for x, y in zip(d, d[1:]))

def enumerate_trees(n):
    seen = {}
    for p in product(*(range(v) for v in range(1, n))):
        adj = adjacency(p)
        key = canonical(adj)
        if key not in seen:
            seen[key] = (p, sum(len(a) == 1 for a in adj), polynomial(adj))
    return list(seen.values())

if __name__ == "__main__":
    g = (0, 0, 0, 0, 0, 1, 6)
    h = (0, 0, 0, 1, 2, 4, 4)
    A, B = polynomial(adjacency(g)), polynomial(adjacency(h))
    assert A == (0, 0, 0, 0, 0, 5, 5, 5, 1)
    assert B == (0, 0, 0, 0, 0, 4, 6, 4, 1)
    print("G:", A, "H:", B, "sign changes:", sign_changes(A, B))
    expected = [1, 1, 1, 2, 3, 6, 11, 23]
    for n in range(1, 9):
        trees = enumerate_trees(n)
        failures = [(a, b) for a, b in combinations(trees, 2)
                    if sign_changes(a[2], b[2]) >= 2]
        print(n, len(trees), len(failures), sum(a[1] != b[1] for a, b in failures))
        assert len(trees) == expected[n-1]
        assert len(failures) == (1 if n == 8 else 0)
```

## Prior work and limitations

The earlier fixed-direction question in v1, Problem 5.3, was already refuted by the path/star pair. See [trureturing's prior result](https://the-omega-institute.github.io/trureturing-mdbook/Problems/mukherjee-ray-2026-ordered-connected-forcing-crossing.html) and [its registration #31033](https://github.com/the-omega-institute/trureturing/issues/31033). That report explicitly leaves the exchange-permitted variant outside the prior result; the path/star example does admit a crossing after exchanging the pair. Thus this note gives a strictly stronger refutation: it disproves even the weaker, orientation-independent property, rather than only the already-settled fixed-direction statement.

Priority correction, 30 December 2026: Zixuan He, [Coefficient shapes and simultaneous rankings of connected forcing polynomials, WRS-P011932-v2](https://worldresearchstate.com/research/papers/WRS-P011932/v/2/), dated 22 December 2026, already establishes arbitrarily many coefficient crossings even with leaf-count gap one. The general counterexample claim is therefore prior work. The exact eight-vertex minimality and uniqueness verified here are a separate narrower statement, for which worldwide priority is not established. Problem 6.7(3) is a broad research question; this result addresses its universal single-crossing interpretation, not the full classification requested there.

The direct proof and exhaustive Python checks are supplied for independent verification. This note has not been peer reviewed.
