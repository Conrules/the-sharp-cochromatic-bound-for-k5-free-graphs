"""Small cases for the K5-free coloring bound. Python 3.10+, no data files.

The input graphs in the proof are complements F. A graph is represented by
the tuple of bit masks of its open neighborhoods. With u vertices the mask
(1<<u)-1 represents all vertices. Every reduction is one-sided: an example
meeting all the required conditions must survive every test.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement


def vertices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask -= bit


def allv(G):
    return (1 << len(G)) - 1


def has(G, s, k, clique):
    """A k-clique, or k independent vertices when clique=False, inside s."""
    if k == 0:
        return True
    while s.bit_count() >= k:
        v = (s & -s).bit_length() - 1
        s ^= 1 << v
        if has(G, s & (G[v] if clique else ~G[v]), k-1, clique):
            return True
    return False


def signature(G):
    """Only a bucket key. A collision is never used as an isomorphism."""
    d = [row.bit_count() for row in G]
    return tuple((d[v], tuple(sorted(d[w] for w in vertices(row))))
                 for v, row in enumerate(G))


def same(G, H, sg, sh):
    """Discard only via an explicit adjacency-preserving bijection."""
    options = [[w for w in range(len(H)) if sg[v] == sh[w]]
               for v in range(len(G))]
    order = sorted(range(len(G)), key=lambda v: len(options[v]))
    image = {}

    def extend(i, used):
        if i == len(G):
            return True
        v = order[i]
        for w in options[v]:
            if (used >> w) & 1:
                continue
            if all(((G[v] >> x) & 1) == ((H[w] >> y) & 1)
                   for x, y in image.items()):
                image[v] = w
                if extend(i+1, used | (1 << w)):
                    return True
                del image[v]
        return False

    return extend(0, 0)


def add(G, s):
    n = len(G)
    return tuple(row | (((s >> v) & 1) << n)
                 for v, row in enumerate(G)) + (s,)


def generate():
    """All triangle-free graphs with independence number at most four."""
    levels = [[()]]
    for n in range(14):
        buckets = defaultdict(list)
        for G in levels[-1]:
            # In any extension choose a minimum-degree vertex to be last.
            upper = min([4] + [1 + row.bit_count() for row in G])
            for d in range(upper+1):
                for X in combinations(range(n), d):
                    s = sum(1 << u for u in X)
                    if any(G[u] & s for u in X):
                        continue
                    if has(G, allv(G) ^ s, 4, False):
                        continue
                    H = add(G, s)
                    if any(row.bit_count() < d for row in H):
                        continue
                    sh = signature(H)
                    group = buckets[tuple(sorted(sh))]
                    if not any(same(H, K, sh, sk) for K, sk in group):
                        group.append((H, sh))
        levels.append([H for b in buckets.values() for H, _ in b])
    if levels[14]:
        raise ValueError("expected R(3,5) <= 14")
    return levels


def few_cliques(G, k):
    """Decide if a K4-free graph has a partition into at most k cliques."""
    @lru_cache(None)
    def rec(s, j):
        if s == 0:
            return True
        if s.bit_count() > 3*j:
            return False
        v = min(vertices(s), key=lambda z: (G[z] & s).bit_count())
        left = s ^ (1 << v)
        neigh = G[v] & left
        for w in vertices(neigh):
            rest = left ^ (1 << w)
            neigh ^= 1 << w
            for z in vertices(neigh & G[w]):
                if rec(rest ^ (1 << z), j-1):
                    return True
            if rec(rest, j-1):
                return True
        return rec(left, j-1)
    return rec(allv(G), k)


def two_triangles(G):
    for v, row in enumerate(G):
        nbr = row & ~((1 << (v+1))-1)
        for w in vertices(nbr):
            nbr ^= 1 << w
            for x in vertices(nbr & G[w]):
                rest = allv(G) ^ (1 << v) ^ (1 << w) ^ (1 << x)
                if has(G, rest, 3, True):
                    return True
    return False


def join_triangle(G, masks):
    n = len(G)
    for i, s in enumerate(masks):
        G = add(G, s | (((1 << i) - 1) << n))
    return G


def triples(G, h):
    """All surviving sorted triples of neighborhoods of one packed triangle."""
    rays = [s for s in range(1 << len(G))
            if not has(G, allv(G) ^ s, 4, False)]
    indep = [s for s in rays if not has(G, s, 2, True)]
    others = [s for s in rays if s not in indep]
    # At least one independent neighborhood. Each non-independent one
    # forces the OTHER two masks to be disjoint.
    def candidates():
        yield from combinations_with_replacement(indep, 3)
        for a, b in combinations_with_replacement(indep, 2):
            if not (a & b):
                for c in others:
                    yield a, b, c
        for a in indep:
            viable = [s for s in others if not (s & a)]
            for b, c in combinations_with_replacement(viable, 2):
                yield a, b, c

    found = []
    for T in candidates():
        F = join_triangle(G, T)
        if has(F, allv(F), 4, True) or two_triangles(F):
            continue
        if not few_cliques(F, h):
            found.append(tuple(sorted(T)))
    return found


def join_forced(G, X, Y):
    """Add X and Y, retaining only forced edges between the two triangles."""
    F = join_triangle(G, X)
    Z = []
    for y in Y:
        forced = sum(1 << (len(G)+i) for i, x in enumerate(X)
                     if has(G, allv(G) & ~(x | y), 3, False))
        Z.append(y | forced)
    return join_triangle(F, Z)

def run():
    levels = generate()
    print("Triangle-free alpha <= 4, orders 0 through 14")
    print([len(L) for L in levels])
    print(" n  b  r  u  h    U   (U,T)  (U,T,T') ")
    for n, b in ((8, 5), (12, 6), (16, 7), (17, 7)):
        for r in range(n//3 + 1):
            u, h = n - 3*r, b + 1 - r
            if u > 13 or u < h:
                continue
            bases = [G for G in levels[u] if not few_cliques(G, h-1)]
            if r == 0 and bases:
                raise ValueError("unhandled triangle-free case")
            nt = np = 0
            for G in bases:
                good = triples(G, h)
                nt += len(good)
                if r == 1 and good:
                    raise ValueError("unhandled single triangle")
                for X, Y in combinations_with_replacement(good, 2):
                    F = join_forced(G, X, Y)
                    if has(F, allv(F), 4, True):
                        continue
                    np += 1
                    # Only self-pairs survive. Three equal copies give a K4:
                    # take a common base neighbor and one same-position
                    # vertex in each of three triangles.
                    if r < 3 or X != Y or not any(
                        x and has(G, allv(G) ^ x, 3, False) for x in X
                    ):
                        raise ValueError(("unhandled pair", G, X, Y))
                    print("  surviving self-pair U =", G, "T =", X)
            print(f"{n:2} {b:2} {r:2} {u:2} {h:2} {len(bases):4} {nt:6} {np:8}")
    print("All small cases verified.")


if __name__ == "__main__":
    run()

