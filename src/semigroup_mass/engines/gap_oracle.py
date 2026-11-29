"""Independent gap oracle.

The gap set of a numerical semigroup from its Apery set with respect to the smallest generator,
computed by Dijkstra's algorithm on residues, and the mass from the gap set. This module shares
no code with the rest of the package; it cross-checks the mass computed by definition.
"""
import heapq


def apery_numerical(gens):
    gens = sorted(set(gens))
    m = gens[0]
    w = [None] * m
    w[0] = 0
    pq = [(0, 0)]
    while pq:
        c, r = heapq.heappop(pq)
        if c != w[r]:
            continue
        for g in gens[1:]:
            r2 = (r + g) % m
            c2 = c + g
            if w[r2] is None or c2 < w[r2]:
                w[r2] = c2
                heapq.heappush(pq, (c2, r2))
    if any(x is None for x in w):
        raise ValueError("gcd of generators is not 1")
    return w, m


def gaps(gens):
    if 1 in gens:
        return []
    w, m = apery_numerical(gens)
    out = []
    for x in w:
        n = x - m
        while n > 0:
            out.append(n)
            n -= m
    return sorted(out)


def mass_from_gaps(gap_list):
    """Sum over the gaps of the distance down to the nearest semigroup element."""
    gs = set(gap_list)
    total = 0
    for g in gap_list:
        k = 1
        while (g - k) in gs:
            k += 1
        total += k
    return total
