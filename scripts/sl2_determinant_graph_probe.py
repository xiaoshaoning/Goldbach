#!/usr/bin/env python3
"""Finite graph probe of determinant-h matrices under SL2 elementary moves.

Vertices: positive 2x2 integer matrices [[k,d],[ell,m]] with
  det = k*m - d*ell = h, all entries <= B.
Edges: elementary row/column additions/subtractions preserving positivity
and the box (det is automatically preserved).
Reports vertices, edges, components, cycle rank, boundary fraction, and
parity distribution (-1)^{omega(d)+omega(m)}.
Finite diagnostic only.
"""
from collections import deque, defaultdict


def factor_count(n):
    m = n
    p = 2
    distinct = 0
    while p * p <= m:
        if m % p == 0:
            distinct += 1
            while m % p == 0:
                m //= p
        p += 1
    if m > 1:
        distinct += 1
    return distinct


def main():
    h = 2
    B = 12
    verts = []
    for k in range(1, B + 1):
        for d in range(1, B + 1):
            for ell in range(1, B + 1):
                for m in range(1, B + 1):
                    if k * m - d * ell == h:
                        verts.append((k, d, ell, m))
    vset = set(verts)
    adj = defaultdict(list)
    # moves: row1 += row2, row1 -= row2; row2 += row1; col1 += col2; col2 += col1
    for v in verts:
        k, d, ell, m = v
        moves = [
            (k + ell, d + m, ell, m),
            (k - ell, d - m, ell, m),
            (k, d, ell + k, m + d),
            (k, d, ell - k, m - d),
            (k + d, d, ell + m, m),
            (k - d, d, ell - m, m),
            (k, d + k, ell, m + ell),
            (k, d - k, ell, m - ell),
        ]
        for w in moves:
            if all(1 <= x <= B for x in w) and w in vset:
                adj[v].append(w)

    # components and edges
    seen = set()
    comps = []
    for v in verts:
        if v in seen:
            continue
        q = deque([v])
        seen.add(v)
        comp = []
        while q:
            x = q.popleft()
            comp.append(x)
            for y in adj[x]:
                if y not in seen:
                    seen.add(y)
                    q.append(y)
        comps.append(comp)
    edges = sum(len(adj[v]) for v in verts) // 2
    C = len(comps)
    cycle_rank = edges - len(verts) + C

    # boundary: any entry on box edge 1 or B
    boundary = sum(1 for (k, d, ell, m) in verts
                   if min(k, d, ell, m) == 1 or max(k, d, ell, m) == B)
    parity_even = sum(1 for (_, d, _, m) in verts
                      if (factor_count(d) + factor_count(m)) % 2 == 0)
    parity_odd = len(verts) - parity_even
    print(f"h={h}, box 1..{B}: vertices={len(verts)}, edges={edges}, "
          f"components={C}, cycle_rank={cycle_rank}")
    print(f"boundary vertices={boundary}/{len(verts)} = {boundary/len(verts):.3f}")
    print(f"parity sign on (d,m): even={parity_even}, odd={parity_odd}")
    if comps:
        sizes = sorted((len(c) for c in comps), reverse=True)
        print(f"component sizes (top 10): {sizes[:10]}")
    # boundary edge count
    bedges = 0
    for v in verts:
        for w in adj[v]:
            if v < w and (min(v) == 1 or max(v) == B or min(w) == 1 or max(w) == B):
                bedges += 1
    print(f"boundary-touching edges={bedges}/{edges}")


if __name__ == "__main__":
    main()
