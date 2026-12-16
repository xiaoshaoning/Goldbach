#!/usr/bin/env python3
"""Finite probe of arithmetic pairing of squarefree fibers on homology.

For a box M_D and fixed Q, squarefree fibers h have one-dimensional reduced
homology class [h] with Euler sign mu(Q-h)=(-1)^omega.  Pairing a +1 fiber
with a -1 fiber by a degree--1 differential cancels both classes and keeps
the Euler trace (which is always |#plus-#minus|=|S(Q)| after maximal
pairing).  We compare:
1. the trivial arbitrary complete-bipartite maximum matching, which leaves
   exactly |S(Q)| classes;
2. a natural arithmetic graph matching: connect h,h' if (Q-h,Q-h') have
   nontrivial gcd (common divisor);
and report how many extra unmatched classes the natural graph leaves.
Finite diagnostic only; no proof of a uniform arithmetic pairing.
"""
from collections import defaultdict

from smallff import SmallField
from ff_local_complex_probe import factor_monic
import ff_gram as fg


def max_bipartite_matching(left, right, adj):
    """Simple Kuhn matching. adj maps left vertex -> set(right)."""
    matchR = {}
    def dfs(u, seen):
        for v in adj.get(u, ()):
            if v in seen:
                continue
            seen.add(v)
            if v not in matchR or dfs(matchR[v], seen):
                matchR[v] = u
                return True
        return False
    m = 0
    for u in left:
        if dfs(u, set()):
            m += 1
    return m


def main():
    p = 3
    sf = SmallField(p, 5)
    irr = fg.monic_irreducibles(p, 5)
    print("Arithmetic fiber-pairing probe on F_3[t]")
    for d in range(2, 6):
        Q = [0] * d + [1]
        for D in range(1, min(d, 4)):
            pos = []
            neg = []
            info = {}
            for h in sf.polys[D]:
                f = sf.sub(Q, h)
                df = len(f) - 1
                if df < 0 or df > sf.maxdeg:
                    continue
                facs = factor_monic(f, irr, p)
                sq = all(e == 1 for _, e in facs)
                mu = sf.mu[df][sf.encode(f)]
                if sq and mu != 0:
                    t = tuple(h)
                    info[t] = (f, mu)
                    if mu > 0:
                        pos.append(t)
                    else:
                        neg.append(t)
            S = sum(v[1] for v in info.values())
            # arbitrary complete matching leaves |#pos-#neg|=|S|
            arbitrary_pairs = min(len(pos), len(neg))
            # gcd graph
            adj = defaultdict(set)
            for a in pos:
                fa = info[a][0]
                for b in neg:
                    fb = info[b][0]
                    g = sf.gcd(fa, fb)
                    if len(g) - 1 > 0:  # nontrivial gcd
                        adj[a].add(b)
            m = max_bipartite_matching(pos, neg, adj)
            unmatched = len(pos) + len(neg) - 2 * m
            min_unmatched = abs(len(pos) - len(neg))
            # monomial-translation graph: h' - h has at most one nonzero coeff
            adj_mono = defaultdict(set)
            for a in pos:
                ha = a
                for b in neg:
                    hb = b
                    L = max(len(ha), len(hb))
                    diff = [((hb[i] if i < len(hb) else 0) -
                             (ha[i] if i < len(ha) else 0)) % p
                            for i in range(L)]
                    if sum(1 for x in diff if x) <= 1:
                        adj_mono[a].add(b)
            mm = max_bipartite_matching(pos, neg, adj_mono)
            un_mono = len(pos) + len(neg) - 2 * mm
            # best fixed monomial translation c*t^i (involution pairing)
            best_shift_extra = 999
            for i in range(D):
                for c in (1, 2):
                    matched = set()
                    pairs = 0
                    for a in pos:
                        if a in matched:
                            continue
                        hp = list(a)
                        hp[i] = (hp[i] + c) % p
                        hp = tuple(hp)
                        if hp in info and info[hp][1] == -1 and hp not in matched:
                            matched.add(a)
                            matched.add(hp)
                            pairs += 1
                    un = len(pos) + len(neg) - 2 * pairs
                    best_shift_extra = min(best_shift_extra, un - min_unmatched)
            print(f" Q=t^{d},D={D}: #sq={len(info)}, #plus={len(pos)}, "
                  f"#minus={len(neg)}, S={S:3d}, arbitrary_pairs={arbitrary_pairs:2d}, "
                  f"gcd_extra={unmatched-min_unmatched:2d}, "
                  f"monomial_extra={un_mono-min_unmatched:2d}, "
                  f"best_fixed_monomial_shift_extra={best_shift_extra:2d}")
    print("(Only arbitrary pairings reach min=|S(Q)|; gcd graph leaves extra classes.)")


if __name__ == "__main__":
    main()
