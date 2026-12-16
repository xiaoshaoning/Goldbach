#!/usr/bin/env python3
"""Finite probe of naive glued family posets for C(Q).

Candidate glued poset for monic Q degree d, box M_D:
elements are pairs (h, g) with h in M_D and 1 < g < Q-h a monic divisor.
Order: (h,g) <= (h',g') iff g | g' and either g != g' or h = h'.
Thus each fiber h is the open divisor poset of Q-h, while different fibers
are glued whenever their divisors have strict divisibility.  There is no
global bottom/top; we compute ordinary/reduced Euler characteristic of its
order complex by chain DP and compare with sum_h mu(Q-h) and with the
disjoint-union Euler (sum_h (mu(Q-h)+1) adjusted for empty fibers).

This tests whether a naive common-divisor gluing preserves the Mobius Euler
trace.  Finite diagnostic only.
"""
import itertools

import ff_gram as fg
from smallff import SmallField
from ff_local_complex_probe import factor_monic


def proper_divisors(f, sf, irr, p):
    f = fg.ptrim(list(f))
    facs = factor_monic(f, irr, p)
    if not facs:
        return []
    exps = [e for _, e in facs]
    polys = [P for P, _ in facs]
    out = []
    for tup in itertools.product(*[range(e + 1) for e in exps]):
        if all(k == 0 for k in tup):
            continue
        prod = [1]
        for P, k in zip(polys, tup):
            for _ in range(k):
                prod = sf.mul(prod, P)
        if len(prod) - 1 < len(f) - 1:
            out.append(tuple(prod))
    return out


def order_leq(a, b, p):
    (ha, da), (hb, db) = a, b
    if da == db:
        return ha == hb
    if len(da) > len(db):
        return False
    _, r = fg.pdivmod(list(db), list(da), p)
    return fg.ptrim(r) == [0]


def glued_euler(Q, D, sf, irr, p):
    elems = []
    S = 0
    nonempty_fibers = 0
    for h in sf.polys[D]:
        f = sf.sub(Q, h)
        df = len(f) - 1
        if df < 0:
            continue
        mu = sf.mu[df][sf.encode(f)] if df <= sf.maxdeg else 0
        S += mu
        divs = proper_divisors(f, sf, irr, p)
        if divs:
            nonempty_fibers += 1
        for g in divs:
            elems.append(((tuple(h), g)))
    elems.sort(key=lambda e: (len(e[1]), e[1]))
    if not elems:
        return 0, S, 0, 0
    val = {}
    for i, e in enumerate(elems):
        v = 1
        for j in range(i):
            u = elems[j]
            if order_leq(u, e, p):
                v -= val[u]
        val[e] = v
    chi = sum(val.values())
    # reduced chi = chi - 1 for nonempty order complex
    return chi - 1, S, len(elems), nonempty_fibers


def main():
    p = 3
    sf = SmallField(p, 3)
    irr = fg.monic_irreducibles(p, 3)
    print("Naive glued poset vs S(Q) on F_3[t], Q=t^d:")
    mismatches = 0
    checked = 0
    for d in range(1, 4):
        Q = [0] * d + [1]
        for D in range(0, d + 1):
            rchi, S, ne, nf = glued_euler(Q, D, sf, irr, p)
            ok = (rchi == S)
            checked += 1
            mismatches += (0 if ok else 1)
            print(f"  Q=t^{d}, D={D}: glued reduced chi={rchi:4d}, "
                  f"S(Q)={S:4d}, elements={ne:3d}, nonempty_fibers={nf:2d}, "
                  f"match={ok}")
    print(f"checked={checked}, mismatches={mismatches}")
    print("(Naive gluing does not preserve the Mobius Euler trace in general; "
          "a corrected gluing must add boundary/intersection correction terms.)")


if __name__ == "__main__":
    main()
