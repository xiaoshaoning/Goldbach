#!/usr/bin/env python3
"""Abstract D=4,d=6 reflection-monodromy model.

At d=6,D=4, p_4: U_4 -> A^1 has fiber U_3 of cohom rank 4 and
s=C(5,4)=5 codimension-4 exceptional values.  Assuming each local
monodromy is a rank-one reflection with fixed hyperplane codim 1, a
natural abstract model is the 4-dimensional standard representation of
S_5, with the five exceptional loops acting by the five transpositions
(0 1),(1 2),(2 3),(3 4),(4 0).

We compute their matrices on the quotient Q^5 / span(all-ones) and
verify common invariants dimension 0 (span of reflections full rank).
This models the local reflection package; the actual geometric
matrices are still to be derived from cluster equations.
"""
import sympy as sp


def transposition_on_standard(perm):
    # perm is transposition (a b)
    a, b = perm
    # swap rows/cols a,b (permutation matrix acting on Q^5)
    P = sp.eye(5)
    P[a, a] = 0; P[a, b] = 1; P[b, a] = 1; P[b, b] = 0
    # quotient by all-ones; represent class with last coordinate zero
    R = sp.zeros(4, 4)
    for j in range(4):
        v = sp.zeros(5, 1)
        v[j] = 1
        w = P * v
        wlast = w[4]
        wq = w - wlast * sp.ones(5, 1)
        for r in range(4):
            R[r, j] = wq[r]
    return R


def main():
    trans = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]
    mats = [transposition_on_standard(p) for p in trans]
    print("rank-4 reflection matrices on standard rep of S5:")
    for i, M in enumerate(mats):
        print(f"  T{i} = {M.tolist()}")
        assert M.det() == -1
        assert (M - sp.eye(4)).rank() == 1
    A = sp.Matrix.vstack(*[(M - sp.eye(4)) for M in mats])
    rank = A.rank()
    inv = 4 - rank
    print(f"stacked rank = {rank}, common invariants = {inv}")
    assert rank == 4 and inv == 0
    print("D4 D=6 ABSTRACT REFLECTION MODEL PASSED (5 reflections, rank 4, invariants 0)")


if __name__ == "__main__":
    main()
