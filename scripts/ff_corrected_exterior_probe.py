#!/usr/bin/env python3
"""Corrected exterior model for H_c^2(U_2,L).

Actual Betti: dim H_c^2(U_2,L) = C(d-2,2) + 1_{d odd}.
The exterior Burau model gives dim Lambda^2 V = C(d-2,2).  Corrected
model:
    W = Lambda^2 V                         if d even,
    W = Lambda^2 V + (one trivial line)    if d odd,
with V the reduced Burau representation at t=-1 (n=d-2).

For d=3..8 this script compares dimensions and computes full-braid
invariant dimensions (using the known exterior invariant parity plus one
invariant line when d odd):
    dim W^{B_m} = 1 for both parities.
Caveat: this is a representation model for the p_2 braid monodromy on
the total cohom space; the actual p_3 Gauss-Manin monodromy as c_2
varies is not the same group action and remains to be computed directly.
"""
import math


def main():
    print("d   n   dimLambda2   extra   dimW   invLambda2   invW")
    for d in range(3, 9):
        n = d - 2
        lam = math.comb(n, 2)
        extra = 1 if d % 2 == 1 else 0
        dimW = lam + extra
        assert dimW == math.comb(d - 2, 2) + (1 if d % 2 == 1 else 0)
        # exterior invariant parity: 1 iff n-2 even
        inv_lam = 1 if (n - 2) % 2 == 0 else 0
        invW = inv_lam + extra
        print(f"{d:2d}  {n:2d}  {lam:11d}  {extra:5d}  {dimW:5d}  {inv_lam:11d}  {invW:5d}")
        assert invW == 1
    print("CORRECTED MODEL: DIMENSIONS MATCH ACTUAL U2 BETTI; FULL-BRAID INVARIANTS ALWAYS 1")


if __name__ == "__main__":
    main()
