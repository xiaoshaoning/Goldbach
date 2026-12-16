#!/usr/bin/env python3
"""Test alternating-sign cancellation across codimension strata.

If codimension-j strata contribute with the cohomological sign (-1)^(D-j)
to the D-slice trace (so lower-codimension contributions alternate), the
naive total C(d-1,j) is replaced by the alternating partial sum
    A(D) = sum_{j=0}^D (-1)^(D-j) C(d-1,j) = C(d-2,D).
The script verifies this identity and prints the remaining exponential
size at the middle D ~ d/2.  Pure finite/combinatorial diagnostic.
"""
from math import comb


def main():
    print("d   D   C(d-1,D)   alternating=C(d-2,D)")
    for d in [6, 8, 10, 12]:
        for D in [1, d // 2, d - 1]:
            c1 = comb(d - 1, D)
            alt = sum((-1)**(D - j) * comb(d - 1, j) for j in range(D + 1))
            assert alt == comb(d - 2, D)
            print(f"{d:2d}  {D:2d}  {c1:9d}   {alt:20d}")
    print("ALTERNATING STRATUM SIGN IDENTITY VERIFIED; middle term remains exponential")


if __name__ == "__main__":
    main()
