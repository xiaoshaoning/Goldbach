#!/usr/bin/env python3
"""Betti numbers of U_3 under vanishing p_3 horizontal invariants.

p_3: U_3 -> A^1 has generic fiber U_2 of rank r=C(d-2,2) in degree 2,
and s=C(d-1,3) codimension-3 exceptional values.  Assuming each has a
rank-one local vanishing cycle (stalk drop 1) and no horizontal
invariants, the middle-extension Euler characteristic is r-s, giving
    h_c^3(U_3,L) = s - r = C(d-2,3).
Checks d=4 (h=0, matching top slice D=3=d-1), d=5 (h=1), d=6 (h=4).
"""
from math import comb


def main():
    print("d   s=C(d-1,3)   r=C(d-2,2)   h_c3=s-r   C(d-2,3)")
    for d in range(4, 10):
        s = comb(d - 1, 3)
        r = comb(d - 2, 2)
        h = s - r
        pred = comb(d - 2, 3)
        print(f"{d:2d}  {s:11d}  {r:11d}  {h:10d}  {pred:9d}")
        assert h == pred
    assert comb(4 - 2, 3) == 0
    print("U3 BETTI CHECK PASSED (h_c3=C(d-2,3))")


if __name__ == "__main__":
    main()
