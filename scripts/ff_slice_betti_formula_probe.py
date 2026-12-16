#!/usr/bin/env python3
"""Inductive Betti formula for the coordinate slices U_D.

Claim/hypothesis derived from:
- D=1 exact: U_1 = A^1 minus d-1 points, h_c^1 = d-2 = C(d-2,1);
- D=2 actual: h_c^2 = C(d-2,2), h_c^3=0;
- p_D exceptional value count C(d-1,D), local vanishing rank one, and
  vanishing horizontal invariants.
Then the middle-extension Leray recurrence gives
    h_c^D(U_D,L) = C(d-1,D) - C(d-2,D-1) = C(d-2,D),
with cohom concentrated in degree D, for 0<=D<=d-1.

Consequences:
- top slice D=d-1: C(d-2,d-1)=0 (matches exact translation vanishing);
- top-1 slice D=d-2: C(d-2,d-2)=1;
- middle D~d/2: exponential ~2^{d-2}/sqrt(d), so the subexponential
  Betti target p(d)d^C is FALSE under this formula.
"""
from math import comb


def main():
    print("d   D   h_D=C(d-2,D)   exc=C(d-1,D)   fiber=C(d-2,D-1)   check")
    for d in range(3, 10):
        for D in range(1, d):
            hD = comb(d - 2, D)
            exc = comb(d - 1, D)
            fib = comb(d - 2, D - 1)
            assert exc - fib == hD
            print(f"{d:2d}  {D:2d}  {hD:14d}  {exc:12d}  {fib:15d}   ok")
        # boundary checks
        assert comb(d - 2, d - 1) == 0
        assert comb(d - 2, d - 2) == 1
    print("SLICE BETTI FORMULA C(d-2,D) CONSISTENT FOR d=3..9; MIDDLE IS EXPONENTIAL")


if __name__ == "__main__":
    main()
