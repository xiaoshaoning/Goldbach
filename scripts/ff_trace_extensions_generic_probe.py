#!/usr/bin/env python3
"""Longer p=3 extension sequences for d=5,D=2: sparse and generic Q.

Uses the fast GF module (with irreducible polynomials for F_{3^n},
n<=5) to obtain S_2 over F_{3^n} for Q=t^5 and Q=t^5+t^4.
Sequences obtained:
  Q=t^5:      3, -9, 27, -81, 243  (= 3*(-3)^(n-1));
  Q=t^5+t^4:  5, 5, -19, -115, 725.
The generic sequence does not satisfy an order-2 linear recurrence;
its true minimal recurrence order (hence total Betti/cohom degrees)
requires more terms (n=6) via C/Sage.
"""
import sys
import time
sys.path.insert(0, 'scripts')
import ff_trace_extensions_probe as m


def main():
    print("Q=t^5 (sparse):")
    sparse = []
    for n in range(1, 6):
        t0 = time.time()
        val = m.S2_extension(3, n)
        sparse.append(val)
        print(f"  n={n} q={3**n:3d} S2={val:6d} time={time.time()-t0:.2f}s")
    print("Q=t^5+t^4 (generic):")
    generic = []
    Qg = [0, 0, 0, 0, 1, 1]
    for n in range(1, 6):
        t0 = time.time()
        val = m.S2_extension_Q(3, n, Qg)
        generic.append(val)
        print(f"  n={n} q={3**n:3d} S2={val:6d} time={time.time()-t0:.2f}s")
    print("sparse:", sparse)
    print("generic:", generic)
    print("GENERIC EXTENSION TRACE PROBE COMPLETED")


if __name__ == "__main__":
    main()
