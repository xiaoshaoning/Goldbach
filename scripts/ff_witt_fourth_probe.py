#!/usr/bin/env python3
"""Finite fourth-moment probe for the t-adic/Witt scalar-line function B_L.

Computes RMS, max, kurtosis m4/rms^4 (Gaussian=3) and max/rms for small
p,L,d.  Tests whether B_L behaves like a flat random vector in the
large-sieve sense or has heavy peaks.  Finite diagnostic only.
"""
import numpy as np

from ff_witt_utils import compute_B


def main():
    for p, maxdeg, Ls in [(3, 7, (2, 3, 4)), (5, 4, (2, 3))]:
        print(f"\n=== p={p}, maxdeg={maxdeg} ===")
        print(" L  d   max/scale   rms/scale   max/rms   kurtosis")
        for L in Ls:
            if L > maxdeg:
                continue
            arrays = compute_B(p, maxdeg, L)
            for d in range(L, maxdeg + 1):
                B = arrays[d]
                scale = p ** ((d - L) / 2.0)
                rms = float(np.sqrt(np.mean(B * B)))
                mx = float(np.max(np.abs(B)))
                m4 = float(np.mean(B ** 4))
                kurt = m4 / (rms ** 4) if rms else 0
                tail = [int(np.sum(np.abs(B) > v * scale))
                        for v in (1.0, 1.5, 2.0, 2.5)]
                print(f"{L:2d} {d:2d} {mx/scale:12.3f} {rms/scale:11.3f} "
                      f"{mx/rms if rms else 0:9.3f} {kurt:10.3f} "
                      f"tail(1,1.5,2,2.5)={tail}")


if __name__ == "__main__":
    main()
