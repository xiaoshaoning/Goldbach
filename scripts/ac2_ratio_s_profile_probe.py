#!/usr/bin/env python3
"""Profile of ratio-character coefficients A_s by order/parity.

For q=5,7,11, T=30, logx=10,100, computes A_s for all s mod q-1 and
reports |A_s| grouped by multiplicative order of chi_s (and real s=n/2).
Finite diagnostic for bounding family coefficients A_s.
"""
import math
import numpy as np
from ac2_complex_char_probe import char_table, find_zeros_strip


def main():
    T = 30.0
    for q in [5, 7, 11]:
        n = q - 1
        chars = [char_table(q, k) for k in range(n)]
        zeros = [find_zeros_strip(chi, T) for chi in chars]
        print(f"\n=== q={q}, n={n} ===")
        for logx in [10.0, 100.0]:
            K = np.zeros((n, n), dtype=complex)
            for i in range(n):
                zi = np.array([g for g in zeros[i] if abs(g) <= T])
                for j in range(n):
                    zj = np.array([g for g in zeros[j] if abs(g) <= T])
                    diff = zi[:, None] - zj[None, :]
                    w = 4.0 / (4.0 + diff * diff)
                    K[i, j] = np.sum(w * np.exp(1j * logx * diff))
            A = np.zeros(n, dtype=complex)
            for s in range(n):
                for i in range(n):
                    A[s] += K[i, (i + s) % n]
            prof = []
            for s in range(n):
                order = n // math.gcd(s, n)
                prof.append((s, order, abs(A[s])))
            print(f"logx={logx:5.1f}:")
            for s, order, mag in prof:
                print(f"  s={s:2d} order={order:2d} |A_s|={mag:10.3f}")


if __name__ == "__main__":
    main()
