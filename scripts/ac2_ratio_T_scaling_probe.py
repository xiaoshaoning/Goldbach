#!/usr/bin/env python3
"""Scale of nonprincipal A_s with T for q=5,7,11.

Using zeros up to Tmax=30, computes max_{s!=0}|A_s| at T=10,20,30
(logx=10) and compares with T, T log(qT), T log^2(qT).
"""
import math
import numpy as np
from ac2_complex_char_probe import char_table, find_zeros_strip


def main():
    Tmax = 30.0
    logx = 10.0
    for q in [5, 7, 11]:
        n = q - 1
        chars = [char_table(q, k) for k in range(n)]
        zeros = [find_zeros_strip(chi, Tmax) for chi in chars]
        print(f"\n=== q={q}, n={n} ===")
        for T in [10.0, 20.0, 30.0]:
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
            mx_non = max(abs(A[s]) for s in range(1, n))
            L = math.log(q * T)
            print(f"T={T:4.1f}: max_non={mx_non:9.3f} max/T={mx_non/T:7.3f} "
                  f"max/(T log(qT))={mx_non/(T*L):7.3f} "
                  f"max/(T log^2)={mx_non/(T*L*L):7.3f}")


if __name__ == "__main__":
    main()
