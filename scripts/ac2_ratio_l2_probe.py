#!/usr/bin/env python3
"""L2 norm of nonprincipal ratio coefficients A_s and K Frobenius norm.

For q=5,7,11, T=10,20,30, logx=10/100 computes:
  ||A_non||2, ||A_non||2/(sqrt(phi)*T), ||A_non||2/(sqrt(phi)*T*log(qT)),
  ||K||_F^2, diagonal/offdiagonal K energies, and Cauchy bounds.
Finite diagnostic for the weaker L2 AC2 target.
"""
import math
import numpy as np
from ac2_complex_char_probe import char_table, find_zeros_strip


def main():
    Tmax = 30.0
    for q in [5, 7, 11]:
        n = q - 1
        chars = [char_table(q, k) for k in range(n)]
        zeros = [find_zeros_strip(chi, Tmax) for chi in chars]
        print(f"\n=== q={q}, phi={n}, sqrtphi={math.sqrt(n):.3f} ===")
        for T in [10.0, 20.0, 30.0]:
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
                non2 = math.sqrt(sum(abs(A[s]) ** 2 for s in range(1, n)))
                kf2 = float(np.sum(np.abs(K) ** 2))
                diag2 = float(np.sum(np.abs(np.diag(K)) ** 2))
                off2 = kf2 - diag2
                L = math.log(q * T)
                print(f"T={T:4.1f} lx={logx:5.1f}: ||Anon||2={non2:9.3f} "
                      f"/(sqrtphi*T)={non2/(math.sqrt(n)*T):8.3f} "
                      f"/(sqrtphi*T logqT)={non2/(math.sqrt(n)*T*L):8.3f} | "
                      f"||K||F2={kf2:11.3e} diag2={diag2:10.3e} "
                      f"off2={off2:10.3e}")


if __name__ == "__main__":
    main()
