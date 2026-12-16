#!/usr/bin/env python3
"""Ratio-character Fourier decomposition of AC2 F_{q,a}.

For prime q, characters indexed by k mod n=q-1:
  F_{q,a}=sum_{i,j} bar{chi_i}(a) chi_j(a) K_{ij}
         =sum_{s mod n} chi_s(a) A_s,
  A_s=sum_i K_{i,i+s}.
Computes A_s, Parseval norm ||A||2, Cauchy bound sqrt(phi)*||A||2,
actual max_a F, average, and nonprincipal contribution for q=5,7,11.
Finite diagnostic only.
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
        print(f"\n=== q={q}, phi={n}, sqrt(phi)={math.sqrt(n):.3f} ===")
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
            # F_a via inverse-ish sum using character values
            units = list(range(1, q))
            Fvals = []
            for a in units:
                val = 0j
                for s in range(n):
                    val += chars[s][a] * A[s]
                Fvals.append(val.real)
            mx = max(Fvals)
            avg = sum(Fvals) / len(Fvals)
            norm2 = math.sqrt(sum(abs(x) ** 2 for x in A))
            cauchy = math.sqrt(n) * norm2
            # nonprincipal part (s != 0): variation around average
            A0 = A[0]
            nonF = [f - A0.real for f in Fvals]
            mxdev = max(abs(x) for x in nonF)
            nonnorm = math.sqrt(sum(abs(A[s]) ** 2 for s in range(1, n)))
            print(f"logx={logx:5.1f}: max={mx:10.3f} avg={avg:10.3f} "
                  f"max/avg={mx/avg if avg else 0:7.3f} | "
                  f"||A||2={norm2:10.3f} sqrtphi*||A||2={cauchy:10.3f} "
                  f"| A0={A0.real:10.3f} maxdev={mxdev:9.3f} "
                  f"nonnorm={nonnorm:9.3f} "
                  f"bound_dev={math.sqrt(n)*nonnorm:10.3f}")


if __name__ == "__main__":
    main()
