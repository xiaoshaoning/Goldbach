#!/usr/bin/env python3
"""Split AC2 F_{q,a} into principal/real/complex character contributions.

For q=5,7,11, T=30, logx=10/100, computes max_a of:
  total F; principal-principal constant K_{0,0};
  remainder F - K00; contribution involving the real character
  (index n/2); and all other (complex complex) terms.
Finite diagnostic for principal/real/conductor splitting.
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
        real_idx = n // 2 if n % 2 == 0 else None
        print(f"\n=== q={q}, n={n}, real_idx={real_idx}, sqrt(phi)={math.sqrt(n):.3f} ===")
        for logx in [10.0, 100.0]:
            K = np.zeros((n, n), dtype=complex)
            for i in range(n):
                zi = np.array([g for g in zeros[i] if abs(g) <= T])
                for j in range(n):
                    zj = np.array([g for g in zeros[j] if abs(g) <= T])
                    diff = zi[:, None] - zj[None, :]
                    w = 4.0 / (4.0 + diff * diff)
                    K[i, j] = np.sum(w * np.exp(1j * logx * diff))
            units = list(range(1, q))
            Ftot = []; Fpp = []; Frem = []; Freal_parts = []
            for a in units:
                val = 0j; val_pp = 0j; val_real = 0j
                for i in range(n):
                    for j in range(n):
                        term = chars[i][a].conjugate() * chars[j][a] * K[i, j]
                        if i == 0 and j == 0:
                            val_pp += term
                        elif (i == real_idx or j == real_idx):
                            val_real += term
                        val += term
                Ftot.append(val.real)
                Fpp.append(val_pp.real)
                Freal_parts.append(val_real)
                Frem.append(val.real - val_pp.real)
            def maxabs(v): return max(abs(x) for x in v)
            print(f"logx={logx:5.1f}: maxF={maxabs(Ftot):9.3f} "
                  f"|K00|={abs(Fpp[0]):9.3f} "
                  f"max|F-K00|={maxabs(Frem):9.3f} "
                  f"max|real_part|={maxabs(Freal_parts):9.3f}")


if __name__ == "__main__":
    main()
