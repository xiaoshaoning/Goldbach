#!/usr/bin/env python3
"""Moduli-averaged off-diagonal K energy probe.

For q=5,7,11,13, T=30, logx=10/100 computes ||K_off||_F^2 and
normalized ratios, then reports cumulative sum over q<=Q compared with
Q*T^2*log^2(QT).  Finite diagnostic for the averaged AC2 target.
"""
import math
import numpy as np
from ac2_complex_char_probe import char_table, find_zeros_strip


def main():
    T = 30.0
    qs = [5, 7, 11, 13]
    print("q  logx  ||Koff||F2  /(T^2 log^2(qT))")
    vals = {}
    for q in qs:
        n = q - 1
        chars = [char_table(q, k) for k in range(n)]
        zeros = [find_zeros_strip(chi, T) for chi in chars]
        for logx in [10.0, 100.0]:
            K = np.zeros((n, n), dtype=complex)
            for i in range(n):
                zi = np.array([g for g in zeros[i] if abs(g) <= T])
                for j in range(n):
                    zj = np.array([g for g in zeros[j] if abs(g) <= T])
                    diff = zi[:, None] - zj[None, :]
                    w = 4.0 / (4.0 + diff * diff)
                    K[i, j] = np.sum(w * np.exp(1j * logx * diff))
            off2 = float(np.sum(np.abs(K) ** 2) - np.sum(np.abs(np.diag(K)) ** 2))
            denom = T * T * (math.log(q * T) ** 2)
            vals[(q, logx)] = off2
            print(f"{q:2d}  {logx:5.1f}  {off2:11.3e}  {off2/denom:14.4f}")
    for logx in [10.0, 100.0]:
        print(f"\ncumulative Q (logx={logx}):")
        cum = 0.0
        for q in qs:
            cum += vals[(q, logx)]
            target = len(qs[:qs.index(q)+1]) * T * T * math.log(q * T) ** 2
            print(f"q<={q:2d}: sum_off={cum:11.3e}  sum/(#q*T^2log^2)={cum/target:9.4f}")
    print("AC2 OFFDIAG Q-AVERAGE PROBE COMPLETED")


if __name__ == "__main__":
    main()
