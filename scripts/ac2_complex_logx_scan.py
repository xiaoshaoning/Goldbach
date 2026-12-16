#!/usr/bin/env python3
"""Finite scan over log x for max_a F_{q,a}(x,T) / average.

Uses all characters mod q=11 and zeros |Im|<=30 from
ac2_complex_char_probe helpers, then evaluates F_{q,a}(x,30) for a list of
log x values. Reports the worst max_a/avg ratio and a=1 value.
Finite diagnostic only; no proof.
"""
import numpy as np

from ac2_complex_char_probe import char_table, find_zeros_strip


def main():
    q = 11
    T = 30.0
    chars = [char_table(q, k) for k in range(q - 1)]
    zeros = [find_zeros_strip(chi, T) for chi in chars]
    # precompute signed positive/negative arrays and difference kernels
    # F_{q,a} = sum_{i,j} conj(chi_i(a)) chi_j(a) K_{ij}(logx)
    # zeros lists already include both signs in [-T,T].
    pairs = []
    for i in range(len(chars)):
        zi = np.array([g for g in zeros[i] if abs(g) <= T])
        for j in range(len(chars)):
            zj = np.array([g for g in zeros[j] if abs(g) <= T])
            diff = (zi[:, None] - zj[None, :]).ravel()
            w = 4.0 / (4.0 + diff * diff)
            pairs.append((i, j, diff, w))
    units = list(range(1, q))
    # character values matrix C[a_idx, chi_idx]
    C = np.zeros((len(units), len(chars)), dtype=complex)
    for ai, a in enumerate(units):
        for ci in range(len(chars)):
            C[ai, ci] = chars[ci][a]
    logxs = list(np.linspace(0.0, 200.0, 101)) + [300.0, 500.0, 1000.0]
    print(f"q={q}, T={T}, chars={len(chars)}, logx samples={len(logxs)}")
    print("logx     maxF       avgF      max/avg   max/(phi*T)   F(a=1)/avg")
    worst = None
    for lx in logxs:
        K = np.zeros((len(chars), len(chars)), dtype=complex)
        # group pairs
        for i, j, diff, w in pairs:
            # sum w exp(i lx diff)
            val = np.dot(w, np.exp(1j * lx * diff))
            K[i, j] = val
        Fvals = []
        for ai in range(len(units)):
            coeff = C[ai].conjugate()[:, None] * C[ai][None, :]
            val = np.sum(coeff * K)
            Fvals.append(val.real)
        mx = max(Fvals)
        avg = sum(Fvals) / len(Fvals)
        a1 = Fvals[0]  # units[0]=1
        ratio = mx / avg if abs(avg) > 1e-12 else 0
        if worst is None or ratio > worst[0]:
            worst = (ratio, lx, mx, avg, a1)
        if lx <= 20 or abs(lx - 100) < 0.01 or lx in (200, 300, 500, 1000):
            print(f"{lx:7.2f} {mx:10.3f} {avg:10.3f} {ratio:8.3f} "
                  f"{mx/(10*T):12.4f} {a1/avg:12.3f}")
    print(f"WORST max/avg={worst[0]:.3f} at logx={worst[1]:.2f} "
          f"(maxF={worst[2]:.3f}, avg={worst[3]:.3f}, F(a=1)={worst[4]:.3f})")
    print("(finite diagnostic only; no proof)")


if __name__ == "__main__":
    main()
