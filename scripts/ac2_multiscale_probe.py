#!/usr/bin/env python3
"""Dyadic/Gabor smoothing probe for AC2 maximal quantity.

For q=11 and characters mod q, zeros up to Tmax=30, computes
F_{q,a}(x,T) with different cutoff windows in gamma:
  sharp:  indicator |g|<=T
  fejer:  max(0,1-|g|/T)
  gauss:  exp(-(g/T)^2)
and reports max/avg and max/(phi*T) for T=4,8,16,30 and logx=10,100.
Also computes the cumulative maximal over T'<=T on the chosen grid.
Finite diagnostic only.
"""
import math
import numpy as np

from ac2_complex_char_probe import char_table, find_zeros_strip


def window(g, T, kind):
    ag = abs(g)
    if kind == 'sharp':
        return 1.0 if ag <= T else 0.0
    if kind == 'fejer':
        return max(0.0, 1.0 - ag / T)
    if kind == 'gauss':
        return math.exp(-(ag / T) ** 2)
    return 0.0


def F_values(chars, zeros, T, logx, kind):
    n = len(chars)
    # precompute pair kernels
    K = np.zeros((n, n), dtype=complex)
    for i in range(n):
        zi = np.array(zeros[i])
        wi = np.array([window(g, T, kind) for g in zi])
        for j in range(n):
            zj = np.array(zeros[j])
            wj = np.array([window(g, T, kind) for g in zj])
            diff = (zi[:, None] - zj[None, :])
            w = 4.0 / (4.0 + diff * diff)
            ww = w * (wi[:, None] * wj[None, :])
            K[i, j] = np.sum(ww * np.exp(1j * logx * diff))
    units = list(range(1, len(chars) + 1))
    vals = []
    for a in units:
        val = 0j
        for i in range(n):
            ci = chars[i][a]
            for j in range(n):
                cj = chars[j][a]
                val += ci.conjugate() * cj * K[i, j]
        vals.append(val.real)
    return vals


def main():
    q = 11
    Tmax = 30.0
    chars = [char_table(q, k) for k in range(q - 1)]
    zeros = [find_zeros_strip(chi, Tmax) for chi in chars]
    Ts = [4.0, 8.0, 16.0, 30.0]
    logxs = [10.0, 100.0]
    print(f"q={q}, chars={len(chars)}, Tmax={Tmax}")
    for kind in ['sharp', 'fejer', 'gauss']:
        print(f"\n--- window={kind} ---")
        for logx in logxs:
            Fgrid = {}
            for T in Ts:
                vals = F_values(chars, zeros, T, logx, kind)
                Fgrid[T] = vals
                mx = max(vals)
                avg = sum(vals) / len(vals)
                print(f"T={T:4.1f} logx={logx:5.1f}: max={mx:10.3f} "
                      f"avg={avg:10.3f} max/avg={mx/avg if avg else 0:7.3f} "
                      f"max/(phi T)={mx/((q-1)*T):8.4f}")
            # cumulative maximal across T'<=T grid
            for T in Ts:
                cum = [max(Fgrid[TT][a] for TT in Ts if TT <= T)
                       for a in range(len(Fgrid[T]))]
                mx = max(cum)
                avg = sum(cum) / len(cum)
                print(f"  cumulative T<={T:4.1f}: max={mx:10.3f} "
                      f"avg={avg:10.3f} max/avg={mx/avg if avg else 0:7.3f}")
    print("\nAC2 MULTISCALE PROBE COMPLETED")


if __name__ == "__main__":
    main()
