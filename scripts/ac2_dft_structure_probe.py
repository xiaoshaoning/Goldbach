#!/usr/bin/env python3
"""Structural DFT probe of the ratio-Fourier coefficients A_s.

For prime q and cyclic character index s, chi_s(a)=exp(2*pi*i*s*t_a/n),
so F_a-A0 is the discrete Fourier transform of A_s.  Reports:
- Hermitian symmetry A_{n-s} vs conj(A_s);
- L1/L2 ratio, autocorrelation R_h/R_0 and max |R_h|;
- phase circular concentration and peak counts vs RMS.
Uses cached zeros; finite diagnostic only; no proof.
"""
import argparse
import math
import pickle

import numpy as np

from ac2_uniform_probe import DirichletGroup
from ac2_primitive_probe import pair_matrix, DEFAULT_ZERO_CACHE


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--qs', type=int, nargs='+', default=[43, 47, 53])
    ap.add_argument('--T', type=float, default=100.0)
    ap.add_argument('--logxs', type=float, nargs='+', default=[25.0, 100.0])
    ap.add_argument('--Tmax', type=float, default=110.0)
    ap.add_argument('--step', type=float, default=0.5)
    ap.add_argument('--dps', type=int, default=10)
    ap.add_argument('--cache', default=DEFAULT_ZERO_CACHE)
    args = ap.parse_args()

    with open(args.cache, 'rb') as fh:
        cache = pickle.load(fh)
    groups = {q: DirichletGroup(q) for q in args.qs}

    for logx in args.logxs:
        print(f"\n=== logx={logx:g} T={args.T:g} ===")
        print("q n hermErr L1/L2 max|R|/R0 avg|R|/R0 |meanPhase| peak>2RMS peak>3RMS")
        for q in args.qs:
            key = (q, float(args.Tmax), float(args.step), int(args.dps))
            if key not in cache:
                continue
            grp = groups[q]
            n = len(grp.keys)
            if n != q - 1:
                continue
            K = pair_matrix(cache[key], args.T, logx, 'sharp')
            A = np.zeros(n, dtype=complex)
            for s in range(1, n):
                for i in range(n):
                    A[s] += K[i, (i + s) % n]
            # Hermitian symmetry check A[n-s] vs conj(A[s])
            hsum = 0.0
            hnorm = 0.0
            for s in range(1, n):
                d = abs(A[n - s] - np.conj(A[s]))
                hsum += d * d
                hnorm += abs(A[s]) ** 2
            herr = math.sqrt(hsum / hnorm) if hnorm else 0.0
            # L1/L2
            l1 = float(np.sum(np.abs(A[1:])))
            l2 = math.sqrt(float(np.sum(np.abs(A[1:]) ** 2)))
            # cyclic autocorrelation on the m=n-1 nonzero coefficients;
            # exclude lag 0 (mod m) to avoid the trivial R_0
            m = n - 1
            Aseq = A[1:]
            R0 = float(np.sum(np.abs(Aseq) ** 2))
            Rss = []
            for h in range(1, m):
                val = 0j
                for j in range(m):
                    val += Aseq[j] * np.conj(Aseq[(j + h) % m])
                Rss.append(abs(val))
            maxR = max(Rss) / R0 if R0 else 0.0
            avgR = sum(Rss) / len(Rss) / R0 if R0 else 0.0
            # phase concentration
            phases = np.angle(A[1:])
            mean_phase = abs(np.mean(np.exp(1j * phases))) if len(phases) else 0.0
            # DFT via units
            F = []
            for a in grp.units:
                vals = np.array([grp.tables[i][a] for i in range(n)])
                F.append(complex(np.vdot(vals, K @ vals)))
            F = np.array(F, dtype=complex)
            A0 = complex(np.sum(np.diag(K)))
            dev = np.abs(F - A0)
            rms = math.sqrt(float(np.mean(dev ** 2)))
            p2 = int(np.sum(dev > 2 * rms))
            p3 = int(np.sum(dev > 3 * rms))
            print(f"{q:2d} {n:2d} {herr:8.4f} {l1/l2:8.4f} "
                  f"{maxR:9.4f} {avgR:9.4f} {mean_phase:11.4f} "
                  f"{p2:10d} {p3:10d}")


if __name__ == '__main__':
    main()
