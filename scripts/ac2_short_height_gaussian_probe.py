#!/usr/bin/env python3
"""Short-height Gaussian-extreme ratio for direct AC2 maxdev.

Computes maxdev/(sqrt(2 log phi) RMS) and maxdev/(phi T) for cached
q=29..53, T=5..100, logx=25/100, testing q>>T direct-max scaling.
Finite diagnostic only; no proof.
"""
import argparse
import math
import pickle
import numpy as np

from ac2_uniform_probe import DirichletGroup
from ac2_primitive_probe import pair_matrix, DEFAULT_ZERO_CACHE


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--qs', type=int, nargs='+',
                    default=[29, 31, 37, 41, 43, 47, 53])
    ap.add_argument('--Tcuts', type=float, nargs='+',
                    default=[5, 10, 15, 20, 35, 50, 100])
    ap.add_argument('--logxs', type=float, nargs='+', default=[25, 100])
    ap.add_argument('--Tmax', type=float, default=110.0)
    ap.add_argument('--step', type=float, default=0.5)
    ap.add_argument('--dps', type=int, default=10)
    ap.add_argument('--cache', default=DEFAULT_ZERO_CACHE)
    args = ap.parse_args()
    with open(args.cache, 'rb') as fh:
        cache = pickle.load(fh)
    groups = {q: DirichletGroup(q) for q in args.qs}
    print("T logx avgGaussRatio maxGaussRatio avgMax_norm maxMax_norm")
    for T in args.Tcuts:
        for logx in args.logxs:
            ratios = []
            maxs = []
            for q in args.qs:
                grp = groups[q]
                n = len(grp.keys)
                if n != q - 1:
                    continue
                key = (q, float(args.Tmax), float(args.step), int(args.dps))
                if key not in cache:
                    continue
                K = pair_matrix(cache[key], T, logx, 'sharp')
                F = []
                for a in grp.units:
                    v = np.array([grp.tables[i][a] for i in range(n)])
                    F.append(complex(np.vdot(v, K @ v)))
                F = np.array(F, dtype=complex)
                A0 = complex(np.sum(np.diag(K)))
                dev = np.abs(F - A0)
                rms = math.sqrt(float(np.mean(dev ** 2)))
                mx = float(np.max(dev))
                g = math.sqrt(2.0 * math.log(max(n, 2))) * rms
                ratios.append(mx / g if g > 0 else 0.0)
                maxs.append(mx / (n * T))
            print(f"{T:4.0f} {logx:4.0f} {np.mean(ratios):10.4f} "
                  f"{np.max(ratios):10.4f} {np.mean(maxs):10.4f} "
                  f"{np.max(maxs):10.4f}")


if __name__ == '__main__':
    main()
