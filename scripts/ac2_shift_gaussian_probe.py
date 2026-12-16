#!/usr/bin/env python3
"""Distribution of |A_s| relative to D_s=sum_i |K_{i,i+s}|^2.

For cached prime moduli, checks whether the ratio-shift coefficient looks
like a complex Gaussian sum with variance D_s:
  mean |A_s|^2/D_s, max |A_s|/sqrt(D_s), counts > 2, > 3,
and compares max with sqrt(2 log(phi-1)).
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
    ap.add_argument('--T', type=float, default=100.0)
    ap.add_argument('--logxs', type=float, nargs='+', default=[25, 100])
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
        print("q n avgA2/D maxR maxR/sqrt(2logm) meanR >2 >3")
        for q in args.qs:
            grp = groups[q]
            n = len(grp.keys)
            if n != q - 1:
                continue
            key = (q, float(args.Tmax), float(args.step), int(args.dps))
            if key not in cache:
                continue
            K = pair_matrix(cache[key], args.T, logx, 'sharp')
            rat2 = []
            rat = []
            for s in range(1, n):
                A = 0j
                D = 0.0
                for i in range(n):
                    v = K[i, (i + s) % n]
                    A += v
                    D += abs(v) ** 2
                if D > 1e-30:
                    rat2.append(abs(A) ** 2 / D)
                    rat.append(abs(A) / math.sqrt(D))
            m = n - 1
            g = math.sqrt(2.0 * math.log(m)) if m > 1 else 0.0
            maxR = max(rat) if rat else 0.0
            print(f"{q:2d} {n:2d} {np.mean(rat2) if rat2 else 0:8.3f} "
                  f"{maxR:6.3f} {maxR / g if g else 0:12.3f} "
                  f"{np.mean(rat) if rat else 0:6.3f} "
                  f"{sum(1 for x in rat if x > 2):2d} "
                  f"{sum(1 for x in rat if x > 3):2d}")


if __name__ == '__main__':
    main()
