#!/usr/bin/env python3
"""Dense-logx probe of zero-pair interference D_cross = D_q - Ddiag.

Checks whether D_cross is small across logx and how it scales with phi^2 T.
Cached zeros; finite diagnostic only.
"""
import argparse
import pickle
import numpy as np
from ac2_uniform_probe import DirichletGroup
from ac2_primitive_probe import pair_matrix, DEFAULT_ZERO_CACHE


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--qs', type=int, nargs='+', default=[43, 47, 53])
    ap.add_argument('--logxs', type=float, nargs='+',
                    default=[5, 10, 15, 25, 40, 60, 100, 150, 200])
    ap.add_argument('--T', type=float, default=100.0)
    ap.add_argument('--Tmax', type=float, default=110.0)
    ap.add_argument('--step', type=float, default=0.5)
    ap.add_argument('--dps', type=int, default=10)
    ap.add_argument('--cache', default=DEFAULT_ZERO_CACHE)
    args = ap.parse_args()
    with open(args.cache, 'rb') as fh:
        cache = pickle.load(fh)
    groups = {q: DirichletGroup(q) for q in args.qs}
    print("q logx D/(phi^2T) Ddiag/(phi^2T) Dcross/(phi^2T) Dcross/D")
    for q in args.qs:
        grp = groups[q]
        n = len(grp.keys)
        key = (q, float(args.Tmax), float(args.step), int(args.dps))
        if key not in cache:
            continue
        zs = [np.array([g for g in zs if abs(g) <= args.T])
              for zs in cache[key]]
        Ddiag = 0.0
        for i in range(n):
            zi = zs[i]
            for j in range(n):
                if i == j:
                    continue
                zj = zs[j]
                if len(zi) == 0 or len(zj) == 0:
                    continue
                diff = zi[:, None] - zj[None, :]
                w = 4.0 / (4.0 + diff * diff)
                Ddiag += float(np.sum(w * w))
        den = n * n * args.T
        for logx in args.logxs:
            K = pair_matrix(cache[key], args.T, logx, 'sharp')
            D = float(np.sum(np.abs(K) ** 2)
                      - np.sum(np.abs(np.diag(K)) ** 2))
            C = D - Ddiag
            print(f"{q:2d} {logx:4.0f} {D/den:12.4f} "
                  f"{Ddiag/den:14.4f} {C/den:15.4f} "
                  f"{C/D if D else 0:9.3f}")


if __name__ == '__main__':
    main()
