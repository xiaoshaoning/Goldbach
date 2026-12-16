#!/usr/bin/env python3
"""Dense-logx ratio E_q/D_q for cached AC2 kernels.

E_q=sum_s |A_s|^2, D_q=||K_off||_F^2.  Checks whether cross-shift
interference is of comparable size to D_q across logx.  Finite diagnostic.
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
    for q in args.qs:
        grp = DirichletGroup(q)
        n = len(grp.keys)
        key = (q, float(args.Tmax), float(args.step), int(args.dps))
        if key not in cache:
            continue
        print(f"q={q:2d}")
        for logx in args.logxs:
            K = pair_matrix(cache[key], args.T, logx, 'sharp')
            A = np.zeros(n, dtype=complex)
            for s in range(1, n):
                for i in range(n):
                    A[s] += K[i, (i + s) % n]
            E = float(np.sum(np.abs(A[1:]) ** 2))
            D = float(np.sum(np.abs(K) ** 2)
                      - np.sum(np.abs(np.diag(K)) ** 2))
            C = E - D
            print(f"  logx={logx:4.0f} E/D={E/D if D else 0:7.3f} "
                  f"C/D={C/D if D else 0:8.3f}")


if __name__ == '__main__':
    main()
