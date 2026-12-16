#!/usr/bin/env python3
"""Decompose D_q=sum_{i!=j}|K_{i,j}|^2 into zero-pair diagonal and cross.

For each offdiagonal pair (i,j), K_{i,j}=sum_{g in Zi,d in Zj} w(g-d)
e^{iL(g-d)}.  Compare |K_{i,j}|^2 with the diagonal pair energy
sum_{g,d} w(g-d)^2 and report D_q/(phi^2 T), Ddiag/(phi^2 T), fraction.
Finite diagnostic only; no proof.
"""
import argparse
import pickle
import numpy as np
from ac2_uniform_probe import DirichletGroup
from ac2_primitive_probe import DEFAULT_ZERO_CACHE


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--qs', type=int, nargs='+', default=[43, 47, 53])
    ap.add_argument('--logxs', type=float, nargs='+', default=[25, 100])
    ap.add_argument('--T', type=float, default=100.0)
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
        print("q D/(phi^2T) Ddiag/(phi^2T) Ddiag/D")
        for q in args.qs:
            grp = groups[q]
            n = len(grp.keys)
            key = (q, float(args.Tmax), float(args.step), int(args.dps))
            if key not in cache:
                continue
            zs = [np.array([g for g in zs if abs(g) <= args.T])
                  for zs in cache[key]]
            D = 0.0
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
                    K = np.sum(w * np.exp(1j * logx * diff))
                    D += abs(K) ** 2
                    Ddiag += float(np.sum(w * w))
            den = n * n * args.T
            print(f"{q:2d} {D/den:12.4f} {Ddiag/den:14.4f} "
                  f"{Ddiag/D if D else 0:9.3f}")


if __name__ == '__main__':
    main()
