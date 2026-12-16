#!/usr/bin/env python3
"""Empirical zero-density constants for the Ddiag zero-counting bound.

For cached q=29..53, T=100, counts zeros of each character in unit height
intervals, checks max per unit interval vs log(qT), total zero count vs
T log(qT), and compares Ddiag with a unit-interval zero-count bound.
Finite diagnostic only; no proof.
"""
import argparse
import math
import pickle
import numpy as np
from ac2_primitive_probe import DEFAULT_ZERO_CACHE


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--qs', type=int, nargs='+',
                    default=[29, 31, 37, 41, 43, 47, 53])
    ap.add_argument('--T', type=float, default=100.0)
    ap.add_argument('--Tmax', type=float, default=110.0)
    ap.add_argument('--step', type=float, default=0.5)
    ap.add_argument('--dps', type=int, default=10)
    ap.add_argument('--cache', default=DEFAULT_ZERO_CACHE)
    args = ap.parse_args()
    with open(args.cache, 'rb') as fh:
        cache = pickle.load(fh)
    print("q log(qT) maxZeroPerInt avgZeroPerInt max/ log(qT) "
          "Ntot/(T log)")
    for q in args.qs:
        key = (q, float(args.Tmax), float(args.step), int(args.dps))
        if key not in cache:
            continue
        counts = []
        tot = 0
        for zs in cache[key]:
            z = np.array([g for g in zs if abs(g) <= args.T])
            tot += len(z)
            bins = np.floor(z).astype(int)
            if len(bins):
                vals, cnts = np.unique(bins, return_counts=True)
                counts.extend(cnts.tolist())
        mx = max(counts) if counts else 0
        av = sum(counts) / len(counts) if counts else 0
        logqT = math.log(q * args.T)
        print(f"{q:2d} {logqT:8.3f} {mx:14d} {av:14.3f} "
              f"{mx/logqT:12.3f} {tot/(args.T*logqT):12.3f}")


if __name__ == '__main__':
    main()
