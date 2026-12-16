#!/usr/bin/env python3
"""Decompose autocorrelation sum sum_h |R_h| for AC2.

Splits R_h into diagonal (i=j) and cross (i!=j) character-pair parts, and
reports concentration over lags h (small h vs all).  Cached zeros only;
finite diagnostic, no proof.
"""
import argparse
import pickle
import numpy as np

from ac2_uniform_probe import DirichletGroup
from ac2_primitive_probe import pair_matrix, DEFAULT_ZERO_CACHE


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

    for logx in args.logxs:
        print(f"\n=== logx={logx:g} T={args.T:g} ===")
        print("q sumR_norm diag_frac cross_frac lag<=5_frac lag<=10_frac")
        for q in args.qs:
            grp = DirichletGroup(q)
            n = len(grp.keys)
            m = n - 1
            key = (q, float(args.Tmax), float(args.step), int(args.dps))
            if key not in cache:
                continue
            K = pair_matrix(cache[key], args.T, logx, 'sharp')
            A = np.zeros(n, dtype=complex)
            for s in range(1, n):
                for i in range(n):
                    A[s] += K[i, (i + s) % n]
            Aseq = A[1:]
            vals = []
            for h in range(1, m):
                R = 0j
                for j in range(m):
                    R += Aseq[j] * np.conj(Aseq[(j + h) % m])
                vals.append(abs(R))
            sumR = sum(vals)
            scale = n * args.T
            # diag/cross summed over h
            sd = 0.0
            sc = 0.0
            for h in range(1, m):
                Rd = 0j
                for s in range(1, n):
                    for i in range(n):
                        Rd += K[i, (i + s) % n] * np.conj(K[i, (i + s + h) % n])
                # recompute R total for this h (already in vals[h-1])
                sd += abs(Rd)
                sc += abs(vals[h - 1] - abs(Rd))
            # fraction of sumR from lags 1..5 and 1..10 (including wrap?)
            def lag_sum(d):
                tot = 0.0
                for h in range(1, m):
                    dmin = min(h, m - h)
                    if dmin <= d:
                        tot += vals[h - 1]
                return tot
            print(f"{q:2d} {sumR/(scale*scale):9.4f} "
                  f"{sd/sumR if sumR else 0:9.3f} "
                  f"{(sumR-sd)/sumR if sumR else 0:10.3f} "
                  f"{lag_sum(5)/sumR if sumR else 0:12.3f} "
                  f"{lag_sum(10)/sumR if sumR else 0:13.3f}")


if __name__ == '__main__':
    main()
