#!/usr/bin/env python3
"""Pointwise ratio-shift coefficient bound for AC2.

Computes max_{s!=0} |A_s(q)|/(T log(qT)) and max |A_s|/T for cached
prime moduli and T cuts.  If |A_s| << T log^C(qT) uniformly in s,q, then
L1=sum_s |A_s| << phi(q) T log^C and AC2 follows by the triangle bound.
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
    ap.add_argument('--Tcuts', type=float, nargs='+', default=[25, 50, 75, 100])
    ap.add_argument('--logxs', type=float, nargs='+', default=[25, 100])
    ap.add_argument('--Tmax', type=float, default=110.0)
    ap.add_argument('--step', type=float, default=0.5)
    ap.add_argument('--dps', type=int, default=10)
    ap.add_argument('--cache', default=DEFAULT_ZERO_CACHE)
    args = ap.parse_args()
    with open(args.cache, 'rb') as fh:
        cache = pickle.load(fh)
    groups = {q: DirichletGroup(q) for q in args.qs}
    print("T logx avgMaxA/(Tlog) maxMaxA/(Tlog) avgMaxA/T maxMaxA/T")
    for T in args.Tcuts:
        for logx in args.logxs:
            v1 = []
            v2 = []
            for q in args.qs:
                grp = groups[q]
                n = len(grp.keys)
                if n != q - 1:
                    continue
                key = (q, float(args.Tmax), float(args.step), int(args.dps))
                if key not in cache:
                    continue
                K = pair_matrix(cache[key], T, logx, 'sharp')
                A = np.zeros(n, dtype=complex)
                for s in range(1, n):
                    for i in range(n):
                        A[s] += K[i, (i + s) % n]
                mx = float(np.max(np.abs(A[1:])))
                v1.append(mx / (T * math.log(q * T)))
                v2.append(mx / T)
            print(f"{T:4.0f} {logx:4.0f} {np.mean(v1):14.4f} "
                  f"{np.max(v1):14.4f} {np.mean(v2):10.4f} {np.max(v2):10.4f}")


if __name__ == '__main__':
    main()
