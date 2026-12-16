#!/usr/bin/env python3
"""Summarize the ratio-Fourier second moment E_q from cached AC2 zeros.

E_q = (1/phi(q)) sum_a |F_{q,a} - A0|^2 = sum_{s != 0} |A_s|^2.
Reports average/max of E_q/(phi(q) T^2) and max_a |F|/(phi(q) T)
over cached moduli and T cuts.  Finite diagnostic only; no proof.
"""
import argparse
import pickle

import numpy as np

from ac2_uniform_probe import DirichletGroup
from ac2_primitive_probe import pair_matrix, DEFAULT_ZERO_CACHE


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--qs', type=int, nargs='+',
                    default=[29, 31, 37, 41, 43, 47, 53])
    ap.add_argument('--Tcuts', type=float, nargs='+',
                    default=[25, 50, 75, 100])
    ap.add_argument('--logxs', type=float, nargs='+', default=[25, 100])
    ap.add_argument('--Tmax', type=float, default=110.0)
    ap.add_argument('--step', type=float, default=0.5)
    ap.add_argument('--dps', type=int, default=10)
    ap.add_argument('--cache', default=DEFAULT_ZERO_CACHE)
    args = ap.parse_args()

    with open(args.cache, 'rb') as fh:
        cache = pickle.load(fh)
    groups = {q: DirichletGroup(q) for q in args.qs}
    print("T logx avgE_norm maxE_norm avgL1_norm maxL1_norm avgMax_norm maxMax_norm")
    for T in args.Tcuts:
        for logx in args.logxs:
            En = []
            Mx = []
            L1s = []
            for q in args.qs:
                key = (q, float(args.Tmax), float(args.step), int(args.dps))
                if key not in cache:
                    continue
                grp = groups[q]
                zs = cache[key]
                K = pair_matrix(zs, T, logx, 'sharp')
                n = len(grp.keys)
                F = []
                for a in grp.units:
                    vals = np.array([grp.tables[i][a] for i in range(n)])
                    F.append(complex(np.vdot(vals, K @ vals)))
                F = np.array(F, dtype=complex)
                A0 = complex(np.mean(F))
                dev2 = float(np.mean(np.abs(F - A0) ** 2))
                En.append(dev2 / (n * T * T))
                Mx.append(float(np.max(np.abs(F))) / (n * T))
                L1 = 0.0
                for s in range(1, n):
                    A = 0j
                    for i in range(n):
                        A += K[i, (i + s) % n]
                    L1 += abs(A)
                L1s.append(L1 / (n * T))
            print(f"{T:4.0f} {logx:4.0f} {np.mean(En):8.4f} "
                  f"{np.max(En):8.4f} {np.mean(L1s):8.4f} "
                  f"{np.max(L1s):8.4f} {np.mean(Mx):10.4f} "
                  f"{np.max(Mx):10.4f}")


if __name__ == '__main__':
    main()
