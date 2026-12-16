#!/usr/bin/env python3
"""Autocorrelation/DFT maximal bound probe for AC2.

With A_s=sum_i K_{i,i+s} and R_h=sum_s A_{s+h} conj(A_s), the identity
|F_a-A0|^2 = sum_h chi_h(a) R_h implies
    max_a |F_a-A0| <= sqrt(sum_{h != 0} |R_h|).
Reports bound/(phi*T), maxdev/(phi*T), maxdev/bound, and
sum|R_h|/(phi^2 T^2) from cached zeros.  Finite diagnostic only; no proof.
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
    print("T logx avgB avgM maxM avgRatio maxRatio avgSumR maxSumR")
    for T in args.Tcuts:
        for logx in args.logxs:
            Bs, Ms, Rats, Ss = [], [], [], []
            for q in args.qs:
                key = (q, float(args.Tmax), float(args.step), int(args.dps))
                if key not in cache:
                    continue
                grp = groups[q]
                n = len(grp.keys)
                if n != q - 1:
                    continue
                m = n - 1
                K = pair_matrix(cache[key], T, logx, 'sharp')
                A = np.zeros(n, dtype=complex)
                for s in range(1, n):
                    for i in range(n):
                        A[s] += K[i, (i + s) % n]
                Aseq = A[1:]
                sumR = 0.0
                for h in range(1, m):
                    val = 0j
                    for j in range(m):
                        val += Aseq[j] * np.conj(Aseq[(j + h) % m])
                    sumR += abs(val)
                bound = math.sqrt(sumR)
                F = []
                for a in grp.units:
                    vals = np.array([grp.tables[i][a] for i in range(n)])
                    F.append(complex(np.vdot(vals, K @ vals)))
                F = np.array(F, dtype=complex)
                A0 = complex(np.sum(np.diag(K)))
                maxdev = float(np.max(np.abs(F - A0)))
                scale = n * T
                Bs.append(bound / scale)
                Ms.append(maxdev / scale)
                Rats.append(maxdev / bound if bound else 0.0)
                Ss.append(sumR / (scale * scale))
            print(f"{T:4.0f} {logx:4.0f} {np.mean(Bs):7.4f} "
                  f"{np.mean(Ms):7.4f} {np.max(Ms):7.4f} "
                  f"{np.mean(Rats):8.4f} {np.max(Rats):8.4f} "
                  f"{np.mean(Ss):8.4f} {np.max(Ss):8.4f}")


if __name__ == '__main__':
    main()
