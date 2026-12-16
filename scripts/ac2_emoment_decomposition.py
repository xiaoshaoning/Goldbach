#!/usr/bin/env python3
"""Decompose the AC2 ratio-Fourier second moment E_q.

E_q = (1/phi) sum_a |F_a - A0|^2 = sum_{s!=0} |A_s|^2
    = D_q + C_q,
where D_q = sum_{i!=j} |K_{i,j}|^2 = ||K_off||_F^2 and C_q is the
cross-character interference.  Reads cached zeros and reports
D_q/(phi T^2), C_q/(phi T^2), E_q/(phi T^2) and C/D.
Finite numerical diagnostic only; no proof.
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
    print("T logx q model D_norm C_norm E_norm C/D")
    agg = {}
    for T in args.Tcuts:
        for logx in args.logxs:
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
                E = float(np.mean(np.abs(F - A0) ** 2))
                D = float(np.sum(np.abs(K) ** 2)
                          - np.sum(np.abs(np.diag(K)) ** 2))
                C = E - D
                den = n * T * T
                print(f"{T:4.0f} {logx:4.0f} {q:2d} actual "
                      f"{D/den:8.4f} {C/den:9.4f} {E/den:8.4f} "
                      f"{(C/D if D else 0):8.3f}")
                agg.setdefault((T, logx), []).append((D / den, C / den,
                                                       E / den, C / D))
            if (T, logx) in agg:
                arr = np.array(agg[(T, logx)])
                print(f"# T={T:g} logx={logx:g} avg D={arr[:,0].mean():.4f} "
                      f"maxD={arr[:,0].max():.4f} "
                      f"avgC={arr[:,1].mean():.4f} "
                      f"avgE={arr[:,2].mean():.4f} maxE={arr[:,2].max():.4f} "
                      f"avgC/D={arr[:,3].mean():.3f}")


if __name__ == '__main__':
    main()
