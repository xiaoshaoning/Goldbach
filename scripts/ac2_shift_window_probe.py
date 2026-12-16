#!/usr/bin/env python3
"""Window/smoothing diagnostic for pointwise ratio-shift coefficient A_s.

For cached q=43,47,53, T=100, logx grid, compares sharp/Fejer/Gauss
windows on zeros and reports max_s |A_s|/(T log(qT)) and maxdev/(phi T).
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
    ap.add_argument('--qs', type=int, nargs='+', default=[43, 47, 53])
    ap.add_argument('--T', type=float, default=100.0)
    ap.add_argument('--logxs', type=float, nargs='+',
                    default=[5, 10, 15, 25, 40, 60, 100, 150, 200])
    ap.add_argument('--windows', nargs='+', default=['sharp', 'fejer', 'gauss'])
    ap.add_argument('--Tmax', type=float, default=110.0)
    ap.add_argument('--step', type=float, default=0.5)
    ap.add_argument('--dps', type=int, default=10)
    ap.add_argument('--cache', default=DEFAULT_ZERO_CACHE)
    args = ap.parse_args()
    with open(args.cache, 'rb') as fh:
        cache = pickle.load(fh)
    groups = {q: DirichletGroup(q) for q in args.qs}
    for kind in args.windows:
        print(f"\n=== window={kind} T={args.T:g} ===")
        print("q logx max|A_s|/(Tlog) maxdev/(phiT)")
        for q in args.qs:
            grp = groups[q]
            n = len(grp.keys)
            key = (q, float(args.Tmax), float(args.step), int(args.dps))
            if key not in cache:
                continue
            valsA = []
            valsM = []
            for logx in args.logxs:
                K = pair_matrix(cache[key], args.T, logx, kind)
                A = np.zeros(n, dtype=complex)
                for s in range(1, n):
                    for i in range(n):
                        A[s] += K[i, (i + s) % n]
                mxA = float(np.max(np.abs(A[1:])))
                F = []
                for a in grp.units:
                    v = np.array([grp.tables[i][a] for i in range(n)])
                    F.append(complex(np.vdot(v, K @ v)))
                F = np.array(F, dtype=complex)
                A0 = complex(np.sum(np.diag(K)))
                md = float(np.max(np.abs(F - A0)))
                valsA.append(mxA / (args.T * math.log(q * args.T)))
                valsM.append(md / (n * args.T))
            print(f"{q:2d} maxA={max(valsA):.4f} avgA={np.mean(valsA):.4f} "
                  f"maxdev={max(valsM):.4f} avgdev={np.mean(valsM):.4f}")


if __name__ == '__main__':
    main()
