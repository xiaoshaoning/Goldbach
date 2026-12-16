#!/usr/bin/env python3
"""Test the sup_{T'<=T} max_a layer of AC2 from cached zeros.

For q=43,47,53, T=100, computes F_a at T' cuts and the cumulative maximal
over T'<=T, normalized by phi*T (outer T).  Finite diagnostic only.
"""
import argparse
import pickle
import numpy as np
from ac2_uniform_probe import DirichletGroup
from ac2_primitive_probe import pair_matrix, DEFAULT_ZERO_CACHE


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--qs', type=int, nargs='+', default=[43, 47, 53])
    ap.add_argument('--Tcuts', type=float, nargs='+',
                    default=[5, 10, 15, 20, 25, 35, 50, 75, 100])
    ap.add_argument('--logxs', type=float, nargs='+', default=[25, 100])
    ap.add_argument('--Tmax', type=float, default=110.0)
    ap.add_argument('--step', type=float, default=0.5)
    ap.add_argument('--dps', type=int, default=10)
    ap.add_argument('--cache', default=DEFAULT_ZERO_CACHE)
    args = ap.parse_args()
    with open(args.cache, 'rb') as fh:
        cache = pickle.load(fh)
    groups = {q: DirichletGroup(q) for q in args.qs}
    for logx in args.logxs:
        print(f"\n=== logx={logx:g} ===")
        for q in args.qs:
            grp = groups[q]
            n = len(grp.keys)
            key = (q, float(args.Tmax), float(args.step), int(args.dps))
            if key not in cache:
                continue
            # cumulative over T per residue a
            cum = None
            bestT = None
            for T in args.Tcuts:
                K = pair_matrix(cache[key], T, logx, 'sharp')
                F = []
                for a in grp.units:
                    v = np.array([grp.tables[i][a] for i in range(n)])
                    F.append(complex(np.vdot(v, K @ v)))
                F = np.array(F, dtype=complex)
                A0 = complex(np.sum(np.diag(K)))
                dev = np.abs(F - A0)
                if cum is None:
                    cum = dev.copy()
                    bestT = np.full(len(dev), T)
                else:
                    mask = dev > cum
                    cum[mask] = dev[mask]
                    bestT[mask] = T
            T = args.Tcuts[-1]
            outer = n * T
            imax = int(np.argmax(cum))
            print(f"q={q:2d} max cum maxdev/(phiT)={cum[imax]/outer:.4f} "
                  f"argmax T'={bestT[imax]:.0f}; "
                  f"final maxdev/(phiT)={max(dev)/(n*T):.4f} "
                  f"finalT={args.Tcuts[-1]:.0f}")


if __name__ == '__main__':
    main()
