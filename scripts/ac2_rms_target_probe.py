#!/usr/bin/env python3
"""Check the direct-max/RMS target scaling for AC2.

E_q = mean_a |F_{q,a}-A0|^2.  Random/Gaussian extremum suggests
  maxdev ~ sqrt(2 log phi) * sqrt(E_q),
which is <= phi T when E_q << phi^2 T (up to log factors and T>=log phi).
Reports E_q/(phi^2 T), and actual maxdev/(phiT) vs the Gaussian envelope
sqrt(2 log phi * E_q)/(phi T).  Cached zeros; finite diagnostic only.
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
    print("T logx avg E/(phi^2 T) max E/(phi^2 T) "
          "avg G/(phiT) max G/(phiT) avg maxdev/(phiT) max maxdev/(phiT)")
    for T in args.Tcuts:
        for logx in args.logxs:
            Er = []
            Gs = []
            Ms = []
            for q in args.qs:
                grp = groups[q]
                n = len(grp.keys)
                if n != q - 1:
                    continue
                key = (q, float(args.Tmax), float(args.step), int(args.dps))
                if key not in cache:
                    continue
                K = pair_matrix(cache[key], T, logx, 'sharp')
                F = []
                for a in grp.units:
                    v = np.array([grp.tables[i][a] for i in range(n)])
                    F.append(complex(np.vdot(v, K @ v)))
                F = np.array(F, dtype=complex)
                A0 = complex(np.sum(np.diag(K)))
                dev = np.abs(F - A0)
                E = float(np.mean(dev ** 2))
                rms = math.sqrt(E)
                mx = float(np.max(dev))
                Er.append(E / (n * n * T))
                Gs.append(math.sqrt(2.0 * math.log(max(n, 2))) * rms
                          / (n * T))
                Ms.append(mx / (n * T))
            print(f"{T:4.0f} {logx:4.0f} {np.mean(Er):14.4f} "
                  f"{np.max(Er):14.4f} {np.mean(Gs):11.4f} "
                  f"{np.max(Gs):11.4f} {np.mean(Ms):15.4f} "
                  f"{np.max(Ms):15.4f}")


if __name__ == '__main__':
    main()
