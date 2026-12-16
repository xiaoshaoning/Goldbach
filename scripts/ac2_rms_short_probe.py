#!/usr/bin/env python3
"""Short-height test of the RMS target E_q/(phi^2 T) and Gaussian max ratio.

Cached q=29..53, T=5..100, logx=25/100.  Checks whether the RMS target
scaling E_q << phi^2 T log^C and Gaussian envelope remain stable in q>>T.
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
    ap.add_argument('--Tcuts', type=float, nargs='+',
                    default=[5, 10, 15, 20, 35, 50, 100])
    ap.add_argument('--logxs', type=float, nargs='+', default=[25, 100])
    ap.add_argument('--Tmax', type=float, default=110.0)
    ap.add_argument('--step', type=float, default=0.5)
    ap.add_argument('--dps', type=int, default=10)
    ap.add_argument('--cache', default=DEFAULT_ZERO_CACHE)
    args = ap.parse_args()
    with open(args.cache, 'rb') as fh:
        cache = pickle.load(fh)
    groups = {q: DirichletGroup(q) for q in args.qs}
    print("T logx avg E/(phi^2T) max E/(phi^2T) "
          "avg G/(phiT) max maxdev/(phiT) avg maxdev/G")
    for T in args.Tcuts:
        for logx in args.logxs:
            Er = []
            Gs = []
            Ms = []
            Rat = []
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
                G = math.sqrt(2.0 * math.log(max(n, 2))) * rms
                Er.append(E / (n * n * T))
                Gs.append(G / (n * T))
                Ms.append(mx / (n * T))
                Rat.append(mx / G if G > 0 else 0.0)
            print(f"{T:4.0f} {logx:4.0f} {np.mean(Er):14.4f} "
                  f"{np.max(Er):14.4f} {np.mean(Gs):11.4f} "
                  f"{np.max(Ms):15.4f} {np.mean(Rat):11.4f}")


if __name__ == '__main__':
    main()
