#!/usr/bin/env python3
"""Empirical exponential-moment diagnostic for AC2 residue fluctuations.

For cached q=43,47,53 and T=5,25,100, logx=25/100, computes empirical
MGF of z=|F_a-A0|/RMS: log(mean exp(t z))/t^2 for t=1..5, indicating
sub-Gaussian scale and outlier dominance.  Finite diagnostic only.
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
    ap.add_argument('--Tcuts', type=float, nargs='+', default=[5, 25, 100])
    ap.add_argument('--logxs', type=float, nargs='+', default=[25, 100])
    ap.add_argument('--Tmax', type=float, default=110.0)
    ap.add_argument('--step', type=float, default=0.5)
    ap.add_argument('--dps', type=int, default=10)
    ap.add_argument('--cache', default=DEFAULT_ZERO_CACHE)
    ap.add_argument('--ts', type=float, nargs='+', default=[1, 2, 3, 4, 5])
    args = ap.parse_args()
    with open(args.cache, 'rb') as fh:
        cache = pickle.load(fh)
    groups = {q: DirichletGroup(q) for q in args.qs}
    for T in args.Tcuts:
        for logx in args.logxs:
            vals = []
            for q in args.qs:
                grp = groups[q]
                n = len(grp.keys)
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
                rms = math.sqrt(float(np.mean(dev ** 2)))
                if rms > 0:
                    vals.extend((dev / rms).tolist())
            vals = np.array(vals)
            parts = []
            for t in args.ts:
                mgf = float(np.mean(np.exp(t * vals)))
                parts.append(f"t{t:g}:{math.log(max(mgf,1))/t**2:.2f}")
            print(f"T={T:3.0f} lx={logx:3.0f} max={vals.max():.2f} "
                  + " ".join(parts))


if __name__ == '__main__':
    main()
