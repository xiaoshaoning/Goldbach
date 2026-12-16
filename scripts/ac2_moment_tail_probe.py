#!/usr/bin/env python3
"""High-moment / Gaussian-tail diagnostic for AC2 residue deviations.

Reads cached zeros, computes even moments M_{2r} of |F_a-A0| for r=1..6,
compares normalized moments with real/complex Gaussian values, and evaluates
deterministic moment-to-max envelopes
    B_r = phi^{1/(2r)} * M_{2r}^{1/(2r)}.
Finite numerical diagnostic only; no proof.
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
    ap.add_argument('--T', type=float, default=100.0)
    ap.add_argument('--logxs', type=float, nargs='+', default=[25.0, 100.0])
    ap.add_argument('--Tmax', type=float, default=110.0)
    ap.add_argument('--step', type=float, default=0.5)
    ap.add_argument('--dps', type=int, default=10)
    ap.add_argument('--rmax', type=int, default=6)
    ap.add_argument('--cache', default=DEFAULT_ZERO_CACHE)
    args = ap.parse_args()

    with open(args.cache, 'rb') as fh:
        cache = pickle.load(fh)
    groups = {q: DirichletGroup(q) for q in args.qs}

    for logx in args.logxs:
        print(f"\n=== logx={logx:g} T={args.T:g} ===")
        print("q phi maxdev/RMS  moments M2r/RMS^(2r) [r=1..R]  "
              "min B_r/RMS (r)  B_r/(phiT) (r)")
        for q in args.qs:
            key = (q, float(args.Tmax), float(args.step), int(args.dps))
            if key not in cache:
                continue
            grp = groups[q]
            n = len(grp.keys)
            K = pair_matrix(cache[key], args.T, logx, 'sharp')
            F = []
            for a in grp.units:
                vals = np.array([grp.tables[i][a] for i in range(n)])
                F.append(complex(np.vdot(vals, K @ vals)))
            F = np.array(F, dtype=complex)
            A0 = complex(np.mean(F))
            dev = np.abs(F - A0)
            rms = math.sqrt(float(np.mean(dev ** 2)))
            maxr = float(np.max(dev))
            mom = []
            br = []
            scale = n * args.T
            for r in range(1, args.rmax + 1):
                M = float(np.mean(dev ** (2 * r)))
                ratio = M / rms ** (2 * r) if rms > 0 else 0.0
                mom.append(ratio)
                B = (n ** (1.0 / (2.0 * r))) * (M ** (1.0 / (2.0 * r))) if M > 0 else 0.0
                br.append((B / rms if rms else 0.0, B / scale))
            best = min(range(len(br)), key=lambda i: br[i][0])
            print(f"{q:2d} {n:3d} {maxr/rms:10.4f} "
                  + " ".join(f"{x:8.4f}" for x in mom)
                  + f"  {br[best][0]:8.4f} (r={best+1}) "
                  + f"{br[best][1]:10.5f}")
            # Gaussian references for r=1..3: real (2r-1)!!, complex r!
            if q == args.qs[0]:
                import math as _m
                real_m = []
                comp_m = []
                for r in range(1, args.rmax + 1):
                    # (2r-1)!! = (2r)!/(2^r r!)
                    real_m.append(_m.factorial(2*r) / (2**r * _m.factorial(r)))
                    comp_m.append(_m.factorial(r))
                print("# real Gaussian moments:", real_m)
                print("# complex Gaussian moments:", comp_m)


if __name__ == '__main__':
    main()
