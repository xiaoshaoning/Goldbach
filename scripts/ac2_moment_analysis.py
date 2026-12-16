#!/usr/bin/env python3
"""Analyze direct AC2 moments/maximal distribution from cached zeros.

Reads data/ac2_zeros_cache.pkl (or --cache), computes F_{q,a} for all units
a, and reports moments of the fluctuation F-A0, Gaussian-extreme ratios,
and fourth-moment envelope losses at T=100 for cached moduli.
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
                    default=[29, 31, 37, 41, 43])
    ap.add_argument('--Tmax', type=float, default=110.0)
    ap.add_argument('--T', type=float, default=100.0)
    ap.add_argument('--logxs', type=float, nargs='+',
                    default=[10, 25, 50, 75, 100, 150, 200])
    ap.add_argument('--step', type=float, default=0.5)
    ap.add_argument('--dps', type=int, default=10)
    ap.add_argument('--cache', default=DEFAULT_ZERO_CACHE)
    args = ap.parse_args()

    with open(args.cache, 'rb') as fh:
        cache = pickle.load(fh)

    print("q lx phi max/(phiT) avg/(phiT) maxdev/(phiT) maxdev/RMS "
          "kurt4 raw4bound/(phiT) GaussExt/(phiT) F2/(phiT)^2")
    rows = []
    for q in args.qs:
        grp = DirichletGroup(q)
        key = (q, float(args.Tmax), float(args.step), int(args.dps))
        if key not in cache:
            print(f"# missing cache key for q={q}; skipping")
            continue
        zeros_q = cache[key]
        n = len(grp.keys)
        for logx in args.logxs:
            K = pair_matrix(zeros_q, args.T, logx, 'sharp')
            F = []
            for a in grp.units:
                vals = np.array([grp.tables[i][a] for i in range(n)])
                F.append(complex(np.vdot(vals, K @ vals)))
            F = np.array(F, dtype=complex)
            mean = complex(np.mean(F))
            dev = F - mean
            rms = math.sqrt(float(np.mean(np.abs(dev) ** 2))) if len(dev) else 0.0
            maxF = float(np.max(np.abs(F)))
            maxdev = float(np.max(np.abs(dev))) if len(dev) else 0.0
            kurt = (float(np.mean(np.abs(dev) ** 4)) / rms ** 4
                    if rms > 0 else 0.0)
            mean4_raw = float(np.mean(np.abs(F) ** 4))
            raw4bound = (n ** 0.25) * (mean4_raw ** 0.25) if mean4_raw > 0 else 0.0
            gaussext = math.sqrt(2.0 * math.log(max(n, 2))) * rms
            scale = n * args.T
            print(f"{q:2d} {logx:3g} {n:3d} "
                  f"{maxF/scale:10.5f} {abs(mean)/scale:10.5f} "
                  f"{maxdev/scale:10.5f} "
                  f"{(maxdev/rms if rms else 0):10.4f} {kurt:8.4f} "
                  f"{raw4bound/scale:12.5f} {gaussext/scale:12.5f} "
                  f"{float(np.mean(np.abs(F)**2))/scale**2:10.5f}", flush=True)
            rows.append((q, logx, n, maxF / scale, abs(mean) / scale,
                         maxdev / scale, rms, kurt))
    # crude average kurtosis / maxdev-to-gauss ratio
    if rows:
        kavg = sum(r[7] for r in rows) / len(rows)
        gavg = sum(r[5] / (math.sqrt(2 * math.log(max(r[2], 2))) *
                           (r[6] / (r[2] * args.T)) if r[6] else 0)
                   for r in rows) / len(rows)
        print(f"# averaged kurtosis={kavg:.4f}; "
              f"averaged maxdev/GaussExt={gavg:.4f}")


if __name__ == '__main__':
    main()
