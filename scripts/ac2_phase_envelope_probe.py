#!/usr/bin/env python3
"""Dense-logx phase/outlier envelope probe for cached AC2 zeros.

For q=43,47,53 and T=100, scans a dense logx grid and computes:
  max_a F/(phi T), argmax residue a*, maxdev/RMS, L1 bound,
  maxdev/L1, maxdev/(sqrt(2 log phi)*RMS).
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
    ap.add_argument('--qs', type=int, nargs='+', default=[43, 47, 53])
    ap.add_argument('--T', type=float, default=100.0)
    ap.add_argument('--logxs', type=float, nargs='+',
                    default=[5, 10, 15, 20, 25, 30, 40, 50, 60, 75, 90,
                             100, 120, 150, 175, 200])
    ap.add_argument('--Tmax', type=float, default=110.0)
    ap.add_argument('--step', type=float, default=0.5)
    ap.add_argument('--dps', type=int, default=10)
    ap.add_argument('--cache', default=DEFAULT_ZERO_CACHE)
    args = ap.parse_args()

    with open(args.cache, 'rb') as fh:
        cache = pickle.load(fh)
    groups = {q: DirichletGroup(q) for q in args.qs}
    all_res = {}
    for q in args.qs:
        key = (q, float(args.Tmax), float(args.step), int(args.dps))
        if key not in cache:
            continue
        grp = groups[q]
        n = len(grp.keys)
        zs = cache[key]
        print(f"\n=== q={q} n={n} T={args.T:g} ===")
        print("logx max/(phiT) a* maxdev/RMS L1/(phiT) maxdev/L1 "
              "maxdev/Gauss RMS/(sqrt(phi)T)")
        rows = []
        for logx in args.logxs:
            K = pair_matrix(zs, args.T, logx, 'sharp')
            V = np.zeros((len(grp.units), n), dtype=complex)
            for ia, a in enumerate(grp.units):
                V[ia] = [grp.tables[i][a] for i in range(n)]
            F = np.einsum('ai,ij,aj->a', V.conj(), K, V)
            imax = int(np.argmax(np.abs(F)))
            a_star = grp.units[imax]
            A0 = complex(np.sum(np.diag(K)))
            dev = np.abs(F - A0)
            rms = math.sqrt(float(np.mean(dev ** 2)))
            maxdev = float(np.max(dev))
            # L1 ratio-shift sum
            L1 = 0.0
            for s in range(1, n):
                A = 0j
                for i in range(n):
                    A += K[i, (i + s) % n]
                L1 += abs(A)
            scale = n * args.T
            gauss = math.sqrt(2.0 * math.log(max(n, 2))) * rms
            print(f"{logx:5.0f} {abs(F[imax])/scale:10.5f} "
                  f"{a_star:3d} {maxdev/rms if rms else 0:10.4f} "
                  f"{L1/scale:10.5f} "
                  f"{maxdev/L1 if L1 else 0:10.4f} "
                  f"{maxdev/gauss if gauss else 0:10.4f} "
                  f"{rms/(math.sqrt(n)*args.T):10.4f}")
            rows.append((logx, abs(F[imax]) / scale, a_star,
                         maxdev / rms if rms else 0.0,
                         L1 / scale, maxdev / L1 if L1 else 0.0))
        if rows:
            all_res[q] = rows
            a_counts = {}
            for r in rows:
                a_counts[r[2]] = a_counts.get(r[2], 0) + 1
            top = sorted(a_counts.items(), key=lambda kv: -kv[1])[:8]
            vals = [r[1] for r in rows]
            print(f"# summary q={q}: max max/(phiT)={max(vals):.5f} "
                  f"avg={sum(vals)/len(vals):.5f}; "
                  f"a* counts={top}; "
                  f"max maxdev/L1={max(r[5] for r in rows):.4f}")


if __name__ == '__main__':
    main()
