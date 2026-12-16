#!/usr/bin/env python3
"""Ratio-character shift profile of AC2 E_q for cached prime moduli.

For prime q, characters are indexed cyclically mod n=phi(q)=q-1:
  A_s = sum_i K_{i,i+s},  D_s = sum_i |K_{i,i+s}|^2,
  E_q = sum_{s!=0} |A_s|^2, D_q = sum_{s!=0} D_s.
Reports averaged shift contributions normalized by phi*T^2, grouped by
order of the ratio character s (order = n/gcd(n,s)), and top shifts.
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
    ap.add_argument('--T', type=float, default=100.0)
    ap.add_argument('--logxs', type=float, nargs='+', default=[25.0, 100.0])
    ap.add_argument('--Tmax', type=float, default=110.0)
    ap.add_argument('--step', type=float, default=0.5)
    ap.add_argument('--dps', type=int, default=10)
    ap.add_argument('--cache', default=DEFAULT_ZERO_CACHE)
    args = ap.parse_args()

    with open(args.cache, 'rb') as fh:
        cache = pickle.load(fh)
    groups = {q: DirichletGroup(q) for q in args.qs}

    for logx in args.logxs:
        print(f"\n=== logx={logx:g} T={args.T:g} ===")
        print("q n E_norm D_norm C_norm C/D")
        by_order = {}
        shift_avg = {}
        for q in args.qs:
            key = (q, float(args.Tmax), float(args.step), int(args.dps))
            if key not in cache:
                continue
            grp = groups[q]
            n = len(grp.keys)
            if n != q - 1:
                print(f"# skipping non-prime/cyclic q={q}")
                continue
            K = pair_matrix(cache[key], args.T, logx, 'sharp')
            Es = []
            Ds = []
            for s in range(1, n):
                A = 0.0 + 0.0j
                dsum = 0.0
                for i in range(n):
                    v = K[i, (i + s) % n]
                    A += v
                    dsum += abs(v) ** 2
                Es.append(abs(A) ** 2)
                Ds.append(dsum)
                den = n * args.T * args.T
                o = n // math.gcd(n, s)
                by_order.setdefault(o, []).append((abs(A) ** 2 / den,
                                                   dsum / den))
                shift_avg.setdefault(s, []).append((abs(A) ** 2 / den,
                                                     dsum / den))
            E = sum(Es) / (n * args.T * args.T)
            D = sum(Ds) / (n * args.T * args.T)
            C = E - D
            print(f"{q:2d} {n:2d} {E:8.4f} {D:8.4f} {C:8.4f} "
                  f"{(C / D if D else 0):7.3f}")
        print("\nGrouped by order of ratio character s (avg over q, s):")
        print("order count avgE_norm avgD_norm avgC_norm C/D")
        for o in sorted(by_order):
            arr = np.array(by_order[o])
            me, md = arr[:, 0].mean(), arr[:, 1].mean()
            print(f"{o:4d} {len(arr):3d} {me:10.4f} {md:10.4f} "
                  f"{me - md:10.4f} {(me - md) / md if md else 0:8.3f}")
        # top shift indices averaged over q where present
        tops = sorted(shift_avg.items(),
                      key=lambda kv: -sum(e for e, d in kv[1]) / len(kv[1]))[:12]
        print("\nTop s (avg E_norm, avg D_norm):")
        for s, vals in tops:
            arr = np.array(vals)
            print(f"s={s:2d} count={len(vals):2d} "
                  f"avgE={arr[:,0].mean():.4f} avgD={arr[:,1].mean():.4f}")


if __name__ == '__main__':
    main()
