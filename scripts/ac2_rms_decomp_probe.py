#!/usr/bin/env python3
"""Per-q scaling and shift concentration of E_q=sum_s |A_s|^2.

Reports E_q/(phi^2 T) per q, top-shift concentration, effective number of
shifts, and D_q/(phi^2 T), C_q/(phi^2 T).  Cached zeros; finite diagnostic.
"""
import argparse
import pickle

from ac2_uniform_probe import DirichletGroup
from ac2_primitive_probe import pair_matrix, DEFAULT_ZERO_CACHE


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--qs', type=int, nargs='+',
                    default=[29, 31, 37, 41, 43, 47, 53])
    ap.add_argument('--logxs', type=float, nargs='+', default=[25, 100])
    ap.add_argument('--T', type=float, default=100.0)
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
        print("q E/(phi^2T) top1 top5 effShifts D/(phi^2T) C/(phi^2T)")
        for q in args.qs:
            grp = groups[q]
            n = len(grp.keys)
            if n != q - 1:
                continue
            key = (q, float(args.Tmax), float(args.step), int(args.dps))
            if key not in cache:
                continue
            K = pair_matrix(cache[key], args.T, logx, 'sharp')
            vals = []
            D = 0.0
            for s in range(1, n):
                A = 0j
                dsum = 0.0
                for i in range(n):
                    v = K[i, (i + s) % n]
                    A += v
                    dsum += abs(v) ** 2
                vals.append(abs(A) ** 2)
                D += dsum
            E = sum(vals)
            sv = sorted(vals, reverse=True)
            top1 = sv[0] / E if E else 0
            top5 = sum(sv[:5]) / E if E else 0
            eff = (E * E / sum(v * v for v in vals)) if E and sum(v * v for v in vals) > 0 else 0
            den = n * n * args.T
            C = E - D
            print(f"{q:2d} {E/den:12.4f} {top1:5.3f} {top5:5.3f} "
                  f"{eff:9.1f} {D/den:12.4f} {C/den:12.4f}")


if __name__ == '__main__':
    main()
