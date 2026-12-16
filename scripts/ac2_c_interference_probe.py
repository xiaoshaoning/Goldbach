#!/usr/bin/env python3
"""Decompose cross-shift interference C_q by character-pair offset d=j-i.

C_q = sum_d T_d, T_d = sum_{s!=0} sum_i K_{i,i+s} conj(K_{i+d,i+d+s}).
Reports Re(T_d) distribution, top d fractions, and effective d count.
Cached zeros; finite diagnostic only.
"""
import argparse
import pickle
import numpy as np
from ac2_uniform_probe import DirichletGroup
from ac2_primitive_probe import pair_matrix, DEFAULT_ZERO_CACHE


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--qs', type=int, nargs='+', default=[43, 47, 53])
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
        print("q C/(phi^2T) top1_d top5_d eff_d")
        for q in args.qs:
            grp = groups[q]
            n = len(grp.keys)
            key = (q, float(args.Tmax), float(args.step), int(args.dps))
            if key not in cache:
                continue
            K = pair_matrix(cache[key], args.T, logx, 'sharp')
            Td = []
            for d in range(1, n):
                val = 0j
                for s in range(1, n):
                    for i in range(n):
                        val += (K[i, (i + s) % n]
                                * np.conj(K[(i + d) % n,
                                            (i + d + s) % n]))
                Td.append(val.real)
            C = sum(Td)
            den = n * n * args.T
            av = sorted((abs(x) for x in Td), reverse=True)
            top1 = av[0] / sum(av) if sum(av) else 0
            top5 = sum(av[:5]) / sum(av) if av else 0
            eff = (sum(av) ** 2 / sum(x * x for x in av)
                   if sum(x * x for x in av) > 0 else 0)
            print(f"{q:2d} {C/den:12.4f} {top1:7.3f} {top5:7.3f} "
                  f"{eff:7.1f}")


if __name__ == '__main__':
    main()
