#!/usr/bin/env python3
"""Random large-logx sample for AC2 resonances.

Samples logx uniformly in [lmin,lmax] for cached q=43,47,53,T=100 and
reports max/avg maxdev/(phiT) and E_norm.  Finite diagnostic only.
"""
import argparse
import pickle
import numpy as np
from ac2_uniform_probe import DirichletGroup
from ac2_primitive_probe import pair_matrix, DEFAULT_ZERO_CACHE


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--qs', type=int, nargs='+', default=[43, 47, 53])
    ap.add_argument('--T', type=float, default=100.0)
    ap.add_argument('--Tmax', type=float, default=110.0)
    ap.add_argument('--step', type=float, default=0.5)
    ap.add_argument('--dps', type=int, default=10)
    ap.add_argument('--cache', default=DEFAULT_ZERO_CACHE)
    ap.add_argument('--nsamples', type=int, default=25)
    ap.add_argument('--lmin', type=float, default=5.0)
    ap.add_argument('--lmax', type=float, default=1.0e6)
    ap.add_argument('--seed', type=int, default=2026)
    args = ap.parse_args()
    with open(args.cache, 'rb') as fh:
        cache = pickle.load(fh)
    groups = {q: DirichletGroup(q) for q in args.qs}
    rng = np.random.default_rng(args.seed)
    for q in args.qs:
        grp = groups[q]
        n = len(grp.keys)
        key = (q, float(args.Tmax), float(args.step), int(args.dps))
        if key not in cache:
            continue
        lxs = rng.uniform(args.lmin, args.lmax, size=args.nsamples)
        mx = []
        En = []
        for logx in lxs:
            K = pair_matrix(cache[key], args.T, logx, 'sharp')
            F = []
            for a in grp.units:
                v = np.array([grp.tables[i][a] for i in range(n)])
                F.append(complex(np.vdot(v, K @ v)))
            F = np.array(F, dtype=complex)
            A0 = complex(np.sum(np.diag(K)))
            dev = np.abs(F - A0)
            mx.append(float(np.max(dev)) / (n * args.T))
            En.append(float(np.mean(dev ** 2)) / (n * args.T * args.T))
        mx = np.array(mx); En = np.array(En)
        print(f"q={q:2d} n={args.nsamples} logx range [{lxs.min():.1f},"
              f"{lxs.max():.1f}] maxdev/(phiT) max={mx.max():.4f} "
              f"avg={mx.mean():.4f} E_norm max={En.max():.4f} "
              f"avg={En.mean():.4f}")


if __name__ == '__main__':
    main()
