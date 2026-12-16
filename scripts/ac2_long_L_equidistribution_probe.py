#!/usr/bin/env python3
"""Check long-L averaging of shell kernel energies vs Ddiag.

Samples random L=log x in [0,Lrange] for q=43, T=100, dyadic shells, and
compares average of D_shell(L) with phase-free Ddiag.  Finite diagnostic.
"""
import argparse
import pickle
import numpy as np
from ac2_primitive_probe import DEFAULT_ZERO_CACHE


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--q', type=int, default=43)
    ap.add_argument('--T', type=float, default=100.0)
    ap.add_argument('--Tmax', type=float, default=110.0)
    ap.add_argument('--step', type=float, default=0.5)
    ap.add_argument('--dps', type=int, default=10)
    ap.add_argument('--cache', default=DEFAULT_ZERO_CACHE)
    ap.add_argument('--shells', nargs='+', default=['0.5,1', '1,2', '2,4'])
    ap.add_argument('--lrange', type=float, default=100000.0)
    ap.add_argument('--nsamples', type=int, default=200)
    ap.add_argument('--seed', type=int, default=2026)
    args = ap.parse_args()
    with open(args.cache, 'rb') as fh:
        cache = pickle.load(fh)
    q = args.q
    from ac2_uniform_probe import DirichletGroup
    grp = DirichletGroup(q)
    n = len(grp.keys)
    key = (q, float(args.Tmax), float(args.step), int(args.dps))
    zs = [np.array([g for g in zs if abs(g) <= args.T]) for zs in cache[key]]
    rng = np.random.default_rng(args.seed)
    Ls = rng.uniform(0.0, args.lrange, size=args.nsamples)
    for sh in args.shells:
        a, b = [float(x) for x in sh.split(',')]
        pairs = []
        Ddiag = 0.0
        for i in range(n):
            zi = zs[i]
            for j in range(n):
                if i == j or len(zi) == 0 or len(zs[j]) == 0:
                    continue
                zj = zs[j]
                diff = (zi[:, None] - zj[None, :]).ravel()
                ad = np.abs(diff)
                mask = (ad > a) & (ad <= b)
                if np.any(mask):
                    d = diff[mask]
                    w = 4.0 / (4.0 + d * d)
                    pairs.append((d, w))
                    Ddiag += float(np.sum(w * w))
        vals = np.zeros(args.nsamples)
        for d, w in pairs:
            # evaluate sum w exp(i L d) for all sampled L
            K = np.exp(1j * np.outer(Ls, d)) @ w
            vals += np.abs(K) ** 2
        print(f"shell ({a},{b}] ns={args.nsamples} Lrange={args.lrange:g}: "
              f"avgD={vals.mean():.3e} Ddiag={Ddiag:.3e} "
              f"ratio={vals.mean()/Ddiag if Ddiag else 0:.3f} "
              f"std/avg={vals.std()/vals.mean() if vals.mean() else 0:.3f} "
              f"max/avg={vals.max()/vals.mean() if vals.mean() else 0:.3f}")


if __name__ == '__main__':
    main()
