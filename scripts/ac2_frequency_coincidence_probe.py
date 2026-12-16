#!/usr/bin/env python3
"""Inspect near-coincidences of zero-pair frequency differences.

Collects d=gamma-delta in dyadic shells for q=43,T=100 across characters,
reports total terms, min spacing, counts within eps=1e-2/1e-3, and
participation ratio.  Tests whether equal/near-equal frequencies obstruct
long-L equidistribution.  Finite diagnostic only.
"""
import argparse
import pickle
import numpy as np
from ac2_uniform_probe import DirichletGroup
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
    args = ap.parse_args()
    with open(args.cache, 'rb') as fh:
        cache = pickle.load(fh)
    q = args.q
    grp = DirichletGroup(q)
    n = len(grp.keys)
    key = (q, float(args.Tmax), float(args.step), int(args.dps))
    zs = [np.array([g for g in zs if abs(g) <= args.T]) for zs in cache[key]]
    for sh in args.shells:
        a, b = [float(x) for x in sh.split(',')]
        Ddiag = 0.0
        Dlong = 0.0
        nterms = 0
        nrep = 0
        maxmult = 0
        for i in range(n):
            zi = zs[i]
            for j in range(n):
                if i == j or len(zi) == 0 or len(zs[j]) == 0:
                    continue
                zj = zs[j]
                diff = (zi[:, None] - zj[None, :]).ravel()
                ad = np.abs(diff)
                mask = (ad > a) & (ad <= b)
                if not np.any(mask):
                    continue
                d = diff[mask]
                w = 4.0 / (4.0 + d * d)
                nterms += len(d)
                Ddiag += float(np.sum(w * w))
                dv = np.round(d, 10)
                uniq, inv = np.unique(dv, return_inverse=True)
                grouped = np.zeros(len(uniq))
                np.add.at(grouped, inv, w)
                Dlong += float(np.sum(grouped ** 2))
                mult = np.bincount(inv)
                nrep += int(np.sum(mult > 1))
                maxmult = max(maxmult, int(mult.max()))
        print(f"shell ({a},{b}] Nterms={nterms} "
              f"repeated_pair_freqs={nrep} maxmult={maxmult} "
              f"Dlong/Ddiag={Dlong/Ddiag if Ddiag else 0:.4f}")


if __name__ == '__main__':
    main()
