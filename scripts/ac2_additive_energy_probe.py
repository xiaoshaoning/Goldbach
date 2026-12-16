#!/usr/bin/env python3
"""Absolute additive energy of zero-pair gaps in a dyadic shell.

Computes the naive absolute cross-term bound
  Wabs = sum_{p != q} w_p w_q |sinc((d_p-d_q)/(2b))|
and compares with Ddiag for q=43,T=100 shells.  Finite diagnostic; no proof.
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
        Wabs = 0.0
        Nterms = 0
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
                Nterms += len(d)
                Ddiag += float(np.sum(w * w))
                # pairwise cross terms
                dd = d[:, None] - d[None, :]
                sinc = np.sinc(dd / (2.0 * b))
                mask2 = ~np.eye(len(d), dtype=bool)
                Wabs += float(np.sum((w[:, None] * w[None, :] * np.abs(sinc))[mask2]))
        print(f"shell ({a},{b}] Nterms={Nterms} Ddiag={Ddiag:.3e} "
              f"Wabs={Wabs:.3e} Wabs/Ddiag={Wabs/Ddiag if Ddiag else 0:.2f} "
              f"per_pair_terms~{Nterms/(n*(n-1)):.1f}")


if __name__ == '__main__':
    main()
