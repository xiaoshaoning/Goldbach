#!/usr/bin/env python3
"""Coherent almost-periodic maximum vs Ddiag for shell kernels.

If shell frequencies were rationally independent, sup_L |K_shell(L)| =
sum_p w_p per character pair.  Reports D_coh/Ddiag and D_coh/(phi^2 T)
for q=43,T=100 dyadic shells.
Finite diagnostic only; no proof.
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
        Dcoh = 0.0
        for i in range(n):
            zi = zs[i]
            for j in range(n):
                if i == j or len(zi) == 0 or len(zs[j]) == 0:
                    continue
                zj = zs[j]
                diff = (zi[:, None] - zj[None, :]).ravel()
                mask = (np.abs(diff) > a) & (np.abs(diff) <= b)
                if not np.any(mask):
                    continue
                d = diff[mask]
                w = 4.0 / (4.0 + d * d)
                Ddiag += float(np.sum(w * w))
                Dcoh += float(np.sum(w) ** 2)
        den = n * n * args.T
        print(f"shell ({a},{b}] Ddiag={Ddiag/den:.4f} "
              f"Dcoh={Dcoh/den:.4f} Dcoh/Ddiag={Dcoh/Ddiag if Ddiag else 0:.2f}")


if __name__ == '__main__':
    main()
