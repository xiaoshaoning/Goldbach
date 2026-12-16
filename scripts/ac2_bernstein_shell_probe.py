#!/usr/bin/env python3
"""Test a local Bernstein-type bound for dyadic shell kernels.

For q=43,T=100, builds K_shell(L) for shell (a,b], evaluates on a dense L
grid, and tests whether
  max_L |K_shell(L)|^2 <= C*(b) * local L2 average over window 1/b.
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
    ap.add_argument('--lmax', type=float, default=20.0)
    ap.add_argument('--dl', type=float, default=0.1)
    args = ap.parse_args()
    with open(args.cache, 'rb') as fh:
        cache = pickle.load(fh)
    q = args.q
    grp = DirichletGroup(q)
    n = len(grp.keys)
    key = (q, float(args.Tmax), float(args.step), int(args.dps))
    zs = [np.array([g for g in zs if abs(g) <= args.T]) for zs in cache[key]]
    Ls = np.arange(0.0, args.lmax + args.dl * 0.5, args.dl)
    # precompute pair distances in each shell with weights
    for sh in args.shells:
        a, b = [float(x) for x in sh.split(',')]
        vals = []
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
                if not np.any(mask):
                    continue
                d = diff[mask]
                w = 4.0 / (4.0 + d * d)
                Ddiag += float(np.sum(w * w))
                vals.append((d, w))
        # evaluate all pairs vectorized per L (moderate size)
        D_L = np.zeros(len(Ls))
        for k, L in enumerate(Ls):
            s2 = 0.0
            for d, w in vals:
                K = np.sum(w * np.exp(1j * L * d))
                s2 += abs(K) ** 2
            D_L[k] = s2
        D = b
        win = max(1, int(round((1.0 / D) / args.dl)))
        kernel = np.ones(2 * win + 1) / (2 * win + 1)
        local = np.convolve(D_L, kernel, mode='same')
        ratio = np.max(D_L / np.maximum(local, 1e-300))
        # also ratio to global average and Ddiag
        print(f"shell ({a},{b}] Ddiag={Ddiag:.2e} "
              f"maxD={D_L.max():.2e} avgD={D_L.mean():.2e} "
              f"maxLocalRatio={ratio:.3f} "
              f"max/(D*local)={np.max(D_L/(b*np.maximum(local,1e-300))):.4f} "
              f"max/Ddiag={D_L.max()/Ddiag if Ddiag else 0:.3f}")


if __name__ == '__main__':
    main()
