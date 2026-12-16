#!/usr/bin/env python3
"""Test local Bernstein window inequality around large L values.

For q=43, T=100 and dyadic shells, evaluates shell kernels on a local
L-window around several large centers and checks
  max |K_shell(L)|^2 <= C * b * local_average
and local average vs Ddiag.  Finite diagnostic only.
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
    ap.add_argument('--centers', type=float, nargs='+',
                    default=[1000.0, 10000.0, 50000.0, 100000.0])
    ap.add_argument('--dl', type=float, default=0.02)
    ap.add_argument('--nrandom', type=int, default=0)
    ap.add_argument('--seed', type=int, default=2026)
    ap.add_argument('--lmax', type=float, default=100000.0)
    args = ap.parse_args()
    with open(args.cache, 'rb') as fh:
        cache = pickle.load(fh)
    q = args.q
    grp = DirichletGroup(q)
    n = len(grp.keys)
    key = (q, float(args.Tmax), float(args.step), int(args.dps))
    zs = [np.array([g for g in zs if abs(g) <= args.T]) for zs in cache[key]]
    centers = list(args.centers)
    if args.nrandom > 0:
        rng = np.random.default_rng(args.seed)
        centers = rng.uniform(1000.0, args.lmax, size=args.nrandom).tolist()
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
        worst = 0.0
        ratios = []
        for L0 in centers:
            half = 0.5 / b
            npts = max(3, int(round(2 * half / args.dl)) + 1)
            Ls = np.linspace(L0 - half, L0 + half, npts)
            D_L = np.zeros(npts)
            for d, w in pairs:
                K = np.exp(1j * np.outer(Ls, d)) @ w
                D_L += np.abs(K) ** 2
            local_avg = float(np.mean(D_L))
            mx = float(np.max(D_L))
            r = mx / (b * local_avg) if local_avg > 0 else 0.0
            worst = max(worst, r)
            ratios.append(local_avg / Ddiag if Ddiag else 0.0)
        print(f"shell ({a},{b}] Ddiag={Ddiag:.2e} "
              f"worst max/(b*localavg)={worst:.3f} "
              f"localavg/Ddiag min={min(ratios):.3f} max={max(ratios):.3f}")


if __name__ == '__main__':
    main()
