#!/usr/bin/env python3
"""Numerically maximize shell kernel energy D_shell(L) over L.

Uses flat frequency arrays and numpy reduceat to evaluate
D(L)=sum_pairs |sum_j w e^{iLd}|^2 and its L-derivative, then runs
L-BFGS-B from random starts in [0,Lmax] to search for resonances.
Cached q=43,T=100; finite diagnostic only; no proof.
"""
import argparse
import pickle
import numpy as np
from scipy.optimize import minimize
from ac2_primitive_probe import DEFAULT_ZERO_CACHE


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--q', type=int, default=43)
    ap.add_argument('--T', type=float, default=100.0)
    ap.add_argument('--Tmax', type=float, default=110.0)
    ap.add_argument('--step', type=float, default=0.5)
    ap.add_argument('--dps', type=int, default=10)
    ap.add_argument('--cache', default=DEFAULT_ZERO_CACHE)
    ap.add_argument('--shell', default='0.5,1')
    ap.add_argument('--lmax', type=float, default=10000.0)
    ap.add_argument('--nstarts', type=int, default=20)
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
    a, b = [float(x) for x in args.shell.split(',')]
    ds_list = []
    ws_list = []
    starts = [0]
    Ddiag = 0.0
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
            ds_list.append(d)
            ws_list.append(w)
            Ddiag += float(np.sum(w * w))
            starts.append(starts[-1] + len(d))
    if not ds_list:
        print('no terms')
        return
    D = np.concatenate(ds_list)
    W = np.concatenate(ws_list)
    starts = np.array(starts[:-1], dtype=int)
    # starts may include entries for pairs with no terms? we skip appending for no terms
    # Rebuild properly: only pairs with terms appended; starts above appended only when terms, so okay.
    def negD(L):
        terms = W * np.exp(1j * L * D)
        K = np.add.reduceat(terms, starts)
        return -float(np.sum(np.abs(K) ** 2))
    rng = np.random.default_rng(args.seed)
    L0s = rng.uniform(0.0, args.lmax, size=args.nstarts)
    best = 0.0
    bestL = 0.0
    for L0 in L0s:
        res = minimize(negD, L0, method='Nelder-Mead',
                       options={'maxiter': 200, 'xatol': 1e-4})
        val = -res.fun
        if val > best:
            best = val
            bestL = float(res.x[0])
    print(f"q={q} shell ({a},{b}] Ddiag={Ddiag:.3e} "
          f"maxD={best:.3e} at L={bestL:.3f} "
          f"ratio maxD/Ddiag={best/Ddiag if Ddiag else 0:.3f} "
          f"starts={args.nstarts} Lmax={args.lmax:g}")


if __name__ == '__main__':
    main()
