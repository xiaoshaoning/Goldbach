#!/usr/bin/env python3
"""Zero-height-separation decomposition of D_q and E_q.

Builds K truncated to |gamma-delta|<=d and reports fractions of D_q and E_q
captured for d=0.5,1,2,4,10.  Cached zeros; finite diagnostic only.
"""
import argparse
import pickle
import numpy as np
from ac2_uniform_probe import DirichletGroup
from ac2_primitive_probe import DEFAULT_ZERO_CACHE


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--qs', type=int, nargs='+', default=[43, 47, 53])
    ap.add_argument('--logxs', type=float, nargs='+', default=[25, 100])
    ap.add_argument('--T', type=float, default=100.0)
    ap.add_argument('--Tmax', type=float, default=110.0)
    ap.add_argument('--step', type=float, default=0.5)
    ap.add_argument('--dps', type=int, default=10)
    ap.add_argument('--cache', default=DEFAULT_ZERO_CACHE)
    ap.add_argument('--ds', type=float, nargs='+', default=[0.5, 1, 2, 4, 10])
    args = ap.parse_args()
    with open(args.cache, 'rb') as fh:
        cache = pickle.load(fh)
    groups = {q: DirichletGroup(q) for q in args.qs}
    for logx in args.logxs:
        print(f"\n=== logx={logx:g} T={args.T:g} ===")
        for q in args.qs:
            grp = groups[q]
            n = len(grp.keys)
            key = (q, float(args.Tmax), float(args.step), int(args.dps))
            if key not in cache:
                continue
            zs = [np.array([g for g in zs if abs(g) <= args.T])
                  for zs in cache[key]]
            # full K
            Kfull = np.zeros((n, n), dtype=complex)
            Kds = {d: np.zeros((n, n), dtype=complex) for d in args.ds}
            for i in range(n):
                zi = zs[i]
                for j in range(n):
                    if i == j or len(zi) == 0 or len(zs[j]) == 0:
                        continue
                    zj = zs[j]
                    diff = zi[:, None] - zj[None, :]
                    w = 4.0 / (4.0 + diff * diff)
                    base = w * np.exp(1j * logx * diff)
                    Kfull[i, j] = np.sum(base)
                    for d in args.ds:
                        Kds[d][i, j] = np.sum(base[np.abs(diff) <= d])
            Dfull = 0.0
            Efull = 0.0
            # include diagonal for E? E uses A_s only s!=0, only offdiag; D offdiag
            for M in [Kfull]:
                pass
            A = np.zeros(n, dtype=complex)
            for s in range(1, n):
                for i in range(n):
                    A[s] += Kfull[i, (i + s) % n]
            Efull = float(np.sum(np.abs(A[1:]) ** 2))
            Dfull = float(np.sum(np.abs(Kfull) ** 2))
            print(f"q={q:2d} full D={Dfull:.3e} E={Efull:.3e}")
            for d in args.ds:
                K = Kds[d]
                Ad = np.zeros(n, dtype=complex)
                for s in range(1, n):
                    for i in range(n):
                        Ad[s] += K[i, (i + s) % n]
                Ed = float(np.sum(np.abs(Ad[1:]) ** 2))
                Dd = float(np.sum(np.abs(K) ** 2))
                print(f"  d<={d:4.1f} Dfrac={Dd/Dfull if Dfull else 0:6.3f} "
                      f"Efrac={Ed/Efull if Efull else 0:6.3f}")


if __name__ == '__main__':
    main()
