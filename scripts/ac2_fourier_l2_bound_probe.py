#!/usr/bin/env python3
"""Test the positive L2-in-xi bound for E_q after Fourier factorization.

Since int exp(-2|xi|) dxi =1,
  |A_s|^2 <= int exp(-2|xi|)|C_s(xi)|^2 dxi,
so E_q=sum_s|A_s|^2 <= int exp(-2|xi|) sum_s|C_s(xi)|^2 dxi.
Compares this positive bound with direct E_q and the target scale phi^2 T.
Finite diagnostic only; no proof.
"""
import argparse
import pickle
import numpy as np
from ac2_uniform_probe import DirichletGroup
from ac2_primitive_probe import DEFAULT_ZERO_CACHE, pair_matrix


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--qs', type=int, nargs='+', default=[43, 47, 53])
    ap.add_argument('--logxs', type=float, nargs='+', default=[25, 100])
    ap.add_argument('--T', type=float, default=100.0)
    ap.add_argument('--Tmax', type=float, default=110.0)
    ap.add_argument('--step', type=float, default=0.5)
    ap.add_argument('--dps', type=int, default=10)
    ap.add_argument('--cache', default=DEFAULT_ZERO_CACHE)
    ap.add_argument('--xmax', type=float, default=4.0)
    ap.add_argument('--dq', type=float, default=0.025)
    args = ap.parse_args()
    with open(args.cache, 'rb') as fh:
        cache = pickle.load(fh)
    groups = {q: DirichletGroup(q) for q in args.qs}
    xis = np.arange(-args.xmax, args.xmax + args.dq * 0.5, args.dq)
    weights = np.exp(-2.0 * np.abs(xis)) * args.dq
    print("q logx direct E/(phi^2T) L2bound/(phi^2T) ratio bound/E")
    for q in args.qs:
        grp = groups[q]
        n = len(grp.keys)
        key = (q, float(args.Tmax), float(args.step), int(args.dps))
        if key not in cache:
            continue
        zlist = [np.array([g for g in zs if abs(g) <= args.T])
                 for zs in cache[key]]
        maxlen = max(len(z) for z in zlist)
        Z = np.zeros((n, maxlen))
        M = np.zeros((n, maxlen))
        for i, z in enumerate(zlist):
            Z[i, :len(z)] = z
            M[i, :len(z)] = 1.0
        for logx in args.logxs:
            # direct E_q from full K/A_s
            K = pair_matrix(cache[key], args.T, logx, 'sharp')
            A = np.zeros(n, dtype=complex)
            for s in range(1, n):
                for i in range(n):
                    A[s] += K[i, (i + s) % n]
            E = float(np.sum(np.abs(A[1:]) ** 2))
            bound = 0.0
            for xi, wt in zip(xis, weights):
                Av = np.sum(M * np.exp(1j * (logx - xi) * Z), axis=1)
                c2 = 0.0
                for s in range(1, n):
                    C = np.sum(Av * np.conj(np.roll(Av, -s)))
                    c2 += abs(C) ** 2
                bound += wt * c2
            den = n * n * args.T
            print(f"{q:2d} {logx:4.0f} {E/den:15.4f} "
                  f"{bound/den:16.4f} {bound/E if E else 0:10.3f}")


if __name__ == '__main__':
    main()
