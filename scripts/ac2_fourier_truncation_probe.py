#!/usr/bin/env python3
"""Frequency truncation test for D_q, E_q, C_q via Fourier factorization.

K_{ij}=int exp(-2|xi|) A_i(xi) conj(A_j(xi)) dxi.  Truncates |xi|<=X and
computes D_X=||K_off||^2, E_X=sum_s |A_s|^2, C_X=E_X-D_X normalized by
phi^2 T, comparing X=1,2,3,4 to direct X=inf.  Finite diagnostic only.
"""
import argparse
import pickle
import numpy as np
from ac2_uniform_probe import DirichletGroup
from ac2_primitive_probe import pair_matrix, DEFAULT_ZERO_CACHE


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
    ap.add_argument('--cutoffs', type=float, nargs='+', default=[1, 2, 3, 4])
    args = ap.parse_args()
    with open(args.cache, 'rb') as fh:
        cache = pickle.load(fh)
    groups = {q: DirichletGroup(q) for q in args.qs}
    xis = np.arange(-args.xmax, args.xmax + args.dq * 0.5, args.dq)
    weights = np.exp(-2.0 * np.abs(xis)) * args.dq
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
            Kdir = pair_matrix(cache[key], args.T, logx, 'sharp')
            den = n * n * args.T
            Ddir = float(np.sum(np.abs(Kdir) ** 2)
                         - np.sum(np.abs(np.diag(Kdir)) ** 2)) / den
            # E_dir = sum_s |A_s|^2 from Kdir
            As = np.zeros(n, dtype=complex)
            for s in range(1, n):
                for i in range(n):
                    As[s] += Kdir[i, (i + s) % n]
            E_dir = float(np.sum(np.abs(As[1:]) ** 2)) / den
            print(f"\n=== q={q} logx={logx:g} T={args.T:g} direct "
                  f"D={Ddir:.4f} E={E_dir:.4f} C={E_dir-Ddir:.4f} ===")
            print("X D/(phi^2T) E/(phi^2T) C/(phi^2T)")
            # accumulate partial K and A_s by cutoff
            Kcum = np.zeros((n, n), dtype=complex)
            Acum = np.zeros(n, dtype=complex)
            # bucket each xi by smallest cutoff index
            buckets = [np.zeros((n, n), dtype=complex) for _ in args.cutoffs]
            Abuck = [np.zeros(n, dtype=complex) for _ in args.cutoffs]
            for xi, wt in zip(xis, weights):
                A = np.sum(M * np.exp(1j * (logx - xi) * Z), axis=1)
                corr = np.zeros(n, dtype=complex)
                for s in range(n):
                    corr[s] = np.sum(A * np.conj(np.roll(A, -s)))
                # find first cutoff >= |xi|
                idx = None
                for j, X in enumerate(args.cutoffs):
                    if abs(xi) <= X + 1e-9:
                        idx = j
                        break
                if idx is None:
                    continue
                buckets[idx] += wt * np.outer(A, np.conj(A))
                Abuck[idx] += wt * corr
            for j, X in enumerate(args.cutoffs):
                Kcum += buckets[j]
                Acum += Abuck[j]
                D = float(np.sum(np.abs(Kcum) ** 2)
                          - np.sum(np.abs(np.diag(Kcum)) ** 2)) / den
                E = float(np.sum(np.abs(Acum[1:]) ** 2)) / den
                print(f"{X:3.1f} {D:10.4f} {E:10.4f} {E-D:10.4f}")


if __name__ == '__main__':
    main()
