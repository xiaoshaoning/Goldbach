#!/usr/bin/env python3
"""Integration-by-parts diagnostic for Fourier-factorized AC2.

Computes C_s(xi), its xi-derivative C_s'(xi), and compares signed
weighted integral int w C_s with absolute integral and derivative norm.
Tests whether oscillatory integration by parts could recover the signed
integral from pointwise/absolute bounds.  Finite diagnostic only.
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
    ap.add_argument('--xmax', type=float, default=2.5)
    ap.add_argument('--dq', type=float, default=0.05)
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
            Int = np.zeros(n, dtype=complex)
            Abs = np.zeros(n)
            Der = np.zeros(n)
            for xi, wt in zip(xis, weights):
                base = M * np.exp(1j * (logx - xi) * Z)
                A = np.sum(base, axis=1)
                dA = np.sum(-1j * Z * base, axis=1)
                for s in range(1, n):
                    C = np.sum(A * np.conj(np.roll(A, -s)))
                    dC = np.sum(dA * np.conj(np.roll(A, -s))
                                + A * np.conj(np.roll(dA, -s)))
                    Int[s] += wt * C
                    Abs[s] += wt * abs(C)
                    Der[s] += wt * abs(dC)
            # ratios over shifts
            max_signed = max(abs(Int[s]) for s in range(1, n))
            max_abs = max(Abs[s] for s in range(1, n))
            # for shift maximizing signed
            sbest = max(range(1, n), key=lambda s: abs(Int[s]))
            print(f"q={q:2d} logx={logx:4.0f} "
                  f"max|IntC|={max_signed:.3e} maxAbsC={max_abs:.3e} "
                  f"ratio={max_signed/max_abs if max_abs else 0:.3f} "
                  f"sbest={sbest} Der/Abs="
                  f"{Der[sbest]/Abs[sbest] if Abs[sbest] else 0:.3e}")


if __name__ == '__main__':
    main()
