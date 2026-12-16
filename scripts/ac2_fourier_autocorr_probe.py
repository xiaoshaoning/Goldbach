#!/usr/bin/env python3
"""Frequency-dependent character autocorrelation in Fourier-factorized AC2.

At each xi computes
  A_i(xi)=sum_{gamma in Zi} exp(i(L-xi)gamma),
  E(xi)=sum_i |A_i(xi)|^2,
  C_s(xi)=sum_i A_i(xi) conj(A_{i+s}(xi)).
Reports max_s |C_s|/E and max_s |C_s|/(sqrt(phi)*E?) alongside
weighted-integral comparisons with actual A_s.  Finite diagnostic only.
"""
import argparse
import math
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
    ap.add_argument('--xmax', type=float, default=3.0)
    ap.add_argument('--dq', type=float, default=0.025)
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
            As = np.zeros(n, dtype=complex)
            Bs = np.zeros(n)  # integral |C_s|
            max_ratio = 0.0
            max_ratio_cauchy = 0.0
            Eint = 0.0
            Ew = 0.0
            for xi, wt in zip(xis, weights):
                A = np.sum(M * np.exp(1j * (logx - xi) * Z), axis=1)
                E = float(np.sum(np.abs(A) ** 2))
                if E <= 0:
                    continue
                corr = np.zeros(n, dtype=complex)
                for s in range(1, n):
                    corr[s] = np.sum(A * np.conj(np.roll(A, -s)))
                # include s=0? exclude constant
                cmax = float(np.max(np.abs(corr[1:])))
                max_ratio = max(max_ratio, cmax / E)
                max_ratio_cauchy = max(max_ratio_cauchy,
                                       cmax / (math.sqrt(n) * E))
                Ew += wt * E
                Eint += wt
                As += wt * corr
                Bs += wt * np.abs(corr)
            actual_max = float(np.max(np.abs(As[1:]))) if n > 1 else 0.0
            Bmax = float(np.max(Bs[1:])) if n > 1 else 0.0
            print(f"q={q:2d} logx={logx:4.0f} max|A_s|/(Tlog)="
                  f"{actual_max/(args.T*math.log(q*args.T)):.4f} "
                  f"maxIntAbsC/(Tlog)={Bmax/(args.T*math.log(q*args.T)):.4f} "
                  f"max|C|/E={max_ratio:.4f} "
                  f"max|C|/(sqrt(phi)E)={max_ratio_cauchy:.4f}")


if __name__ == '__main__':
    main()
