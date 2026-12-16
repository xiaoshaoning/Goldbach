#!/usr/bin/env python3
"""Validate Fourier factorization of the AC2 Lorentzian kernel.

w(d)=4/(4+d^2)=int exp(-2|xi|) exp(i xi d) d xi.
With A_i(xi)=sum_{gamma in Zi} exp(i(L-xi)gamma),
  K_{ij}=int exp(-2|xi|) A_i(xi) conj(A_j(xi)) d xi.
Checks numerical quadrature against direct K, and frequency truncation
|xi|<=X for E_q, max_s |A_s|, and max_a |F_a-A0|.
Finite diagnostic only; no proof.
"""
import argparse
import math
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
    ap.add_argument('--xmax', type=float, default=5.0)
    ap.add_argument('--dq', type=float, default=0.02)
    ap.add_argument('--cutoffs', type=float, nargs='+',
                    default=[1.0, 2.0, 3.0, 4.0, 5.0])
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
            Kdirect = pair_matrix(cache[key], args.T, logx, 'sharp')
            As_xis = []
            Kquad = np.zeros((n, n), dtype=complex)
            for xi, wt in zip(xis, weights):
                A = np.sum(M * np.exp(1j * (logx - xi) * Z), axis=1)
                # corr[s] = sum_i A_i * conj(A_{i+s})
                corr = np.zeros(n, dtype=complex)
                for s in range(n):
                    corr[s] = np.sum(A * np.conj(np.roll(A, -s)))
                As_xis.append(corr)
                Kquad += wt * np.outer(A, np.conj(A))
            # compare K sign/orientation: direct K might equal Kquad or transpose
            err1 = np.max(np.abs(Kquad - Kdirect)) / np.max(np.abs(Kdirect))
            err2 = np.max(np.abs(Kquad.T - Kdirect)) / np.max(np.abs(Kdirect))
            err = min(err1, err2)
            # A0 and direct stats
            A0 = complex(np.sum(np.diag(Kdirect)))
            F = []
            for a in grp.units:
                v = np.array([grp.tables[i][a] for i in range(n)])
                F.append(complex(np.vdot(v, Kdirect @ v)))
            F = np.array(F, dtype=complex)
            maxdev = float(np.max(np.abs(F - A0)))
            scale = n * args.T
            print(f"\n=== q={q} logx={logx:g} T={args.T:g} "
                  f"Kerr={err:.4e} ===")
            print("X  max|A_s|/(Tlog) maxdev/(phiT) E_norm")
            # accumulate by |xi|<=X for each cutoff
            for X in args.cutoffs:
                A_s = np.zeros(n, dtype=complex)
                for xi, wt, corr in zip(xis, weights, As_xis):
                    if abs(xi) <= X + 1e-9:
                        A_s += wt * corr
                mxAs = float(np.max(np.abs(A_s[1:])))
                E = float(np.sum(np.abs(A_s[1:]) ** 2))
                # reconstruct F_a via A_s
                Fq = []
                for a in grp.units:
                    val = 0j
                    for s in range(1, n):
                        val += grp.tables[s][a] * A_s[s]
                    Fq.append(val)
                md = max(abs(x) for x in Fq) if Fq else 0.0
                print(f"{X:3.1f} {mxAs/(args.T*math.log(q*args.T)):12.4f} "
                      f"{md/scale:13.4f} {E/(n*args.T*args.T):9.4f}")
            print(f"direct maxdev/(phiT)={maxdev/scale:.4f}")


if __name__ == '__main__':
    main()
