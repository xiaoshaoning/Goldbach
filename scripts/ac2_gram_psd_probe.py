#!/usr/bin/env python3
"""Verify the positive-semidefinite Gram structure of the AC2 kernel K.

The Lorentzian kernel w(d)=4/(4+d^2) is positive definite (Fourier
transform 2*pi*exp(-2|xi|)>0), so K_{ij}=sum_{gamma in Zi,delta in Zj}
w(gamma-delta)e^{iL(gamma-delta)} is Hermitian PSD.  Checks Hermitian
error, min/max eigenvalue, effective rank, trace/(phi T), and top5 share.
Finite diagnostic only; no proof.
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
    args = ap.parse_args()
    with open(args.cache, 'rb') as fh:
        cache = pickle.load(fh)
    for logx in args.logxs:
        print(f"\n=== logx={logx:g} T={args.T:g} ===")
        print("q n hermErr minEv maxEv trace/(phiT) top5_frac eff_rank")
        for q in args.qs:
            grp = DirichletGroup(q)
            n = len(grp.keys)
            key = (q, float(args.Tmax), float(args.step), int(args.dps))
            if key not in cache:
                continue
            K = pair_matrix(cache[key], args.T, logx, 'sharp')
            h = float(np.max(np.abs(K - K.conj().T)) / np.max(np.abs(K)))
            ev = np.linalg.eigvalsh((K + K.conj().T) / 2)
            tr = float(np.trace(K.real))
            erank = (float(np.sum(ev) ** 2 / np.sum(ev ** 2))
                     if np.sum(ev ** 2) > 0 else 0.0)
            print(f"{q:2d} {n:2d} {h:9.2e} {ev.min():9.2e} "
                  f"{ev.max():9.2e} {tr/(n*args.T):11.4f} "
                  f"{ev[-5:].sum()/tr if tr else 0:10.3f} "
                  f"{erank:6.1f}/{n}")


if __name__ == '__main__':
    main()
