#!/usr/bin/env python3
"""Dense/wide logx scan for AC2 resonances of maxdev and E_q.

Scans logx from 0 to 1000 on a uniform grid for cached q=43,47,53,T=100,
reporting max/avg of maxdev/(phiT) and E_norm, plus location of maxima.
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
    ap.add_argument('--T', type=float, default=100.0)
    ap.add_argument('--Tmax', type=float, default=110.0)
    ap.add_argument('--step', type=float, default=0.5)
    ap.add_argument('--dps', type=int, default=10)
    ap.add_argument('--cache', default=DEFAULT_ZERO_CACHE)
    ap.add_argument('--npts', type=int, default=101)
    ap.add_argument('--lmin', type=float, default=5.0)
    ap.add_argument('--lmax', type=float, default=1000.0)
    args = ap.parse_args()
    with open(args.cache, 'rb') as fh:
        cache = pickle.load(fh)
    groups = {q: DirichletGroup(q) for q in args.qs}
    logxs = np.linspace(args.lmin, args.lmax, args.npts)
    for q in args.qs:
        grp = groups[q]
        n = len(grp.keys)
        key = (q, float(args.Tmax), float(args.step), int(args.dps))
        if key not in cache:
            continue
        mx_vals = []
        E_vals = []
        for logx in logxs:
            K = pair_matrix(cache[key], args.T, logx, 'sharp')
            F = []
            for a in grp.units:
                v = np.array([grp.tables[i][a] for i in range(n)])
                F.append(complex(np.vdot(v, K @ v)))
            F = np.array(F, dtype=complex)
            A0 = complex(np.sum(np.diag(K)))
            dev = np.abs(F - A0)
            mx_vals.append(float(np.max(dev)) / (n * args.T))
            E_vals.append(float(np.mean(dev ** 2)) / (n * args.T * args.T))
        mx_vals = np.array(mx_vals)
        E_vals = np.array(E_vals)
        imx = int(np.argmax(mx_vals))
        iE = int(np.argmax(E_vals))
        print(f"q={q:2d} max maxdev/(phiT)={mx_vals[imx]:.4f} "
              f"at logx={logxs[imx]:.1f}; avg={mx_vals.mean():.4f}; "
              f"max E_norm={E_vals[iE]:.4f} at logx={logxs[iE]:.1f}; "
              f"avg E_norm={E_vals.mean():.4f}")


if __name__ == '__main__':
    main()
