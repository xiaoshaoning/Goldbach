#!/usr/bin/env python3
"""Dyadic zero-distance shell decomposition of D_q and D_diag.

Reports shell fractions and normalized shell values D_shell/(phi^2 T),
averaged over cached q=43,47,53 for T=100, logx=25/100.
Finite diagnostic only; no proof.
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
    ap.add_argument('--edges', type=float, nargs='+',
                    default=[0.0, 0.5, 1, 2, 4, 8, 16, 32, 1e9])
    args = ap.parse_args()
    with open(args.cache, 'rb') as fh:
        cache = pickle.load(fh)
    edges = args.edges
    for logx in args.logxs:
        print(f"\n=== logx={logx:g} T={args.T:g} ===")
        print("shell        avg D/(phi^2T) fracD avg Ddiag/(phi^2T) fracDdiag avg Dcross/(phi^2T) Dcross/Ddiag")
        # accumulate over q
        qs_data = []
        for q in args.qs:
            grp = DirichletGroup(q)
            n = len(grp.keys)
            key = (q, float(args.Tmax), float(args.step), int(args.dps))
            if key not in cache:
                continue
            zs = [np.array([g for g in zs if abs(g) <= args.T])
                  for zs in cache[key]]
            Ds = [0.0] * (len(edges) - 1)
            Dds = [0.0] * (len(edges) - 1)
            for i in range(n):
                zi = zs[i]
                for j in range(n):
                    if i == j or len(zi) == 0 or len(zs[j]) == 0:
                        continue
                    zj = zs[j]
                    diff = zi[:, None] - zj[None, :]
                    ad = np.abs(diff)
                    w = 4.0 / (4.0 + diff * diff)
                    base = w * np.exp(1j * logx * diff)
                    for k in range(len(edges) - 1):
                        mask = (ad > edges[k]) & (ad <= edges[k + 1])
                        if np.any(mask):
                            Kij = np.sum(base[mask])
                            Ds[k] += abs(Kij) ** 2
                            Dds[k] += float(np.sum(w[mask] ** 2))
            den = n * n * args.T
            qs_data.append((np.array(Ds) / den, np.array(Dds) / den))
        Dtot = sum(d[0].sum() for d in qs_data)
        Ddtot = sum(d[1].sum() for d in qs_data)
        for k in range(len(edges) - 1):
            d_avg = np.mean([d[0][k] for d in qs_data])
            dd_avg = np.mean([d[1][k] for d in qs_data])
            fracD = (sum(d[0][k] for d in qs_data) / Dtot) if Dtot else 0.0
            fracDD = (sum(d[1][k] for d in qs_data) / Ddtot) if Ddtot else 0.0
            dc_avg = d_avg - dd_avg
            print(f"({edges[k]:5.1f},{edges[k+1]:5.1f}] "
                  f"{d_avg:14.4f} {fracD:9.4f} "
                  f"{dd_avg:16.4f} {fracDD:10.4f} "
                  f"{dc_avg:18.4f} "
                  f"{(dc_avg/dd_avg if dd_avg else 0):8.3f}")


if __name__ == '__main__':
    main()
