#!/usr/bin/env python3
"""Actual vs random/CUE baseline for AC2 off-diagonal energy at fixed T.

For a list of moduli q (default 19,23,29,31), computes actual critical-line
zeros by primitive-conductor caching and evaluates sharp/Fejer/Gauss AC2
statistics at T=100.  Then constructs independent random baseline zero sets
for each character with the same per-character zero count and empirical
height distribution:
  - poisson: independent uniform quantile samples mapped to the pooled
    empirical height distribution;
  - cue: independent Haar/CUE eigenangle sets (level repulsion), mapped
    through the same pooled empirical height distribution.
Reports off-diagonal Frobenius ratio and max_a/(phi*T) actual vs baseline.
Finite numerical diagnostic only; no proof.
"""
import argparse
import math
import time

import numpy as np

from ac2_uniform_probe import DirichletGroup
from ac2_primitive_probe import (build_primitive_cache,
                                 compute_primitive_zeros,
                                 char_zeros, pair_matrix)


def cue_eigenangles(n, rng):
    if n <= 0:
        return np.array([])
    G = (rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))) / math.sqrt(2.0)
    Q, R = np.linalg.qr(G)
    diag = np.diag(R)
    ph = diag / np.abs(diag)
    U = Q * ph[None, :]
    ang = np.angle(np.linalg.eigvals(U))
    return np.sort(ang)


def synth_from_angles(angles, ref):
    """Map sorted CUE angles in [-pi,pi] to empirical heights ref."""
    if len(angles) == 0:
        return np.array([])
    p = (angles + math.pi) / (2.0 * math.pi)
    p = np.clip(p, 1e-9, 1.0 - 1e-9)
    grid = (np.arange(len(ref)) + 0.5) / len(ref)
    return np.interp(p, grid, ref)


def synth_poisson(n, ref, rng):
    if n <= 0:
        return np.array([])
    u = np.sort(rng.uniform(1e-9, 1.0 - 1e-9, size=n))
    grid = (np.arange(len(ref)) + 0.5) / len(ref)
    return np.interp(u, grid, ref)


def eval_stats(grp, zeros_q, T, logx, kind):
    n = len(grp.keys)
    K = pair_matrix(zeros_q, T, logx, kind)
    Fvals = []
    for a in grp.units:
        vals = np.array([grp.tables[i][a] for i in range(n)])
        Fvals.append(float(np.real(np.vdot(vals, K @ vals))))
    mx = max(Fvals)
    avg = sum(Fvals) / len(Fvals)
    off2 = float(np.sum(np.abs(K) ** 2) - np.sum(np.abs(np.diag(K)) ** 2))
    denom = T * T * (math.log(grp.q * T) ** 2) if grp.q * T > 1 else 1.0
    return {
        'maxF': mx,
        'avg': avg,
        'max_over_phiT': mx / (n * T),
        'max_over_avg': mx / avg if avg else 0.0,
        'off_ratio': off2 / denom,
        'off2': off2,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--qs', type=int, nargs='+', default=[19, 23, 29, 31])
    ap.add_argument('--Tmax', type=float, default=100.0)
    ap.add_argument('--T', type=float, default=100.0)
    ap.add_argument('--logxs', type=float, nargs='+', default=[10.0, 100.0])
    ap.add_argument('--windows', nargs='+', default=['sharp', 'fejer', 'gauss'])
    ap.add_argument('--trials', type=int, default=3)
    ap.add_argument('--seed', type=int, default=2026)
    ap.add_argument('--step', type=float, default=0.5)
    ap.add_argument('--dps', type=int, default=10)
    ap.add_argument('--workers', type=int, default=12)
    args = ap.parse_args()

    qs = args.qs
    groups = {q: DirichletGroup(q) for q in qs}
    prim_tables, char_prim = build_primitive_cache(groups)
    print(f"# qs={qs}: total chars={sum(len(g.keys) for g in groups.values())}, "
          f"unique primitive chars={len(prim_tables)}", flush=True)
    t0 = time.time()
    prim_zeros = compute_primitive_zeros(prim_tables, args.Tmax,
                                         args.step, args.dps, args.workers)
    print(f"# actual zero time={time.time()-t0:.1f}s", flush=True)

    rng = np.random.default_rng(args.seed)
    actual_zeros = {q: char_zeros(groups[q], char_prim[q], prim_zeros)
                    for q in qs}

    for kind in args.windows:
        for logx in args.logxs:
            print(f"\n=== window={kind} logx={logx:g} T={args.T:g} ===")
            print("q  model   max/(phi*T)  max/avg    offdiag_ratio")
            for q in qs:
                grp = groups[q]
                st = eval_stats(grp, actual_zeros[q], args.T, logx, kind)
                print(f"{q:2d} actual {st['max_over_phiT']:12.5f} "
                      f"{st['max_over_avg']:9.3f} {st['off_ratio']:14.5f}")
                nchars = len(grp.keys)
                counts = [len(zs) for zs in actual_zeros[q]]
                pooled = np.sort(np.concatenate(
                    [np.array(zs) for zs in actual_zeros[q]]))
                # baselines
                for model in ['poisson', 'cue']:
                    vals = []
                    for tr in range(args.trials):
                        syn = []
                        for i in range(nchars):
                            ni = counts[i]
                            if model == 'poisson':
                                zs = synth_poisson(ni, pooled, rng)
                            else:
                                zs = synth_from_angles(cue_eigenangles(ni, rng),
                                                       pooled)
                            syn.append(list(zs))
                        vals.append(eval_stats(grp, syn, args.T, logx, kind))
                    mean = {k: sum(v[k] for v in vals) / len(vals)
                            for k in vals[0]}
                    print(f"{q:2d} {model:6s} "
                          f"{mean['max_over_phiT']:12.5f} "
                          f"{mean['max_over_avg']:9.3f} "
                          f"{mean['off_ratio']:14.5f}")
    print("\nAC2 QGROWTH BASELINE COMPLETED (finite diagnostic; no proof)")


if __name__ == '__main__':
    main()
