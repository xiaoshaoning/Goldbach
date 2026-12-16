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
import os
import pickle
import time

import numpy as np

from ac2_uniform_probe import DirichletGroup
from ac2_primitive_probe import (build_primitive_cache,
                                 compute_primitive_zeros,
                                 char_zeros, pair_matrix,
                                 DEFAULT_ZERO_CACHE)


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
        Fvals.append(complex(np.vdot(vals, K @ vals)))
    Fc = np.array(Fvals, dtype=complex)
    mag = np.abs(Fc)
    mx = float(np.max(mag))
    avgc = complex(np.mean(Fc))
    avg = abs(avgc)
    mean2 = float(np.mean(mag ** 2))
    mean4 = float(np.mean(mag ** 4))
    rms = math.sqrt(mean2) if mean2 > 0 else 0.0
    dev2 = float(np.mean(np.abs(Fc - avgc) ** 2))
    off2 = float(np.sum(np.abs(K) ** 2) - np.sum(np.abs(np.diag(K)) ** 2))
    denom = T * T * (math.log(grp.q * T) ** 2) if grp.q * T > 1 else 1.0
    scale = n * T
    return {
        'maxF': mx,
        'avg': avg,
        'max_over_phiT': mx / scale,
        'max_over_avg': mx / avg if avg else 0.0,
        'max_over_rms': mx / rms if rms else 0.0,
        'mean2_over_phiT2': mean2 / (scale * scale) if scale else 0.0,
        'mean4_over_phiT4': mean4 / (scale ** 4) if scale else 0.0,
        'anon_over_phiT2': dev2 / (n * T * T) if n * T * T else 0.0,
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
    ap.add_argument('--cache', default=DEFAULT_ZERO_CACHE)
    args = ap.parse_args()

    qs = args.qs
    groups = {q: DirichletGroup(q) for q in qs}

    cache = {}
    if args.cache and os.path.exists(args.cache):
        try:
            with open(args.cache, 'rb') as fh:
                cache = pickle.load(fh)
        except Exception:
            cache = {}
    actual_zeros = {}
    missing = []
    for q in qs:
        key = (q, float(args.Tmax), float(args.step), int(args.dps))
        if key in cache and len(cache[key]) == len(groups[q].keys):
            actual_zeros[q] = cache[key]
        else:
            missing.append(q)
    if missing:
        print(f"# computing actual zeros for missing qs={missing} (Tmax={args.Tmax})", flush=True)
        missing_groups = {q: groups[q] for q in missing}
        prim_tables, char_prim = build_primitive_cache(missing_groups)
        print(f"# unique primitive chars for missing qs={len(prim_tables)}", flush=True)
        t0 = time.time()
        prim_zeros = compute_primitive_zeros(prim_tables, args.Tmax,
                                             args.step, args.dps, args.workers)
        print(f"# actual zero time={time.time()-t0:.1f}s", flush=True)
        for q in missing:
            actual_zeros[q] = char_zeros(groups[q], char_prim[q], prim_zeros)
            key = (q, float(args.Tmax), float(args.step), int(args.dps))
            cache[key] = actual_zeros[q]
        if args.cache:
            os.makedirs(os.path.dirname(args.cache) or '.', exist_ok=True)
            with open(args.cache, 'wb') as fh:
                pickle.dump(cache, fh)
            print(f"# saved zero cache to {args.cache}", flush=True)

    rng = np.random.default_rng(args.seed)
    # Generate synthetic zero sets once per q/model/trial and reuse over windows/logx.
    synthetic = {}
    for q in qs:
        grp = groups[q]
        zlist = actual_zeros[q]
        counts = [len(zs) for zs in zlist]
        pooled = np.sort(np.concatenate([np.array(zs) for zs in zlist]))
        synthetic[q] = {}
        for model in ['poisson', 'cue']:
            trials_list = []
            for tr in range(args.trials):
                syn = []
                for i in range(len(grp.keys)):
                    ni = counts[i]
                    if model == 'poisson':
                        zs = synth_poisson(ni, pooled, rng)
                    else:
                        zs = synth_from_angles(cue_eigenangles(ni, rng), pooled)
                    syn.append(list(zs))
                trials_list.append(syn)
            synthetic[q][model] = trials_list

    for kind in args.windows:
        for logx in args.logxs:
            print(f"\n=== window={kind} logx={logx:g} T={args.T:g} ===")
            print("q  model   max/(phiT)  max/avg  max/RMS  avgF2/(phiT)^2  avgF4/(phiT)^4  Anon/(phiT^2)  offdiag")
            for q in qs:
                grp = groups[q]
                st = eval_stats(grp, actual_zeros[q], args.T, logx, kind)
                print(f"{q:2d} actual {st['max_over_phiT']:11.4f} "
                      f"{st['max_over_avg']:8.3f} {st['max_over_rms']:8.3f} "
                      f"{st['mean2_over_phiT2']:15.4f} "
                      f"{st['mean4_over_phiT4']:15.4f} "
                      f"{st['anon_over_phiT2']:13.4f} "
                      f"{st['off_ratio']:8.4f}", flush=True)
                for model in ['poisson', 'cue']:
                    vals = [eval_stats(grp, syn, args.T, logx, kind)
                            for syn in synthetic[q][model]]
                    mean = {k: sum(v[k] for v in vals) / len(vals)
                            for k in vals[0]}
                    print(f"{q:2d} {model:6s} "
                          f"{mean['max_over_phiT']:11.4f} "
                          f"{mean['max_over_avg']:8.3f} "
                          f"{mean['max_over_rms']:8.3f} "
                          f"{mean['mean2_over_phiT2']:15.4f} "
                          f"{mean['mean4_over_phiT4']:15.4f} "
                          f"{mean['anon_over_phiT2']:13.4f} "
                          f"{mean['off_ratio']:8.4f}", flush=True)
    print("\nAC2 QGROWTH BASELINE COMPLETED (finite diagnostic; no proof)")


if __name__ == '__main__':
    main()
