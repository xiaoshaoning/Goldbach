#!/usr/bin/env python3
"""Averaged-over-moduli autocorrelation AC2 probe.

Computes S_q = sum_{h!=0} |R_h(q)| for cached prime moduli and the
Cauchy aggregate bound
    sum_q maxdev_q <= sqrt(#q * sum_q S_q).
Reports S_q/(phi^2 T^2), sum_q S_q/(T^2 sum_q phi^2), and the aggregate
normalization, for actual zeros and Poisson/CUE synthetic baselines.

Finite numerical diagnostic only; no proof.
"""
import argparse
import math
import pickle

import numpy as np

from ac2_uniform_probe import DirichletGroup
from ac2_primitive_probe import pair_matrix
from ac2_qgrowth_baseline import cue_eigenangles, synth_from_angles, synth_poisson
from ac2_primitive_probe import DEFAULT_ZERO_CACHE


def compute_S_and_max(grp, zeros, T, logx):
    n = len(grp.keys)
    K = pair_matrix(zeros, T, logx, 'sharp')
    A = np.zeros(n, dtype=complex)
    for s in range(1, n):
        for i in range(n):
            A[s] += K[i, (i + s) % n]
    Aseq = A[1:]
    m = n - 1
    S = 0.0
    for h in range(1, m):
        R = 0j
        for j in range(m):
            R += Aseq[j] * np.conj(Aseq[(j + h) % m])
        S += abs(R)
    F = []
    for a in grp.units:
        vals = np.array([grp.tables[i][a] for i in range(n)])
        F.append(complex(np.vdot(vals, K @ vals)))
    F = np.array(F, dtype=complex)
    A0 = complex(np.sum(np.diag(K)))
    maxdev = float(np.max(np.abs(F - A0)))
    return S, maxdev


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--qs', type=int, nargs='+',
                    default=[29, 31, 37, 41, 43, 47, 53])
    ap.add_argument('--Tcuts', type=float, nargs='+',
                    default=[25, 50, 75, 100])
    ap.add_argument('--logxs', type=float, nargs='+', default=[25, 100])
    ap.add_argument('--Tmax', type=float, default=110.0)
    ap.add_argument('--step', type=float, default=0.5)
    ap.add_argument('--dps', type=int, default=10)
    ap.add_argument('--trials', type=int, default=1)
    ap.add_argument('--seed', type=int, default=2026)
    ap.add_argument('--cache', default=DEFAULT_ZERO_CACHE)
    args = ap.parse_args()

    with open(args.cache, 'rb') as fh:
        cache = pickle.load(fh)
    groups = {q: DirichletGroup(q) for q in args.qs}
    actual = {}
    for q in args.qs:
        key = (q, float(args.Tmax), float(args.step), int(args.dps))
        if key in cache and len(cache[key]) == len(groups[q].keys):
            actual[q] = cache[key]
    qs = [q for q in args.qs if q in actual]
    rng = np.random.default_rng(args.seed)

    # generate one synthetic realization per model
    synth = {}
    for q in qs:
        grp = groups[q]
        zlist = actual[q]
        counts = [len(zs) for zs in zlist]
        pooled = np.sort(np.concatenate([np.array(zs) for zs in zlist]))
        synth[q] = {}
        for model in ['poisson', 'cue']:
            zslist = []
            for i in range(len(grp.keys)):
                ni = counts[i]
                if model == 'poisson':
                    zs = synth_poisson(ni, pooled, rng)
                else:
                    zs = synth_from_angles(cue_eigenangles(ni, rng), pooled)
                zslist.append(list(zs))
            synth[q][model] = zslist

    print("T logx model S_avg_norm agg_bound_norm avg_maxdev_norm")
    for T in args.Tcuts:
        for logx in args.logxs:
            for model in ['actual', 'poisson', 'cue']:
                Ssum = 0.0
                sumphi2 = 0.0
                maxsum = 0.0
                for q in qs:
                    grp = groups[q]
                    zs = actual[q] if model == 'actual' else synth[q][model]
                    S, md = compute_S_and_max(grp, zs, T, logx)
                    n = len(grp.keys)
                    Ssum += S
                    sumphi2 += n * n
                    maxsum += md
                Savg = Ssum / (T * T * sumphi2) if sumphi2 else 0.0
                # aggregate Cauchy bound sqrt(#q * Ssum) normalized by sum phi * T?
                agg = math.sqrt(len(qs) * Ssum) if Ssum > 0 else 0.0
                # compare to Q? use sum phi*T as natural per-q scale
                scale_sum = sum(len(groups[q].keys) for q in qs) * T
                agg_norm = agg / scale_sum if scale_sum else 0.0
                max_norm = maxsum / scale_sum if scale_sum else 0.0
                print(f"{T:4.0f} {logx:4.0f} {model:6s} "
                      f"{Savg:10.4f} {agg_norm:13.4f} {max_norm:13.4f}", flush=True)


if __name__ == '__main__':
    main()
