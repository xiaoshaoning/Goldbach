#!/usr/bin/env python3
"""Inspect the worst residue/outlier in AC2 F_{q,a} from cached zeros.

For prime q, identifies a* maximizing F_{q,a}, decomposes
F_{a*} = A0 + sum_{i!=j} bar{chi_i(a*)} chi_j(a*) K_{ij}
into top character-pair contributions, ratio-shift contributions S_s,
and zero-height separation contributions |gamma-delta|<=d.
Finite numerical diagnostic only; no proof.
"""
import argparse
import pickle

import numpy as np

from ac2_uniform_probe import DirichletGroup
from ac2_primitive_probe import pair_matrix, DEFAULT_ZERO_CACHE


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--qs', type=int, nargs='+', default=[43, 47, 53])
    ap.add_argument('--logxs', type=float, nargs='+', default=[25.0, 100.0])
    ap.add_argument('--T', type=float, default=100.0)
    ap.add_argument('--Tmax', type=float, default=110.0)
    ap.add_argument('--step', type=float, default=0.5)
    ap.add_argument('--dps', type=int, default=10)
    ap.add_argument('--cache', default=DEFAULT_ZERO_CACHE)
    args = ap.parse_args()

    with open(args.cache, 'rb') as fh:
        cache = pickle.load(fh)
    groups = {q: DirichletGroup(q) for q in args.qs}

    for logx in args.logxs:
        for q in args.qs:
            key = (q, float(args.Tmax), float(args.step), int(args.dps))
            if key not in cache:
                continue
            grp = groups[q]
            n = len(grp.keys)
            zs = cache[key]
            K = pair_matrix(zs, args.T, logx, 'sharp')
            V = np.zeros((len(grp.units), n), dtype=complex)
            for ia, a in enumerate(grp.units):
                V[ia] = [grp.tables[i][a] for i in range(n)]
            F = np.einsum('ai,ij,aj->a', V.conj(), K, V)
            imax = int(np.argmax(np.abs(F)))
            a_star = grp.units[imax]
            v = V[imax]
            A0 = complex(np.sum(np.diag(K)))
            D = complex(F[imax] - A0)
            scale = n * args.T
            print(f"\n=== q={q} logx={logx:g} T={args.T:g} "
                  f"a*={a_star} ===")
            print(f"F/(phiT)={abs(F[imax])/scale:.4f} "
                  f"A0/(phiT)={abs(A0)/scale:.4f} "
                  f"D/(phiT)={abs(D)/scale:.4f} D/A0={abs(D)/max(abs(A0),1):.3f}")
            # top character-pair contributions to D
            C = np.zeros((n, n), dtype=complex)
            for i in range(n):
                for j in range(n):
                    if i != j:
                        C[i, j] = np.conj(v[i]) * v[j] * K[i, j]
            flat = [(abs(C[i, j]), i, j, C[i, j])
                    for i in range(n) for j in range(n) if i != j]
            flat.sort(reverse=True)
            top_sum = sum(abs(x[0]) for x in flat[:5])
            print("top char pairs (i,j, |C|/(phiT), |C|/|D|, ReC/(phiT)):")
            for mag, i, j, cc in flat[:5]:
                print(f"  ({i:2d},{j:2d}) abs={mag/scale:.4f} "
                      f"frac={mag/max(abs(D),1e-9):.3f} "
                      f"re={cc.real/scale:+.4f} im={cc.imag/scale:+.4f}")
            print(f"sum_top5_abs/|D|={top_sum/max(abs(D),1e-9):.3f}")

            # ratio-shift decomposition S_s = chi_s(a*) A_s
            S = []
            for s in range(1, n):
                A = 0j
                for i in range(n):
                    A += K[i, (i + s) % n]
                S.append((s, grp.tables[s][a_star] * A))
            re_pos = sum(abs(x[1].real) for x in S if x[1].real > 0)
            re_neg = sum(abs(x[1].real) for x in S if x[1].real < 0)
            Ssort = sorted(S, key=lambda x: -abs(x[1]))
            print(f"shift Re positive={re_pos/scale:.4f} "
                  f"negative={re_neg/scale:.4f} "
                  f"top_shift_contrib={Ssort[0][1].real/scale:+.4f} "
                  f"top_shift_s={Ssort[0][0]} "
                  f"top5_abs/|D|="
                  f"{sum(abs(x[1]) for x in Ssort[:5])/max(abs(D),1e-9):.3f}")

            # height separation contributions to D
            zarr = [np.array(zs[i]) for i in range(n)]
            # precompute K_d for thresholds
            thresholds = [0.5, 1.0, 2.0, 4.0]
            Kd = {d: np.zeros((n, n), dtype=complex) for d in thresholds}
            for i in range(n):
                for j in range(n):
                    if i == j:
                        continue
                    zi = zarr[i]
                    zj = zarr[j]
                    if len(zi) == 0 or len(zj) == 0:
                        continue
                    diff = zi[:, None] - zj[None, :]
                    w = 4.0 / (4.0 + diff * diff)
                    ph = np.exp(1j * logx * diff)
                    base = w * ph
                    for d in thresholds:
                        Kd[d][i, j] = np.sum(base[np.abs(diff) <= d])
            print("height-separation contribution to D/(phiT):")
            for d in thresholds:
                val = 0j
                for i in range(n):
                    for j in range(n):
                        if i != j:
                            val += np.conj(v[i]) * v[j] * Kd[d][i, j]
                print(f"  |gamma-delta|<={d:3.1f}: "
                      f"{val.real/scale:+.4f} "
                      f"frac_of_D={val.real/max(D.real,1e-9):+.3f}")


if __name__ == '__main__':
    main()
