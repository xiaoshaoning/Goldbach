"""Finite L-infinity / distribution probe for t-adic character coefficients.

For G=(F_p[t]/t^L)^x, let a_d(r)=sum_{g in M_d, g mod t^L=r} mu(g).
By Plancherel, average_Lambda |c_d(Lambda)|^2 = sum_r |a_d(r)|^2,
while the desired pointwise bound is on max_r |a_d(r)| / p^((d-L)/2).
Also probes the distribution of UABS slice ratios |S_D(k)|/p^(D/2).
Evidence only; finite cases cannot prove uniformity.
"""
import random
import sys

sys.path.insert(0, '.')
from smallff import SmallField
import ff_aoki_check as A
import lemma_bc_probe as P


def quantile(sorted_vals, q):
    if not sorted_vals:
        return 0.0
    idx = min(len(sorted_vals) - 1, int(q * len(sorted_vals)))
    return float(sorted_vals[idx])


def residue_stats(p, L, d):
    field = SmallField(p, max(d, L))
    sums = {}
    for g in field.polys[d]:
        if g[0] == 0:
            continue
        r = tuple(g[:L])
        sums[r] = sums.get(r, 0) + field.mu[d][field.encode(g)]
    vals = sorted(abs(v) for v in sums.values())
    zeros = (p - 1) * p ** (L - 1) - len(vals)
    vals = [0.0] * zeros + vals
    phi = (p - 1) * p ** (L - 1)
    l2sq = sum(v * v for v in sums.values())
    nonzero = sum(1 for v in vals if v)
    scale = p ** ((d - L) / 2.0)
    maxabs = max(vals) if vals else 0.0
    return {
        'phi': phi, 'nonzero': nonzero, 'l2sq': l2sq,
        'max': maxabs, 'max_ratio': maxabs / scale,
        'q95_ratio': quantile(vals, 0.95) / scale,
        'q50_ratio': quantile(vals, 0.5) / scale,
    }


def uabs_distribution(p, nmax, samples=2, kmax=6):
    rng = random.Random(12000 + p)
    field = SmallField(p, nmax)
    ratios = []
    worst = None
    for n in range(3, nmax + 1):
        emax = max(1, int(0.478 * n))
        Fs = [[0] * n + [1]]
        if samples > 1:
            Fs.append([rng.randrange(p) for _ in range(n - 1)] + [1])
        for F in Fs:
            for e in range(1, emax + 1):
                ks = A.squarefree_moduli(field, F, range(e, e + 1))
                for k in ks[:kmax]:
                    for D, S in P.slice_sums(field, F, k):
                        ratio = abs(S) / (p ** (D / 2.0))
                        ratios.append(ratio)
                        if worst is None or ratio > worst[0]:
                            worst = (ratio, n, e, D, F, k, S)
    ratios.sort()
    return {
        'count': len(ratios), 'max': max(ratios) if ratios else 0,
        'q95': quantile(ratios, 0.95), 'q50': quantile(ratios, 0.5),
        'worst': worst,
    }


def main():
    print("L-infinity probe of t-adic residue sums a_d(r):")
    print(f"{'p':>2} {'L':>2} {'d':>2} {'|G|':>5} {'max':>5} "
          f"{'max/scale':>9} {'q95/scale':>9} {'q50/scale':>9} {'nz%':>6}")
    worst_global = None
    for p, Ls, dmax in [(3, range(2, 6), 8), (5, range(2, 4), 6),
                        (7, range(2, 3), 5)]:
        for L in Ls:
            for d in range(L + 1, dmax + 1):
                st = residue_stats(p, L, d)
                print(f"{p:2d} {L:2d} {d:2d} {st['phi']:5d} {st['max']:5.0f} "
                      f"{st['max_ratio']:9.3f} {st['q95_ratio']:9.3f} "
                      f"{st['q50_ratio']:9.3f} "
                      f"{100.0 * st['nonzero'] / st['phi']:6.1f}")
                if worst_global is None or st['max_ratio'] > worst_global[0]:
                    worst_global = (st['max_ratio'], p, L, d)
    print(f"  global max max_r|a_d(r)|/p^((d-L)/2) = {worst_global[0]:.3f} "
          f"at (p,L,d)={worst_global[1:]}")

    print("\nUABS slice ratio distribution |S_D(k)|/p^(D/2):")
    for p, nmax in [(3, 7), (5, 6)]:
        st = uabs_distribution(p, nmax)
        w = st['worst']
        print(f"  p={p}: count={st['count']} max={st['max']:.3f} "
              f"q95={st['q95']:.3f} q50={st['q50']:.3f} "
              f"worst=(ratio,n,e,D,F,k,S)={w}")


if __name__ == "__main__":
    main()
