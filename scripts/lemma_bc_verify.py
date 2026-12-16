"""Finite verification and counterexample search for S2 <= n^C D.

1. Exhaustive check over all monic F for small p,n.
2. Sampled larger (p,n,F,e) including p=7 and p=3 n up to 9, p=5 n up to 7.
3. Constant/mechanism exploration: max S2/D, max S2/||w||^2, and ratios
   against random-sign expectations (via lemma_bc_offdiag_spectral).
Evidence only; finite checks cannot prove the asymptotic inequality.
"""
import math
import random
import sys

sys.path.insert(0, '.')
from smallff import SmallField
import lemma_bc_offdiag_probe as OD
import lemma_bc_offdiag_spectral as SP

THETA_PRIME = 0.478


def ratio_data(field, F, e):
    ks, items = OD.mask_list(field, F, e)
    m = len(ks)
    W = [0] * m
    D = 0
    D0 = 0
    for x, y, w, mask in items:
        if not w:
            continue
        D += w * w * mask.bit_count()
        D0 += w * w
        for i in range(m):
            if mask >> i & 1:
                W[i] += w
    S2 = sum(v * v for v in W)
    return S2, D, D0


def exhaustive(p, nmax):
    field = SmallField(p, nmax)
    print(f"\nexhaustive all monic F: F_{p}[t]")
    print(f"{'n':>2} {'e':>2} {'#F':>7} {'max S2/D':>9} "
          f"{'mean S2/D':>10} {'max S2/D0':>10}")
    for n in range(2, nmax + 1):
        e = max(1, int(THETA_PRIME * n))
        ratios = []
        ratios0 = []
        for F in field.polys[n]:
            S2, D, D0 = ratio_data(field, F, e)
            if D:
                ratios.append(S2 / D)
            if D0:
                ratios0.append(S2 / D0)
        if not ratios:
            continue
        mean = sum(ratios) / len(ratios)
        print(f"{n:2d} {e:2d} {len(field.polys[n]):7d} "
              f"{max(ratios):9.3f} {mean:10.3f} {max(ratios0):10.3f}")


def sampled():
    rng = random.Random(7000)
    specs = [(3, 9, 2), (5, 7, 2), (7, 5, 2)]
    print("\nsampled larger (p,n,F,e): spectral/null check")
    print(f"{'p':>2} {'n':>2} {'e':>2} {'#act':>5} {'S2/D':>7} "
          f"{'S2/null':>8} {'z':>7} {'PR':>6} {'top':>6}")
    for p, nmax, count in specs:
        field = SmallField(p, nmax)
        for n in range(max(3, nmax - 1), nmax + 1):
            e = max(1, int(THETA_PRIME * n))
            Fs = [[0] * n + [1]]
            while len(Fs) < count:
                Fs.append([rng.randrange(p) for _ in range(n - 1)] + [1])
            for F in Fs:
                d = SP.diagnostics(field, F, e, rng=rng)
                if d is None:
                    continue
                print(f"{p:2d} {n:2d} {e:2d} {d['nact']:5d} "
                      f"{d['ratio']:7.3f} {d['null_ratio']:8.3f} "
                      f"{d['z']:7.2f} {d['pr']:6.2f} {d['top']:6.3f}")


def exponent_scan():
    # Collect max ratios from exhaustive small p=3 cases and fit log ratio/log n.
    print("\nexponent scan for S2 <= n^C D (finite data):")
    field = SmallField(3, 7)
    for n in range(3, 8):
        e = max(1, int(THETA_PRIME * n))
        best = 0.0
        for F in field.polys[n]:
            S2, D, _ = ratio_data(field, F, e)
            if D:
                best = max(best, S2 / D)
        c_est = math.log(best) / math.log(n) if best > 1 else 0.0
        print(f"  n={n} max S2/D={best:.3f} log(max)/log(n)={c_est:.3f}")


if __name__ == "__main__":
    exhaustive(3, 5)
    exhaustive(5, 4)
    exhaustive(7, 3)
    sampled()
    exponent_scan()
